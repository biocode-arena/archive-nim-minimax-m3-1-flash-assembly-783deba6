// MetaMix: a metagenomic de Bruijn graph assembler.
//
// Pipeline
//   1. stream every FASTQ record, roll canonical k-mers and spill them to
//      hash partitioned temporary files (bounded memory, disk based counting)
//   2. sort each partition and keep the solid k-mers (count >= threshold)
//   3. load the solid k-mers into one compact open addressing hash table
//   4. compute out-degrees in both orientations, then walk maximal
//      non-branching paths (unitigs) and write them as contigs
//
// The graph is a standard double stranded de Bruijn graph.  Nodes are
// canonical k-mers; each node has two orientations.  Edge existence is
// decided by looking up the canonical form of the (k+1)-mer that would extend
// the node, so the table only ever stores one copy of every k-mer.
#include "gz.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace {

// ---------------------------------------------------------------------------
// small helpers
// ---------------------------------------------------------------------------
using Clock = std::chrono::steady_clock;

Clock::time_point gStart;
double nowSec() {
  return std::chrono::duration<double>(Clock::now() - gStart).count();
}

inline uint64_t mix64(uint64_t x) {
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}

inline uint64_t rev64(uint64_t x) {
  x = ((x >> 1) & 0x5555555555555555ULL) | ((x & 0x5555555555555555ULL) << 1);
  x = ((x >> 2) & 0x3333333333333333ULL) | ((x & 0x3333333333333333ULL) << 2);
  x = ((x >> 4) & 0x0f0f0f0f0f0f0f0fULL) | ((x & 0x0f0f0f0f0f0f0f0fULL) << 4);
  x = ((x >> 8) & 0x00ff00ff00ff00ffULL) | ((x & 0x00ff00ff00ff00ffULL) << 8);
  x = ((x >> 16) & 0x0000ffff0000ffffULL) | ((x & 0x0000ffff0000ffffULL) << 16);
  x = (x >> 32) | (x << 32);
  return x;
}

// reverse complement of a 2-bit packed k-mer (bases stored most significant first)
inline uint64_t rcKmer(uint64_t v, int k) {
  uint64_t r = rev64(v);
  r = ((r >> 1) & 0x5555555555555555ULL) | ((r & 0x5555555555555555ULL) << 1);
  r >>= (64 - 2 * k);
  uint64_t mask = (k == 32) ? ~0ULL : ((1ULL << (2 * k)) - 1);
  return (r ^ mask) & mask;
}

inline char baseChar(uint64_t b) { return "ACGT"[b & 3ULL]; }

struct Row {
  std::string sample;
  std::string tech;
  std::vector<std::string> files;
};

std::vector<Row> readManifest(const std::string &path) {
  FILE *f = fopen(path.c_str(), "r");
  if (!f) throw std::runtime_error("cannot open manifest " + path);
  std::vector<Row> rows;
  char line[8192];
  bool first = true;
  while (fgets(line, sizeof(line), f)) {
    std::string s(line);
    while (!s.empty() && (s.back() == '\n' || s.back() == '\r')) s.pop_back();
    if (s.empty()) continue;
    if (first) {
      first = false;
      if (s.find("sample") == 0) continue;  // header
    }
    size_t t1 = s.find('\t');
    if (t1 == std::string::npos) continue;
    size_t t2 = s.find('\t', t1 + 1);
    if (t2 == std::string::npos) continue;
    Row r;
    r.sample = s.substr(0, t1);
    r.tech = s.substr(t1 + 1, t2 - t1 - 1);
    std::string files = s.substr(t2 + 1);
    size_t p = 0;
    while (p < files.size()) {
      size_t q = files.find(',', p);
      if (q == std::string::npos) q = files.size();
      std::string path2 = files.substr(p, q - p);
      while (!path2.empty() && (path2.back() == ' ' || path2.back() == '\t'))
        path2.pop_back();
      if (!path2.empty()) r.files.push_back(path2);
      p = q + 1;
    }
    if (!r.files.empty()) rows.push_back(r);
  }
  fclose(f);
  return rows;
}

std::string dirName(const std::string &p) {
  size_t s = p.find_last_of('/');
  if (s == std::string::npos) return ".";
  if (s == 0) return "/";
  return p.substr(0, s);
}

// ---------------------------------------------------------------------------
// k-mer hash table: open addressing, key = canonical k-mer + 1 (0 = empty)
// ---------------------------------------------------------------------------
struct Table {
  std::vector<uint64_t> key;
  std::vector<uint8_t> cnt;
  uint64_t nslots = 0;

  void init(uint64_t nExpected) {
    double lf = 0.70;
    uint64_t slots = (uint64_t)((double)nExpected / lf) + 16;
    if (slots < 1024) slots = 1024;
    key.assign(slots, 0);
    cnt.assign(slots, 0);
    nslots = slots;
  }
  uint64_t bytes() const { return key.size() * 9; }
  // fastrange: maps a 64 bit hash uniformly onto [0, nslots)
  inline uint64_t slotOf(uint64_t c) const {
    return (uint64_t)(((__uint128_t)mix64(c) * (__uint128_t)nslots) >> 64);
  }

  inline long find(uint64_t c) const {
    uint64_t h = slotOf(c);
    for (;;) {
      uint64_t k = __atomic_load_n(&key[h], __ATOMIC_RELAXED);
      if (k == c + 1) return (long)h;
      if (k == 0) return -1;
      h++;
      if (h == nslots) h = 0;
    }
  }
  // Insert a key with a fixed count (used when loading the solid set).
  inline void insert(uint64_t c, uint8_t v) {
    uint64_t h = slotOf(c);
    for (;;) {
      uint64_t k = __atomic_load_n(&key[h], __ATOMIC_RELAXED);
      if (k == 0) {
        uint64_t expect = 0;
        if (__atomic_compare_exchange_n(&key[h], &expect, c + 1, false,
                                        __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {
          cnt[h] = v;
          return;
        }
        if (expect == c + 1) {
          cnt[h] = v;
          return;
        }
        continue;
      }
      if (k == c + 1) {
        cnt[h] = v;
        return;
      }
      h++;
      if (h == nslots) h = 0;
    }
  }
};

// ---------------------------------------------------------------------------
// radix sort for uint64 keys
// ---------------------------------------------------------------------------
void radixSort(std::vector<uint64_t> &a) {
  size_t n = a.size();
  if (n < 2048) {
    std::sort(a.begin(), a.end());
    return;
  }
  std::vector<uint64_t> b(n);
  uint64_t *src = a.data(), *dst = b.data();
  for (int pass = 0; pass < 8; pass++) {
    size_t cnt[256];
    memset(cnt, 0, sizeof(cnt));
    int shift = pass * 8;
    for (size_t i = 0; i < n; i++) cnt[(src[i] >> shift) & 255]++;
    size_t sum = 0;
    for (int i = 0; i < 256; i++) {
      size_t c = cnt[i];
      cnt[i] = sum;
      sum += c;
    }
    for (size_t i = 0; i < n; i++) dst[cnt[(src[i] >> shift) & 255]++] = src[i];
    std::swap(src, dst);
  }
  if (src != a.data()) memcpy(a.data(), src, n * 8);
}

// ---------------------------------------------------------------------------
// batch queue between reader threads and worker threads
// ---------------------------------------------------------------------------
struct Batch {
  std::vector<char> seq;
  std::vector<uint32_t> len;
};

struct Queue {
  std::mutex m;
  std::condition_variable cv;
  std::deque<Batch *> q;
  bool done = false;
  size_t maxItems = 64;

  bool pop(Batch *&b) {
    std::unique_lock<std::mutex> lk(m);
    while (q.empty() && !done) cv.wait(lk);
    if (q.empty()) return false;
    b = q.front();
    q.pop_front();
    return true;
  }
  void push(Batch *b) {
    {
      std::lock_guard<std::mutex> lk(m);
      q.push_back(b);
    }
    cv.notify_one();
  }
  void finish() {
    {
      std::lock_guard<std::mutex> lk(m);
      done = true;
    }
    cv.notify_all();
  }
};

// ---------------------------------------------------------------------------
// assembly parameters
// ---------------------------------------------------------------------------
struct Params {
  int k = 31;
  int minCount = 2;
  int partBits = 4;  // 16 partitions
  int threads = 8;
  size_t minContig = 500;
  std::string tmpPrefix = "asmwork_";
};

struct Stats {
  uint64_t bases = 0;
  uint64_t reads = 0;
  uint64_t distinct = 0;
  uint64_t solid = 0;
  uint64_t contigs = 0;
  uint64_t contigBases = 0;
};

class Assembler {
 public:
  Assembler(const Params &p, std::vector<std::string> files, const std::string &outPath)
      : p_(p), files_(std::move(files)), outPath_(outPath) {
    nParts_ = 1u << p_.partBits;
    kmask_ = (p_.k >= 32) ? ~0ULL : ((1ULL << (2 * p_.k)) - 1);
  }

  void run() {
    phase1();
    phase2();
    phase3();
    phase4();
    cleanup();
  }
  Stats &stats() { return st_; }

 private:
  Params p_;
  std::vector<std::string> files_;
  std::string outPath_;
  uint64_t kmask_ = 0;
  uint32_t nParts_ = 16;
  std::vector<std::string> partPath_;
  std::vector<std::string> solidPath_;
  std::vector<FILE *> partFile_;
  std::vector<std::unique_ptr<std::mutex>> partMutex_;
  Table tab_;
  std::vector<uint8_t> deg_;
  Stats st_;

  // ----- phase 1: spill k-mers to partitions -------------------------
  void phase1() {
    for (uint32_t i = 0; i < nParts_; i++) {
      char nm[256];
      snprintf(nm, sizeof(nm), "%spart_%02u.bin", p_.tmpPrefix.c_str(), i);
      partPath_.push_back(nm);
      partFile_.push_back(fopen(nm, "wb"));
      if (!partFile_.back()) throw std::runtime_error(std::string("cannot create ") + nm);
      solidPath_.push_back(std::string(nm) + ".solid");
    }
    partMutex_.resize(nParts_);
    for (auto &m : partMutex_) m.reset(new std::mutex());

    int nThreads = std::max(1, p_.threads);
    std::vector<std::thread> readers;
    Queue q;
    std::atomic<bool> readerFailed(false);
    std::vector<std::thread> workers;
    for (int t = 0; t < nThreads; t++) {
      workers.emplace_back([&, t]() { worker(t, q); });
    }
    for (size_t fi = 0; fi < files_.size(); fi++) {
      readers.emplace_back([&, fi]() { reader(fi, q, readerFailed); });
    }
    for (auto &th : readers) th.join();
    q.finish();
    for (auto &th : workers) th.join();
    if (readerFailed.load()) throw std::runtime_error("failed to read input");
    for (FILE *f : partFile_) {
      if (f) fclose(f);
    }
    partFile_.clear();
    fprintf(stderr, "[metamix] phase1 done: %.1f s, %.2f Gbp read\n", nowSec(),
            st_.bases / 1e9);
  }

  static inline int baseCode(char c) {
    switch (c) {
      case 'A': case 'a': return 0;
      case 'C': case 'c': return 1;
      case 'G': case 'g': return 2;
      case 'T': case 't': return 3;
      default: return -1;
    }
  }

  void reader(size_t fileIdx, Queue &q, std::atomic<bool> &failed) {
    try {
      gzdec::Reader rd(files_[fileIdx]);
      std::string line, seq, qual;
      Batch *cur = new Batch();
      size_t seqBytes = 0;
      auto flushBatch = [&]() {
        if (cur->seq.empty()) return;
        q.push(cur);
        cur = new Batch();
        seqBytes = 0;
      };
      while (true) {
        if (!rd.getline(line)) break;
        if (line.empty()) continue;
        if (line[0] != '@' && line[0] != '>') continue;  // tolerate stray lines
        // sequence (possibly multi line)
        seq.clear();
        if (!rd.getline(line)) break;
        bool plusNext = false;
        if (!line.empty() && line[0] == '+') {
          plusNext = true;
        } else {
          seq = line;
          while (rd.getline(line)) {
            if (!line.empty() && line[0] == '+') { plusNext = true; break; }
            seq += line;
          }
        }
        if (!plusNext) break;
        // quality
        qual.clear();
        while (rd.getline(line)) {
          qual += line;
          if (qual.size() >= seq.size()) break;
        }
        if (seq.empty()) continue;
        cur->seq.insert(cur->seq.end(), seq.begin(), seq.end());
        cur->len.push_back((uint32_t)seq.size());
        st_.bases += seq.size();
        st_.reads++;
        seqBytes += seq.size();
        if (seqBytes >= (1u << 20)) flushBatch();
      }
      if (!cur->seq.empty()) q.push(cur);
      else delete cur;
    } catch (std::exception &e) {
      fprintf(stderr, "[metamix] reader error: %s\n", e.what());
      failed.store(true);
    }
  }

  void worker(int tid, Queue &q) {
    const size_t kBuf = 1u << 15;  // 32k keys per partition buffer
    std::vector<std::vector<uint64_t>> buf(nParts_);
    for (uint32_t i = 0; i < nParts_; i++) buf[i].reserve(kBuf);
    Batch *b = nullptr;
    while (q.pop(b)) {
      size_t off = 0;
      for (size_t r = 0; r < b->len.size(); r++) {
        uint32_t L = b->len[r];
        const char *s = b->seq.data() + off;
        off += L;
        if (L < (uint32_t)p_.k) continue;
        uint64_t f = 0, rcomp = 0;
        int run = 0;
        for (uint32_t i = 0; i < L; i++) {
          int bc = baseCode(s[i]);
          if (bc < 0) { run = 0; f = 0; rcomp = 0; continue; }
          f = ((f << 2) | (uint64_t)bc) & kmask_;
          rcomp = (rcomp >> 2) | ((uint64_t)(3 - bc) << (2 * (p_.k - 1)));
          if (++run < p_.k) continue;
          uint64_t c = (f < rcomp) ? f : rcomp;
          uint32_t part = (uint32_t)(mix64(c) & (nParts_ - 1));
          buf[part].push_back(c);
          if (buf[part].size() >= kBuf) flushPart(part, buf[part]);
        }
      }
      delete b;
    }
    for (uint32_t i = 0; i < nParts_; i++) flushPart(i, buf[i]);
  }

  void flushPart(uint32_t part, std::vector<uint64_t> &v) {
    if (v.empty()) return;
    std::lock_guard<std::mutex> lk(*partMutex_[part]);
    fwrite(v.data(), sizeof(uint64_t), v.size(), partFile_[part]);
    v.clear();
  }

  // ----- phase 2: sort partitions, keep solid k-mers ------------------
  void phase2() {
    int nThreads = std::max(1, p_.threads);
    std::atomic<uint32_t> nextPart(0);
    std::atomic<uint64_t> totalSolid(0);
    std::vector<std::thread> th;
    for (int t = 0; t < nThreads; t++) {
      th.emplace_back([&]() {
        std::vector<uint64_t> keys;
        for (;;) {
          uint32_t p = nextPart.fetch_add(1);
          if (p >= nParts_) break;
          FILE *f = fopen(partPath_[p].c_str(), "rb");
          if (!f) continue;
          fseek(f, 0, SEEK_END);
          long sz = ftell(f);
          fseek(f, 0, SEEK_SET);
          size_t n = (size_t)(sz / 8);
          keys.resize(n);
          if (n && fread(keys.data(), 8, n, f) != n) {
            fclose(f);
            continue;
          }
          fclose(f);
          radixSort(keys);
          FILE *o = fopen(solidPath_[p].c_str(), "wb");
          uint64_t prev = 0;
          uint64_t cnt = 0;
          bool have = false;
          uint64_t solid = 0;
          for (size_t i = 0; i < n; i++) {
            uint64_t v = keys[i];
            if (have && v == prev) {
              cnt++;
              continue;
            }
            if (have && cnt >= (uint64_t)p_.minCount) {
              fwrite(&prev, 8, 1, o);
              uint8_t cc = (uint8_t)(cnt > 255 ? 255 : cnt);
              fwrite(&cc, 1, 1, o);
              solid++;
            }
            prev = v;
            cnt = 1;
            have = true;
          }
          if (have && cnt >= (uint64_t)p_.minCount) {
            fwrite(&prev, 8, 1, o);
            uint8_t cc = (uint8_t)(cnt > 255 ? 255 : cnt);
            fwrite(&cc, 1, 1, o);
            solid++;
          }
          fclose(o);
          totalSolid.fetch_add(solid);
        }
      });
    }
    for (auto &x : th) x.join();
    st_.solid = totalSolid.load();
    st_.distinct = st_.solid;
    fprintf(stderr, "[metamix] phase2 done: %.1f s, %llu solid k-mers\n", nowSec(),
            (unsigned long long)st_.solid);
  }

  // ----- phase 3: load solid k-mers into the hash table ---------------
  void phase3() {
    uint64_t n = st_.solid;
    tab_.init(n + 16);
    fprintf(stderr, "[metamix] phase3 table: %.2f GB slots\n", tab_.bytes() / 1e9);
    int nThreads = std::max(1, p_.threads);
    std::atomic<uint32_t> nextPart(0);
    std::vector<std::thread> th;
    for (int t = 0; t < nThreads; t++) {
      th.emplace_back([&]() {
        std::vector<uint8_t> raw;
        for (;;) {
          uint32_t p = nextPart.fetch_add(1);
          if (p >= nParts_) break;
          FILE *f = fopen(solidPath_[p].c_str(), "rb");
          if (!f) continue;
          fseek(f, 0, SEEK_END);
          long sz = ftell(f);
          fseek(f, 0, SEEK_SET);
          size_t nrec = (size_t)(sz / 9);
          raw.resize(nrec * 9);
          if (nrec && fread(raw.data(), 9, nrec, f) != nrec) {
            fclose(f);
            continue;
          }
          fclose(f);
          for (size_t i = 0; i < nrec; i++) {
            uint64_t key;
            memcpy(&key, raw.data() + 9 * i, 8);
            uint8_t c = raw[9 * i + 8];
            tab_.insert(key, c);
          }
        }
      });
    }
    for (auto &x : th) x.join();
    fprintf(stderr, "[metamix] phase3 done: %.1f s\n", nowSec());
  }

  // ----- phase 4: degrees, unitigs, output ----------------------------
  struct NodeInfo {
    uint8_t deg;  // bits0-1: outdegF (0,1,2=many), bits2-3: outdegR
  };

  void phase4() {
    uint64_t nslots = tab_.key.size();
    deg_.assign(nslots, 0);
    int nThreads = std::max(1, p_.threads);
    std::atomic<uint64_t> next(0);
    const uint64_t chunk = 1u << 20;
    std::vector<std::thread> th;
    for (int t = 0; t < nThreads; t++) {
      th.emplace_back([&]() {
        for (;;) {
          uint64_t start = next.fetch_add(chunk);
          if (start >= nslots) break;
          uint64_t end = std::min(nslots, start + chunk);
          for (uint64_t s = start; s < end; s++) {
            uint64_t kv = __atomic_load_n(&tab_.key[s], __ATOMIC_RELAXED);
            if (!kv) continue;
            uint64_t c = kv - 1;
            uint64_t rc = rcKmer(c, p_.k);
            uint8_t d = 0;
            // forward orientation
            int cntF = 0;
            for (int b = 0; b < 4; b++) {
              uint64_t xb = ((c << 2) & kmask_) | (uint64_t)b;
              uint64_t rcb = ((uint64_t)(3 - b) << (2 * (p_.k - 1))) | (rc >> 2);
              uint64_t canon = (xb < rcb) ? xb : rcb;
              if (tab_.find(canon) >= 0) cntF++;
            }
            int cntR = 0;
            for (int b = 0; b < 4; b++) {
              uint64_t yb = ((rc << 2) & kmask_) | (uint64_t)b;
              uint64_t rcy = ((uint64_t)(3 - b) << (2 * (p_.k - 1))) | (c >> 2);
              uint64_t canon = (yb < rcy) ? yb : rcy;
              if (tab_.find(canon) >= 0) cntR++;
            }
            d = (uint8_t)((cntF > 1 ? 2 : cntF) | ((cntR > 1 ? 2 : cntR) << 2));
            deg_[s] = d;
          }
        }
      });
    }
    for (auto &x : th) x.join();
    fprintf(stderr, "[metamix] phase4a done: %.1f s\n", nowSec());

    // visit state per canonical node: bit0 = forward strand walked,
    // bit1 = reverse strand walked.  bit2 marks the node as used by an
    // emitted unitig (blocks re-emitting the same unitig backwards).
    std::vector<uint8_t> vis(nslots, 0);
    std::mutex outMutex;
    FILE *out = fopen(outPath_.c_str(), "w");
    if (!out) throw std::runtime_error("cannot create output " + outPath_);
    std::atomic<uint64_t> contigCounter(0);
    std::atomic<uint64_t> nextNode(0);
    std::atomic<uint64_t> nContigs(0);
    std::atomic<uint64_t> contigBases(0);

    auto emit = [&](const std::string &seq) {
      if (seq.size() < p_.minContig) return;
      std::lock_guard<std::mutex> lk(outMutex);
      char hdr[128];
      uint64_t id = contigCounter.fetch_add(1);
      int hn = snprintf(hdr, sizeof(hdr), ">contig_%llu len=%llu\n",
                        (unsigned long long)id, (unsigned long long)seq.size());
      fwrite(hdr, 1, hn, out);
      size_t pos = 0;
      while (pos < seq.size()) {
        size_t n = std::min<size_t>(80, seq.size() - pos);
        fwrite(seq.data() + pos, 1, n, out);
        fputc('\n', out);
        pos += n;
      }
      nContigs.fetch_add(1);
      contigBases.fetch_add(seq.size());
    };

    // The walk is deterministic: nodes are processed in slot order and every
    // node can be claimed by only one unitig.  A unitig is therefore emitted
    // exactly once even though both of its ends qualify as a start.
    std::string seq;
    for (uint64_t s = 0; s < nslots; s++) {
      uint64_t kv = __atomic_load_n(&tab_.key[s], __ATOMIC_RELAXED);
      if (!kv) continue;
      if (__atomic_load_n(&vis[s], __ATOMIC_RELAXED) & 4) continue;
      uint8_t d = deg_[s];
      int cntF = d & 3;
      int cntR = (d >> 2) & 3;
      // a strand state starts a unitig when its in-degree is not one.
      // in-degree of the forward strand == reverse out-degree and
      // vice versa, so the two strand states swap the two counts.
      if (cntR != 1) tryWalk(s, 0, seq, vis, emit);
      else if (cntF != 1) tryWalk(s, 1, seq, vis, emit);
    }

    // leftover cycles: nodes that were never part of an emitted unitig
    for (uint64_t s = 0; s < nslots; s++) {
      uint64_t kv = __atomic_load_n(&tab_.key[s], __ATOMIC_RELAXED);
      if (!kv) continue;
      if (__atomic_load_n(&vis[s], __ATOMIC_RELAXED) & 4) continue;
      tryWalk(s, 0, seq, vis, emit);
    }

    fclose(out);
    st_.contigs = nContigs.load();
    st_.contigBases = contigBases.load();
    fprintf(stderr, "[metamix] phase4 done: %.1f s, %llu contigs, %llu bp\n", nowSec(),
            (unsigned long long)st_.contigs, (unsigned long long)st_.contigBases);
  }

  // Walk the maximal non branching path that starts at slot s in the forward
  // orientation.  Returns true if a path was emitted.
  template <typename Emit>
  bool tryWalk(uint64_t s, int side, std::string &seq, std::vector<uint8_t> &vis,
               Emit &emit) {
    uint8_t sideBit = (uint8_t)(1u << side);
    uint8_t cur = __atomic_load_n(&vis[s], __ATOMIC_RELAXED);
    if (cur & sideBit) return false;
    if (cur & 4) return false;  // node already covered by an emitted unitig
    if (!__atomic_compare_exchange_n(&vis[s], &cur, (uint8_t)(cur | sideBit | 4),
                                     false, __ATOMIC_RELAXED, __ATOMIC_RELAXED))
      return false;

    seq.clear();
    uint64_t c = tab_.key[s] - 1;
    uint64_t v = (side == 0) ? c : rcKmer(c, p_.k);
    for (int i = p_.k - 1; i >= 0; i--)
      seq.push_back(baseChar((v >> (2 * i)) & 3ULL));

    for (;;) {
      uint64_t rv = rcKmer(v, p_.k);
      int nsucc = 0;
      int app = -1;
      uint64_t nslot = 0;
      int nside = 0;
      for (int b = 0; b < 4; b++) {
        uint64_t x = ((v << 2) & kmask_) | (uint64_t)b;
        uint64_t rx = ((uint64_t)(3 - b) << (2 * (p_.k - 1))) | (rv >> 2);
        uint64_t canon = (x < rx) ? x : rx;
        long sl = tab_.find(canon);
        if (sl >= 0) {
          nsucc++;
          if (nsucc > 1) break;
          app = b;
          nslot = (uint64_t)sl;
          nside = (canon == x) ? 0 : 1;
        }
      }
      if (nsucc != 1) break;
      uint8_t nb = (uint8_t)(1u << nside);
      uint8_t nv = __atomic_load_n(&vis[nslot], __ATOMIC_RELAXED);
      if (nv & nb) break;
      uint8_t nd = deg_[nslot];
      int inDeg = (nside == 0) ? ((nd >> 2) & 3) : (nd & 3);
      if (inDeg != 1) break;
      seq.push_back(baseChar((uint64_t)app));
      __atomic_fetch_or(&vis[nslot], (uint8_t)(nb | 4), __ATOMIC_RELAXED);
      v = ((v << 2) & kmask_) | (uint64_t)app;
    }
    emit(seq);
    return true;
  }

  void cleanup() {
    for (auto &p : partPath_) {
      remove(p.c_str());
      remove((p + ".solid").c_str());
    }
  }
};

}  // namespace

int main(int argc, char **argv) {
  gStart = Clock::now();
  if (argc < 4) {
    fprintf(stderr, "usage: %s <manifest.tsv> <out.fa> <threads>\n", argv[0]);
    return 1;
  }
  std::string manifest = argv[1];
  std::string outPath = argv[2];
  int threads = atoi(argv[3]);
  if (threads < 1) threads = 1;

  std::vector<Row> rows;
  try {
    rows = readManifest(manifest);
  } catch (std::exception &e) {
    fprintf(stderr, "error: %s\n", e.what());
    return 1;
  }
  if (rows.empty()) {
    fprintf(stderr, "error: manifest has no usable rows\n");
    return 1;
  }
  std::string base = dirName(manifest);

  // group rows by sample so that a mixed technology sample is assembled together
  std::vector<std::string> order;
  std::vector<std::vector<Row>> groups;
  for (auto &r : rows) {
    size_t idx = order.size();
    for (size_t i = 0; i < order.size(); i++)
      if (order[i] == r.sample) { idx = i; break; }
    if (idx == order.size()) {
      order.push_back(r.sample);
      groups.push_back({r});
    } else {
      groups[idx].push_back(r);
    }
  }

  for (size_t g = 0; g < groups.size(); g++) {
    Params p;
    p.threads = threads;
    bool hasOnt = false, hasIllumina = false, hasHifi = false;
    std::vector<std::string> files;
    for (auto &r : groups[g]) {
      for (auto &f : r.files) {
        std::string path = f;
        if (!path.empty() && path[0] != '/') path = base + "/" + path;
        files.push_back(path);
      }
      std::string t = r.tech;
      for (auto &ch : t) ch = (char)tolower(ch);
      if (t.find("ont") != std::string::npos || t.find("nanopore") != std::string::npos)
        hasOnt = true;
      else if (t.find("hifi") != std::string::npos || t.find("pacbio") != std::string::npos)
        hasHifi = true;
      else
        hasIllumina = true;
    }
    if (hasOnt) {
      p.k = 21;
      p.minCount = 3;
    } else {
      p.k = 31;
      p.minCount = 2;
    }
    (void)hasHifi;
    (void)hasIllumina;
    fprintf(stderr, "[metamix] sample %s: %zu files, k=%d, minCount=%d\n",
            order[g].c_str(), files.size(), p.k, p.minCount);
    try {
      Assembler assembler(p, files, outPath);
      assembler.run();
    } catch (std::exception &e) {
      fprintf(stderr, "error: %s\n", e.what());
      return 1;
    }
  }
  return 0;
}
