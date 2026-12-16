// Minimal original gzip/DEFLATE reader.
//
// The benchmark environment has no zlib headers and no guarantee that a
// gzip binary exists, so this file implements just enough RFC1951/RFC1952
// to stream a gzip compressed FASTA/FASTQ file.  The decoder is written from
// the format description: canonical Huffman codes, a 15 bit direct lookup
// table and a resumable bit reader.
#pragma once

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>
#include <stdexcept>

namespace gzdec {

struct Huff {
  uint16_t count[16];
  std::vector<uint16_t> symbol;
};

struct FastTable {
  static const int kBits = 15;
  std::vector<uint8_t> len;
  std::vector<uint16_t> sym;
};

// ---------------------------------------------------------------------------
// Bit reader: keeps a 64 bit accumulator, refills from the FILE on demand.
// ---------------------------------------------------------------------------
class Bits {
 public:
  explicit Bits(FILE *f = nullptr) : f_(f) {}

  FILE *f_;
  std::vector<uint8_t> buf_;
  size_t pos_ = 0, end_ = 0;
  bool eof_ = false;
  uint64_t acc_ = 0;
  int cnt_ = 0;

  bool refill() {
    if (pos_) {
      if (end_ > pos_) memmove(buf_.data(), buf_.data() + pos_, end_ - pos_);
      end_ -= pos_;
      pos_ = 0;
    }
    const size_t kChunk = 1u << 18;
    if (end_ + kChunk > buf_.size()) buf_.resize(end_ + kChunk);
    size_t n = fread(buf_.data() + end_, 1, kChunk, f_);
    end_ += n;
    if (n == 0) eof_ = true;
    return n > 0;
  }

  // Make sure at least `need` (<= 31) bits are buffered.
  bool ensure(int need) {
    while (cnt_ < need) {
      if (pos_ == end_ && !refill()) return false;
      acc_ |= (uint64_t)buf_[pos_++] << cnt_;
      cnt_ += 8;
    }
    return true;
  }

  int getbit() {
    if (!ensure(1)) return -1;
    int b = (int)(acc_ & 1ULL);
    acc_ >>= 1;
    cnt_--;
    return b;
  }

  uint32_t getbits(int n) {
    if (n == 0) return 0;
    if (!ensure(n)) {
      uint32_t v = (uint32_t)(acc_ & ((1ULL << n) - 1));
      acc_ >>= n;
      cnt_ -= n;
      if (cnt_ < 0) cnt_ = 0;
      return v;
    }
    uint32_t v = (uint32_t)(acc_ & ((1ULL << n) - 1));
    acc_ >>= n;
    cnt_ -= n;
    return v;
  }

  void alignByte() {
    int drop = cnt_ & 7;
    acc_ >>= drop;
    cnt_ -= drop;
  }
};

inline void buildHuff(const uint8_t *lengths, int n, Huff &h) {
  memset(h.count, 0, sizeof(h.count));
  for (int i = 0; i < n; i++) h.count[lengths[i]]++;
  h.count[0] = 0;
  int offs[16];
  offs[1] = 0;
  for (int len = 1; len < 15; len++) offs[len + 1] = offs[len] + h.count[len];
  h.symbol.assign(n, 0);
  for (int i = 0; i < n; i++)
    if (lengths[i]) h.symbol[offs[lengths[i]]++] = (uint16_t)i;
}

inline void buildFast(const Huff &h, FastTable &f) {
  const int kSize = 1 << FastTable::kBits;
  f.len.assign(kSize, 0);
  f.sym.assign(kSize, 0);
  int code = 0, index = 0;
  for (int len = 1; len <= 15; len++) {
    for (int i = 0; i < h.count[len]; i++) {
      int sym = h.symbol[index + i];
      int c = code + i;
      int rev = 0;
      for (int b = 0; b < len; b++) rev = (rev << 1) | ((c >> b) & 1);
      for (int j = rev; j < kSize; j += (1 << len)) {
        f.len[j] = (uint8_t)len;
        f.sym[j] = (uint16_t)sym;
      }
    }
    index += h.count[len];
    code = (code + h.count[len]) << 1;
  }
}

// Decode one symbol.  Returns -1 on error/EOF.
inline int decodeSym(Bits &b, const FastTable &f, const Huff &h) {
  if (b.ensure(FastTable::kBits)) {
    uint32_t idx = (uint32_t)(b.acc_ & ((1ULL << FastTable::kBits) - 1));
    uint8_t l = f.len[idx];
    if (l) {
      b.acc_ >>= l;
      b.cnt_ -= l;
      return f.sym[idx];
    }
  }
  // Slow path (near end of stream or corrupt table).
  int code = 0, first = 0, index = 0;
  for (int len = 1; len <= 15; len++) {
    int bit = b.getbit();
    if (bit < 0) return -1;
    code |= bit;
    int cnt = h.count[len];
    if (code - first < cnt) return h.symbol[index + (code - first)];
    index += cnt;
    first += cnt;
    first <<= 1;
    code <<= 1;
  }
  return -1;
}

static const uint16_t kLenBase[29] = {3,  4,  5,  6,  7,  8,  9,  10, 11,  13,
                                       15, 17, 19, 23, 27, 31, 35, 43, 51,  59,
                                       67, 83, 99, 115, 131, 163, 195, 227, 258};
static const uint8_t kLenExtra[29] = {0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2,
                                      2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0};
static const uint16_t kDistBase[30] = {
    1,    2,    3,    4,    5,    7,     9,     13,    17,  25,
    33,   49,   65,   97,   129,  193,   257,   385,   513, 769,
    1025, 1537, 2049, 3073, 4097, 6145,  8193,  12289, 16385, 24577};
static const uint8_t kDistExtra[30] = {0, 0, 0,  0,  1,  1,  2,  2,  3,  3,
                                       4, 4, 5,  5,  6,  6,  7,  7,  8,  8,
                                       9, 9, 10, 10, 11, 11, 12, 12, 13, 13};

class Reader {
 public:
  explicit Reader(const std::string &path) {
    f_ = fopen(path.c_str(), "rb");
    if (!f_) throw std::runtime_error("cannot open " + path);
    unsigned char magic[2] = {0, 0};
    size_t got = fread(magic, 1, 2, f_);
    isGz_ = (got == 2 && magic[0] == 0x1f && magic[1] == 0x8b);
    if (isGz_) {
      bits_.f_ = f_;
      fseek(f_, 0, SEEK_SET);
      state_ = kHeader;
    } else {
      fseek(f_, 0, SEEK_SET);
      state_ = kPlain;
    }
    plainBuf_.resize(1 << 18);
    out_.resize((1 << 20) + kHist);
  }
  ~Reader() {
    if (f_) fclose(f_);
  }

  bool isGz() const { return isGz_; }

  // Read up to n bytes; returns the number of bytes obtained (0 at EOF).
  size_t read(char *dst, size_t n) {
    if (!isGz_) return fread(dst, 1, n, f_);
    size_t done = 0;
    while (done < n) {
      if (outR_ < outEnd_) {
        size_t take = outEnd_ - outR_;
        if (take > n - done) take = n - done;
        memcpy(dst + done, out_.data() + outR_, take);
        outR_ += take;
        done += take;
        continue;
      }
      if (!decodeChunk()) break;
    }
    return done;
  }

  // Read one line (without the newline).  Returns false at EOF with no data.
  bool getline(std::string &out) {
    out.clear();
    bool any = false;
    while (true) {
      if (isGz_) {
        if (outR_ >= outEnd_ && !decodeChunk()) return any;
        while (outR_ < outEnd_) {
          char c = (char)out_[outR_++];
          any = true;
          if (c == '\n') {
            if (!out.empty() && out.back() == '\r') out.pop_back();
            return true;
          }
          out.push_back(c);
        }
      } else {
        size_t n = fread(plainBuf_.data(), 1, plainBuf_.size(), f_);
        if (n == 0) return any;
        for (size_t i = 0; i < n; i++) {
          char c = (char)plainBuf_[i];
          any = true;
          if (c == '\n') {
            if (!out.empty() && out.back() == '\r') out.pop_back();
            return true;
          }
          out.push_back(c);
        }
      }
    }
  }

 private:
  enum { kPlain = 0, kHeader, kBlockHdr, kStored, kHuff, kTrailer, kDone };
  static const size_t kHist = 32768;

  FILE *f_ = nullptr;
  bool isGz_ = false;
  int state_ = kPlain;
  Bits bits_;
  FastTable lit_, dist_;
  Huff litH_, distH_;
  size_t storedLeft_ = 0;
  bool lastBlock_ = false;
  std::vector<uint8_t> out_;
  size_t chunkStart_ = 0, outR_ = 0, outW_ = 0, outEnd_ = 0;
  std::vector<uint8_t> plainBuf_;

  bool readByte(uint8_t &b) {
    if (!bits_.ensure(8)) return false;
    b = (uint8_t)(bits_.acc_ & 0xff);
    bits_.acc_ >>= 8;
    bits_.cnt_ -= 8;
    return true;
  }

  bool gzipHeader() {
    uint8_t b[10];
    for (int i = 0; i < 10; i++)
      if (!readByte(b[i])) return false;
    if (b[0] != 0x1f || b[1] != 0x8b || b[2] != 8) return false;
    uint8_t flg = b[3];
    if (flg & 4) {  // FEXTRA
      uint8_t lo, hi;
      if (!readByte(lo) || !readByte(hi)) return false;
      uint32_t xlen = (uint32_t)lo | ((uint32_t)hi << 8);
      for (uint32_t i = 0; i < xlen; i++) {
        uint8_t t;
        if (!readByte(t)) return false;
      }
    }
    if (flg & 8) {  // FNAME
      uint8_t c;
      do {
        if (!readByte(c)) return false;
      } while (c);
    }
    if (flg & 16) {  // FCOMMENT
      uint8_t c;
      do {
        if (!readByte(c)) return false;
      } while (c);
    }
    if (flg & 2) {  // FHCRC
      uint8_t c;
      if (!readByte(c) || !readByte(c)) return false;
    }
    bits_.alignByte();
    return true;
  }

  bool fixedTables() {
    uint8_t lengths[288];
    int i = 0;
    for (; i < 144; i++) lengths[i] = 8;
    for (; i < 256; i++) lengths[i] = 9;
    for (; i < 280; i++) lengths[i] = 7;
    for (; i < 288; i++) lengths[i] = 8;
    buildHuff(lengths, 288, litH_);
    buildFast(litH_, lit_);
    uint8_t dl[30];
    for (i = 0; i < 30; i++) dl[i] = 5;
    buildHuff(dl, 30, distH_);
    buildFast(distH_, dist_);
    return true;
  }

  bool dynamicTables() {
    if (!bits_.ensure(14)) return false;
    int hlit = (int)bits_.getbits(5) + 257;
    int hdist = (int)bits_.getbits(5) + 1;
    int hclen = (int)bits_.getbits(4) + 4;
    static const int kOrder[19] = {16, 17, 18, 0, 8,  7, 9,  6, 10, 5,
                                   11, 4,  12, 3, 13, 2, 14, 1, 15};
    uint8_t clen[19];
    memset(clen, 0, sizeof(clen));
    for (int i = 0; i < hclen; i++) {
      if (!bits_.ensure(3)) return false;
      clen[kOrder[i]] = (uint8_t)bits_.getbits(3);
    }
    Huff clH;
    buildHuff(clen, 19, clH);
    FastTable clF;
    buildFast(clH, clF);
    std::vector<uint8_t> lengths(hlit + hdist, 0);
    int i = 0;
    while (i < hlit + hdist) {
      int sym = decodeSym(bits_, clF, clH);
      if (sym < 0) return false;
      if (sym < 16) {
        lengths[i++] = (uint8_t)sym;
      } else if (sym == 16) {
        if (i == 0) return false;
        if (!bits_.ensure(2)) return false;
        int rep = 3 + (int)bits_.getbits(2);
        uint8_t prev = lengths[i - 1];
        while (rep-- && i < hlit + hdist) lengths[i++] = prev;
      } else if (sym == 17) {
        if (!bits_.ensure(3)) return false;
        int rep = 3 + (int)bits_.getbits(3);
        while (rep-- && i < hlit + hdist) lengths[i++] = 0;
      } else {
        if (!bits_.ensure(7)) return false;
        int rep = 11 + (int)bits_.getbits(7);
        while (rep-- && i < hlit + hdist) lengths[i++] = 0;
      }
    }
    buildHuff(lengths.data(), hlit, litH_);
    buildFast(litH_, lit_);
    buildHuff(lengths.data() + hlit, hdist, distH_);
    buildFast(distH_, dist_);
    return true;
  }

  // Produce more decompressed bytes.  Returns false at end of file.
  bool decodeChunk() {
    if (state_ == kPlain) return false;
    if (state_ == kDone) {
      // Look for another gzip member.
      uint8_t b0, b1;
      if (!bits_.ensure(8)) return false;
      b0 = (uint8_t)(bits_.acc_ & 0xff);
      bits_.acc_ >>= 8;
      bits_.cnt_ -= 8;
      if (!bits_.ensure(8)) return false;
      b1 = (uint8_t)(bits_.acc_ & 0xff);
      bits_.acc_ >>= 8;
      bits_.cnt_ -= 8;
      if (b0 != 0x1f || b1 != 0x8b) return false;
      bits_.alignByte();
      state_ = kHeader;
    }
    // keep the tail of the previous chunk so that matches can look back
    size_t hist = outW_;
    if (hist > kHist) hist = kHist;
    if (hist) memmove(out_.data(), out_.data() + (outW_ - hist), hist);
    chunkStart_ = hist;
    outW_ = hist;
    outR_ = hist;
    while (outW_ + 300 < out_.size()) {
      switch (state_) {
        case kHeader: {
          if (!gzipHeader()) { outEnd_ = outW_; return outW_ > chunkStart_; }
          state_ = kBlockHdr;
          break;
        }
        case kBlockHdr: {
          if (!bits_.ensure(3)) { outEnd_ = outW_; return outW_ > chunkStart_; }
          uint32_t final = bits_.getbits(1);
          uint32_t type = bits_.getbits(2);
          if (type == 0) {
            bits_.alignByte();
            uint8_t lo, hi, nlo, nhi;
            if (!readByte(lo) || !readByte(hi) || !readByte(nlo) || !readByte(nhi)) {
              outEnd_ = outW_;
              return outW_ > chunkStart_;
            }
            storedLeft_ = (size_t)lo | ((size_t)hi << 8);
            state_ = kStored;
          } else if (type == 1) {
            fixedTables();
            state_ = kHuff;
          } else if (type == 2) {
            if (!dynamicTables()) { outEnd_ = outW_; return outW_ > chunkStart_; }
            state_ = kHuff;
          } else {
            outEnd_ = outW_;
            return outW_ > chunkStart_;
          }
          lastBlock_ = (final != 0);
          break;
        }
        case kStored: {
          while (storedLeft_ > 0 && outW_ < out_.size()) {
            if (bits_.cnt_ >= 8) {
              out_[outW_++] = (uint8_t)(bits_.acc_ & 0xff);
              bits_.acc_ >>= 8;
              bits_.cnt_ -= 8;
              storedLeft_--;
              continue;
            }
            if (bits_.pos_ == bits_.end_ && !bits_.refill()) {
              outEnd_ = outW_;
              return outW_ > chunkStart_;
            }
            size_t avail = bits_.end_ - bits_.pos_;
            size_t take = storedLeft_;
            if (take > avail) take = avail;
            if (take > out_.size() - outW_) take = out_.size() - outW_;
            if (take == 0) break;
            memcpy(out_.data() + outW_, bits_.buf_.data() + bits_.pos_, take);
            bits_.pos_ += take;
            outW_ += take;
            storedLeft_ -= take;
          }
          if (storedLeft_ == 0) state_ = lastBlock_ ? kTrailer : kBlockHdr;
          break;
        }
        case kHuff: {
          while (outW_ + 300 < out_.size()) {
            int sym = decodeSym(bits_, lit_, litH_);
            if (sym < 0) { outEnd_ = outW_; return outW_ > chunkStart_; }
            if (sym < 256) {
              out_[outW_++] = (uint8_t)sym;
            } else if (sym == 256) {
              state_ = lastBlock_ ? kTrailer : kBlockHdr;
              break;
            } else {
              sym -= 257;
              if (sym >= 29) { outEnd_ = outW_; return outW_ > chunkStart_; }
              if (!bits_.ensure(kLenExtra[sym])) { outEnd_ = outW_; return outW_ > chunkStart_; }
              size_t len = kLenBase[sym] + bits_.getbits(kLenExtra[sym]);
              int dsym = decodeSym(bits_, dist_, distH_);
              if (dsym < 0 || dsym >= 30) { outEnd_ = outW_; return outW_ > chunkStart_; }
              if (!bits_.ensure(kDistExtra[dsym])) { outEnd_ = outW_; return outW_ > chunkStart_; }
              size_t dist = kDistBase[dsym] + bits_.getbits(kDistExtra[dsym]);
              if (dist > outW_) { outEnd_ = outW_; return outW_ > chunkStart_; }
              size_t from = outW_ - dist;
              for (size_t i = 0; i < len; i++) out_[outW_++] = out_[from + i];
            }
          }
          break;
        }
        case kTrailer: {
          bits_.alignByte();
          for (int i = 0; i < 8; i++) {
            uint8_t t;
            if (!readByte(t)) { outEnd_ = outW_; return outW_ > chunkStart_; }
          }
          state_ = kDone;
          break;
        }
        default:
          outEnd_ = outW_;
          return outW_ > chunkStart_;
      }
    }
    outEnd_ = outW_;
    outR_ = chunkStart_;
    return outW_ > chunkStart_;
  }
};

}  // namespace gzdec
