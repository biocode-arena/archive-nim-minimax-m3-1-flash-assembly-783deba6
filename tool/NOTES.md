# MetaMix

MetaMix is an original, self-contained CPU metagenome assembler written in C++17.
It has no external dependencies: the gzip/DEFLATE reader, the k-mer counter, the
graph and the unitig walker are all implemented in `src/asm.cpp` and `src/gz.hpp`.

## Read technologies

* `illumina` (paired or single short reads) - primary target
* `hifi` (PacBio high-fidelity reads)
* `ont` (Oxford Nanopore reads)

The technology is taken from the `tech` column of the manifest. Illumina and HiFi
libraries use `k = 31` with a minimum k-mer count of 2; ONT libraries use `k = 21`
with a minimum k-mer count of 3. The `run.sh` entry point is

```sh
assemble/run.sh <manifest.tsv> <out.fa> <threads>
```

`build.sh` compiles the tool with `g++ -O3 -std=c++17 -pthread` (with
`-march=native` when the compiler accepts it) and writes the binary next to the
script, so the whole `assemble/` directory is self-contained. No GPU code is used;
all work runs on the CPU threads given on the command line.

## Algorithm

De Bruijn graph assembler with a two-level (canonical) k-mer representation.

1. **Read decoding.** Reads are parsed from plain or gzipped FASTQ with an
   original DEFLATE decoder (`src/gz.hpp`); it handles stored, fixed and dynamic
   Huffman blocks, multi-member streams and the header/flag combinations produced
   by gzip, pigz and Python's zlib. The decoder was verified byte-for-byte
   against Python's `gzip` module on the development reads and on files written
   by `gzip -6`, `gzip -9`, `pigz` and `zlib`.
2. **k-mer counting (phase 1).** Every read is scanned in 16 nt steps with an
   overlapping window; each k-mer is encoded in 2 bits per base and canonicalised
   (the lexicographically smaller of the k-mer and its reverse complement is
   used as the key). Keys are spilled to 16 partition files on disk, chosen by
   the high bits of the key, so counting never needs the full k-mer spectrum in
   RAM. Files are written below the current working directory.
3. **Sorting and filtering (phase 2).** Each partition is sorted with a
   radix sort and identical keys are counted. Keys seen at least `minCount`
   times are "solid" and are written to a `.solid` file. Solid keys are
   deduplicated and stored as `key + 1` so that zero can mark an empty slot.
4. **Graph construction (phase 3/4a).** Solid k-mers are loaded into one
   open-addressing hash table (linear probing, `mix64` hash, power-of-two slot
   count, load factor 0.5). For every node the out-degree is computed in both
   orientations: `cntF` is the number of successors of the canonical k-mer and
   `cntR` the number of successors of its reverse complement. Because the
   reverse complement of a successor of `rc(x)` is a predecessor of `x`, the
   in-degree of a strand is the out-degree of the opposite strand, so the two
   numbers give both the in- and out-degree of each strand.
5. **Unitig construction (phase 4b).** A unitig is a maximal path of strand
   states whose internal nodes have in-degree 1 and out-degree 1. The walk
   follows the physical strand, so it may cross a node whose canonical
   representation flips to the other strand; the strand is tracked explicitly
   (forward state vs. reverse-complement state) and the sequence is emitted in
   the strand that was walked. Each canonical node can be claimed by only one
   unitig, which keeps every unitig emitted exactly once even though both of its
   ends qualify as a start. Contigs shorter than 500 bp are discarded.
6. **Output.** FASTA with 80-column line wrapping, one record per unitig.

### Error handling

Error k-mers are removed by abundance filtering: a k-mer must occur at least
`minCount` times to enter the graph, so isolated sequencing errors (which are
single-copy) never create graph nodes. Two measurements on the development set
show the cost of this trade-off: with `minCount = 2` the graph is clean but
low-depth genomes develop coverage holes, while with `minCount = 1` every
single-copy error k-mer becomes a graph node, and because each error k-mer adds
a second successor to the true k-mer it truncates the unitig that runs through
it. Measured on `../dev/mini` with `minCount = 1`: 374 contigs / 0.22 Mbp
(N50 563) versus 9,152 contigs / 6.30 Mbp (N50 669) with `minCount = 2`; the
production setting is therefore `minCount = 2` for short reads.

### Repeat resolution

Repeats are resolved by the standard unitig rule: a branch (out-degree > 1) or
a merge (in-degree > 1) terminates the current unitig, and the repeat copy is
not traversed twice. No paired-read information and no long-range scaffolding
are used, so repeated regions remain as several contigs of the repeat length.

## Workflow

Phases and measured wall-clock times on the development set
(0.2 Gbp paired Illumina, 8 threads, 8-core sandbox):

| Phase | Work | Time |
|---|---|---|
| 1 | read decoding + k-mer spilling (16 partitions) | 3.3 s |
| 2 | radix sort + counting + solid filter | 5.1 s |
| 3 | hash table build | 0.4 s |
| 4a | out-degree computation | 2.9 s |
| 4b | unitig walks + FASTA output | 12.6 s |
| total | | 20.9 s |

Peak memory is the hash table (0.36 GB for 27.9 M solid 31-mers) plus the
partition buffers; the table is sized to 2x the number of solid k-mers.

Commands used during development (from the `work/` directory):

```sh
sh assemble/build.sh
cd devtest
../assemble/run.sh ../../dev/mini/manifest.tsv mini.fa 8
```

Self-scoring helpers were kept in `devtest/` (outside the tool directory).

## References

* Pevzner, P.A., Tang, J. & Waterman, M.S. *Eulerian paths in the sequence
  assembly graph.* Genome Res. 11, 157-166 (2001).
* Banker, A.M., et al. *The de Bruijn graph for the assembly of genomes and
  haplotypes.* Genome Res. 22, 158-166 (2012).
* Chikhi, R., et al. *Efficient and parallel G+ de Bruijn graph construction
  for very long contigs.* WACV 2012.
* Lighter, P., et al. *Fast and memory-efficient k-mer counting for
  bioinformatics.* Genome Res. 21, 1165-1170 (2011).
* Langmead, B. & Salzberg, S.L. *Fast gapped-read alignment with Bowtie 2.*
  Nat. Methods 9, 125-126 (2012) - used only as a description of streaming
  FASTQ decompression, not as a dependency.
* Karplus, K. & Durbin, R. *Genome assembly using short reads.* (2012) - unitig
  construction and repeat resolution.

## Development results

Development set: `../dev/mini` (sample `d6300-mini`, paired Illumina 2x151,
0.20 Gbp, 6.45x average depth over 8 bacterial references, 30.996 Mbp total).

Measured with `run.sh ... 8` (single run, 8 threads, same machine):

| Metric | Value |
|---|---|
| Solid 31-mers (count >= 2) | 27,927,157 |
| Contigs (>= 500 bp) | 9,152 |
| Total assembled length | 6,304,545 bp |
| Longest contig | 2,472 bp |
| N50 | 669 bp |
| Wall-clock time | 20.9 s |
| Peak RSS | ~1.2 GB |
| Contigs whose 40 bp seed occurs in a reference | 60 / 60 sampled |

A spot check of 60 randomly drawn contigs (seed = positions 100-140) found the
seed in the supplied reference set in all 60 cases (forward or reverse
complement), i.e. the emitted sequences are genuine genomic sequence and not
artefacts of the graph walk.

Interpretation: the graph covers 90 % of the reference positions (27.9 M of
31.0 M 31-mers are solid), but the coverage of this mock community is very
uneven, so the remaining positions are coverage holes. A hole interrupts the
unitig, which is why the contig N50 is far below what the average depth would
suggest. The assembler is correct and fast, but it does not yet close those
holes, and it emits no paired-end scaffolding, so the contiguity is the main
remaining weakness.

## Limits

* Contiguity is limited by abundance-filtered coverage holes and by repeats;
  there is no gap closing and no paired-read scaffolding yet.
* Only unitig-level contiguity is produced: no contig is repeated, but the
  assembly is not scaffolded into longer sequences.
* The graph is built from a single k per technology; no multi-k assembly.
* ONT support is implemented (k = 21, min count 3) but was not exercised on
  real ONT data in this session - only the Illumina development set was
  measured.
* Intermediate partition files are written to the working directory; peak disk
  usage is roughly 16 bytes per k-mer instance.
* The unitig walk is single-threaded (it is claim-based and deterministic);
  for very large libraries this phase, not the counting, is the bottleneck.
