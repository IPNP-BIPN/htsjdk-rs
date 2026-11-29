# Changelog

All notable changes to this repository, newest first. Versions are the workspace's: every crate
here moves together, because they are one port of one library and a consumer pins the set.

The format is [Keep a Changelog](https://keepachangelog.com/en/1.1.0/); this project does not yet
follow semantic versioning, because 0.x is what an unreleased port is.

## [Unreleased]

The reference is htsjdk 5.0.0 (decision 0047). The oracle moved first and 18 of 87 suites moved
with it; each difference is ported and its golden re-frozen from the x86-64 runner.

### Changed

- **`jmath::math::log` and `log10` run their fast phase with FMA on x86-64 hosts that have it**, detected at run time. Without it, every `mul_add` of the double-double products was a call into the C library's `fma`, four or five per logarithm. Same bits, since a `mul_add` is one rounding of the exact `a * b + c` either way; a test holds the two copies together on two million inputs.
- **VCF alleles of up to 15 bases held inline, same records.** An allele's bases no longer take a
  heap buffer of their own unless they are longer than 15, and a record's allele list is sized
  from its ALT once. Reading gnomAD chr20's sites takes 12% fewer cycles and 12% less memory.
- **CRAM bases restored from the reference in one pass per run, same records.** Between read
  features, a run of reference bases that cannot leave the reference or the read is copied in one
  pass, its MD match checked as it goes; a run with a mismatch, or near an end, is left to the
  base-by-base walk. MD's numbers are written in place rather than through a string each. A whole
  read takes 4% fewer cycles on HiFi and 2% on Illumina (12% and 4% fewer instructions).
- **CRAM 3.1 fqzcomp qualities decode 16% faster, same bytes, same refusals.** The 65536
  quality models are one zeroed allocation, built in place when first used, rather than one each
  behind a pointer, and a record's qualities are decoded in a loop of their own, which keeps the
  range coder in registers. 44 rather than 52 Gcycles on the quality blocks of a CRAM written as
  htsjdk 5.0.0 writes it (htsjdk 5.0.0 decodes them at 23 MB/s, main at 32), 9% fewer on blocks
  of 50 records; a whole read of that CRAM 12% fewer cycles. The first port is kept for the
  tests, which hold the two to the same qualities or the same error on cut and damaged blocks.
  The encoder uses the same table and writes the same bytes, 2% faster.
- **CRAM 3.1 read names decode 4 times faster, same names, same refusals**. The
  name tokeniser writes each name straight into its output and keeps only where its tokens end,
  where htsjdk keeps every decoded name as a list of strings; a later name's MATCH, DELTA or DUP
  reads that slice. 3.9 rather than 15.6 Gcycles on the name blocks of a real Illumina CRAM
  (4.1 times htsjdk 5.0.0), 7% fewer cycles for the whole read. The first port is kept for the
  tests, which hold the two to the same names or the same error on cut and damaged blocks.
- **CRAM 3.1 rANS Nx16 decodes 2 to 2.7 times faster, same bytes, same refusals** (decision 0052).
  Each context's lookup is one packed word per slot, a round of states that cannot run out of
  input renormalises without a branch, run-length decoding writes runs whole, and on x86-64 the
  32-state order-1 loop runs on AVX2 when the CPU has it. Damaged tables and the end of a stream
  go through the first port's loops, and a differential test holds the two together.
- **CRAM 3.0 rANS 4x8 decodes about 1.4 times faster, same bytes, same refusals.** A round of
  four states with room for four two-byte refills refills without a branch, and order 1 keeps a
  table only for the contexts a block writes (htsjdk allocates all 256, 1.5 MiB per block). A
  differential test holds the new loops to the first port's, planted initial states included.
- **A multi-interval query no longer drops references a file holds out of dictionary order**,
  diverging from htsjdk 5.0.0 / GATK 4.7.0.0 on purpose, as htsjdk 6.0.0 does (samtools/htsjdk#1877,
  issue #1271). `MultipleIntervalsFilter` walked one cursor over every interval, so on an indexed
  BAM or CRAM whose references are grouped but not in `@SQ` order (`samtools cat` of per-contig
  files) it silently lost the records of every reference that came later in the file than one
  sorting after it. Each reference now keeps its own cursor, as htslib does. Six `query` golden
  rows record 5.0.0's loss and are checked as lifted.
- `Tags` takes 48 bytes inline rather than 64: one state byte for the lock and for what its two
  cells hold, and a kept block carries its prefix hash in its own allocation.
- A deferred genotype block frees its parser once parsed, and records on one contig share its name:
  a VCF record costs 831 bytes unparsed rather than 883, and 1719 parsed rather than 1819.
- **BGZF costs about a fifth fewer cycles, same bytes, same refusals** (decision 0049). `Deflater::Jdk`
  and `Deflater::Gkl` deflate through one reused `gkl_deflate::ReusableDeflater` per thread, where
  zlib was stock and GKL's state was rebuilt per block; reading goes through a strict Rust inflater
  that hands anything unusual to zlib. Both of a parallel writer's block buffers are reused, a
  worker is woken per four blocks rather than per block, and a block is one `write` rather than four.
  Level 1 now beats zlib on incompressible data too.
- **BCF: a missing value inside a vector stays missing in its place** (htsjdk 6.0.0 #1827, #1828),
  a deliberate divergence from htsjdk 5.0.0 / GATK 4.7.0.0, which lose data there. Reading, 5.0.0
  dropped it, so `AC=1,.,3` read as `[1, 3]` and the 3 moved onto the second allele, and cut AD/PL
  at it, so AD `5,.,7` read as `[5]`; AD/PL with a missing value among the values is now absent, as
  the VCF reader makes it. Writing, a Float, Integer or String list writes MISSING (or `.`) in
  place where 5.0.0 skipped it, and an Integer INFO list with a missing value is written where
  5.0.0 threw `NullPointerException`. BCF 2.1 only: trailing MISSING is still padding, and
  END_OF_VECTOR is not recognised, since 5.0.0 writes -127 as the INT8 byte 6.0.0 reads as it.
- **A BAM record holds 15% less**: a tag block the list would write back is kept as read and freed
  when the list is made, and a pass-through writes the block. The new `Tags::find` and `Tags::decoded`
  answer without leaving a list behind, and `Tags::compact` trades a list for its block, which the SAM
  and CRAM readers do. `Tags` is 32 bytes larger inline. Refusals do not move: whatever the walk does
  not vouch for takes the old road, and a differential test holds the two together.
- **`smart_merge_headers` keeps every contig when the inputs' dictionaries differ**, diverging from
  htsjdk 5.0.0 / GATK 4.7.0.0 on purpose, as htsjdk 6.0.0 does (samtools/htsjdk#1878, issue #1574).
  Each contig line kept the index it had in its own header, so merging headers whose dictionaries
  differ left several contigs at one index, and 5.0.0's writer, which keeps one contig per index,
  silently lost the others. Merged contigs are now numbered in first-seen order, and the same contig
  met at another index is no longer warned about. Agreeing dictionaries merge as before; the
  `smart_merge_headers` golden does not move. 6.0.0's Integer/Float promotion is a separate change and
  is not taken.
- **SAM and VCF text no longer grow by doubling**: `read_sam`, `write_sam`, `read_vcf` and `write_vcf`
  size their vectors and strings up front.
- **CRAM's arithmetic coder and GZIP blocks**: `ByteModel` is one allocation of four bytes per
  symbol rather than two of four each, and a thread keeps its libdeflate compressor between blocks.
- **CRAM keeps data htsjdk 5.0.0 loses**, as htsjdk 6.0.0 does. This diverges from htsjdk 5.0.0 and
  GATK 4.7.0.0 on purpose: their CRAMs lose these, without a warning, on input GATK accepts. A mapped
  read with SEQ `*` keeps its CIGAR, NM and MD (RL is the CIGAR's query length; 5.0.0 read back `0M`,
  and a 5.0.0-written one now reads back with the CIGAR its features give) (#1837). Unsigned `B`
  arrays keep their type, and bytes 0x80–0xFF in read names and `Z` tags are kept rather than
  written as `?` or read as U+FFFD (#1843, #1840). The writer keeps an unpaired read's 0x2, 0x8,
  0x20, 0x40 and 0x80 flags and its PNEXT (#1887), and an `RG` tag naming no `@RG` line (#1891).
  A CRAM with an EOF container partway through, as `samtools cat` before 1.13 wrote, is read to its
  end (#1876). Bytes and reads move only for records like these.
- **The oracle is htsjdk 5.0.0**, with its runtime dependencies pinned by sha256 and libdeflate
  off image-wide, so every suite runs against 5.0.0 (#271).
- **CRAM data series are on htslib's content ids**, 11 to 46, where 4.2.0 numbered them 1 to 32.
- **A tag's compressor is a trial of GZIP against rANS Nx16 order 0**, the strictly smaller
  winning, and every `Z` tag is tab-stopped. `negotiation::trial_choice` replaces
  `best_compressor`, and `Compressor::Rans` is `Compressor::RansNx16`.
- **A CRAM template length is htslib's**, the span of both ends: a pair at 100 and 200 with
  50-base reads is 150, not 101. `record_flags::template_length` is the shared rule.
- `ByteArrayStopCodec::read` returns a `Result`.
- **`gkl-deflate` is 15% faster, same bytes**: 88 to 101 MB/s per core at level 5 on BAM records
  (Apple M-series). The CRC32C hash is the CPU's instruction where it has one (Arm `crc`, x86
  SSE4.2), and `longest_match` makes its rejections as 16-bit compares on a borrowed window, as
  zlib's `UNALIGNED_OK` does.

### Fixed

- **`binomialCoefficient` answers past `n = 61`** through Commons Math's gcd-splitting arm, so
  `binomialCoefficientLog` no longer refuses depths 62 to 66. An overflow past 66 is
  `CombinatoricsError::Overflow`, renamed from `Unmeasured`.
- **`##ALT`, `##META`, `##SAMPLE` and (from VCFv4.3) `##PEDIGREE` lines are structured**, keyed by
  their ID as `AbstractVCFCodec` builds them, where they were kept verbatim under their key alone:
  two `##ALT` lines no longer collapse into one when headers are merged, and each renders `ID`
  first.
- **Two VCF fixes from htsjdk 6.0.0 that turn a 5.0.0 refusal into a read** (`docs/htsjdk-upstream.md`):
  a space in INFO is read (#1825, issue #1667), and `as_int`, `as_double`, `as_int_list` and
  `as_double_list` give the default for every spelling of missing (#1849, #1899), where 5.0.0
  threw `NumberFormatException`. A tab in INFO is still refused, and `as_boolean` still gives
  5.0.0's `false` for `.`.
- **An unterminated string tag is refused as 5.0.0 refuses it**:
  `SAMFormatException: Null-terminated string tag value is not null terminated.`, where 4.2.0
  ran off the buffer with a bare `BufferUnderflowException`.
- **A SAM record ending in one tab is read, as 5.0.0 reads it**, where the port refused it as an
  empty field; and a FASTA whose first lines are `;` comments is read (htsjdk 6.0.0 #1922), where
  5.0.0 refused it (`docs/htsjdk-upstream.md`).
- **Reading past the end of an external block is `IllegalStateException`** naming the bytes
  asked for and left, and a stop codec whose block ends before its stop byte is a `CRAMException`
  naming it, where 4.2.0 returned what it had.
- **Two CRAM fixes from htsjdk 6.0.0 that move no byte 5.0.0 writes** (`docs/htsjdk-upstream.md`):
  a slice whose QS series is HUFFMAN is read (#1854), where 5.0.0 refused the slice; and a slice
  whose placed reads are all unmapped spans their starts (#1855), where 5.0.0 threw on the
  reference lookup and the port wrote a negative span.

- **A read past 2^29 on a long reference is refused as 5.0.0 refuses it, not a panic.** Indexing
  it overran the 32770-window linear index. `BamWriter::write` now returns `WriteError::Index`
  (`SAMException: Exception when processing alignment for BAM index <record>`) with the record
  written, indexes nothing more and finishes with an empty index, which is 5.0.0's 0-byte `.bai`;
  `build_bam_index` returns `BuildIndexError::Index` (`Exception creating BAM index for record
  <record>`); the CRAM BAI indexer returns `ArrayIndexOutOfBoundsException: Index 33569 out of
  bounds for length 32770`. `BamIndexer::process` computes the bin itself and returns the refusal,
  so it lost its `index_bin` argument.
- **A read on a reference longer than 2^29 is indexed in its position's bin**, as `BAMIndexer`
  does, where the port indexed it in bin 0, the value the record's own bin field carries.

## [0.4.0] - 2026-10-22

Speed, measured against htsjdk itself. A benchmark now times 44 operations against htsjdk 4.2.0,
each only after both sides wrote the same output, and the rows htsjdk was ahead on were made faster
without moving a byte. picard-rs v0.2.0's speed-ups rest on these.

### Added

- `BgzfWriter` deflates full blocks on every core (rayon) and writes them in order, with the
  serial writer's bytes for every deflater and level: a block's payload depends only on its own
  bytes, the level and the deflater, and the block boundaries do not move. `parallel(false)` turns
  it off (#249, #257).
- `reheader::block_copy_to` and `gather_bam_files_to`: the block copy and the gather from seekable
  inputs to a writer, in constant memory, with the bytes of `block_copy_with` and
  `gather_bam_files_with`, which now run through them. `ReheaderError::Write` is a failed write.
  picard-rs's GatherBamFiles goes from 703 MB to 4 MB on the benchmark BAM (#258).
- `reheader::reheader_bam_to`, the same for a reheader; `reheader_bam_with` copies once instead of
  twice, and block copies move 1 MiB at a time (#269).
- **A benchmark of every operation against htsjdk 4.2.0, outputs first** (#266, #268, #269): BGZF,
  BAM, VCF and 44 more rows across every crate, run in the pinned container on x86-64. `run.sh`
  fails on any output difference before it prints a rate. The README's Throughput section is
  rebuilt from one run. The bench binaries allocate through mimalloc, as picard-rs does, through
  an opt-in `mimalloc` feature on each crate; the libraries do not choose an allocator.

### Changed

- `BgzfWriter::file_pointer` takes `&mut self` and returns `io::Result<u64>`: it writes the blocks
  in flight before answering, so the offset stays exact. `BamWriter` asks only when indexing.
- **Faster, same bytes.** Each change carries a test against the code it replaced. Ratios are
  against htsjdk on one x86-64 run (#269), before and after:
  - `decompress_all` walks the block headers, then inflates the blocks on every core: BGZF inflate
    0.96x to 2.94x (text, level 5), BAM read 0.74x to 2.20x, FASTQ read 0.70x to 3.19x.
  - `OverlapDetector` answers from a per-contig index sorted by start, built lazily, in insertion
    order: 0.04x to 3.97x.
  - `IntervalList::sorted` looks each contig up once and `uniqued` moves rather than clones: sort
    0.58x to 3.94x, uniq 0.63x to 4.16x. `IndexedFasta::query` reads the span in one read (0.33x
    to 0.86x), and `calculate_md_and_nm` writes its counts in place (0.64x to 1.84x).
  - `gkl-deflate` hashes with a slicing-by-4 CRC32C and compares matches eight bytes at a time:
    10% fewer cycles for picard-rs's CleanSam, below Picard's own (#265).
  - A base maps to its nibble through a table, which doubles BAM record encoding (#263). A VCF
    genotype block is read without copying it (#264). The phred error table is built once, which
    was most of the fingerprint tools' CPU (#262).
  - VCF header lines are deduplicated with a set: 4.34 s to 35 ms on a header with 3,400 contig
    lines (#254). BCF2 looks header lines up by ID once per header (#253).
- `noodles-bam` 0.97.0, `noodles-sam` 0.92.0 and `noodles-vcf` 0.95.0, used by the test oracles
  only; `libz-sys` 1.1.30, `libdeflate-sys` 1.26.1 and `sha2` 0.11.1.

### Fixed

- **A BAM record nothing was set on is written from the bytes it was read from**, as htsjdk's
  `BAMRecord` does: the tags keep the file's order and integer types. picard-rs's SortSam on a
  samtools BAM differed from Picard in 643 of 2,994 records before this (#256).
- **`COMPRESSION_LEVEL=0` under GKL stores each block**, as Picard does, instead of panicking (#255).
- **A record whose alleles repeat is refused**, as `VariantContext.makeAlleles` does, with
  htsjdk's message (#267).
- `gkl-deflate` no longer panics on overflow in a debug build when the window slides with the last
  match below it; release builds already wrapped, so no byte changes.

## [0.3.0] - 2026-10-17

Java's number printing, reconstructed from behaviour, closes the last formatting gap. CRAM 3.1,
BCF2 and libdeflate bring the formats and the deflater Picard 3.5.0 writes; the rest are VCF bytes
and a speed bound that gatk-rs's tools reached.

### Added

- `jmath::to_string`: `Double.toString` and `Float.toString` as Java 17 prints them, including
  where they are not the shortest decimal. Reconstructed from the oracle's measured behaviour, not
  from the JDK's GPL-2.0 source (decision 0046).
- **CRAM 3.1, read and written as htsjdk 5.0.0 does** (#252): the rANS Nx16, arithmetic,
  fqzcomp and name-tokeniser codecs, `reader::CramReader` with htsjdk's slice normalisation,
  `writer::write_cram` (NORMAL profile, per-tag GZIP/rANS trial) and the `.bai` of a CRAM.
  Writing a bzip2 block is not ported, so an `SA` or `XA` tag that would need one is refused.
- **`htsjdk_vcf::bcf2`**: htsjdk's BCF2 codec and writer, BCF 2.1 uncompressed, with INFO in
  Java `HashMap` order and the oracle's refusals (#251).
- **`Deflater::Libdeflate`**: libdeflate v1.25, which htsjdk 5.0.0 uses whenever jlibdeflate
  loads, so `USE_JDK_DEFLATER=true` in Picard 3.5.0 is libdeflate's bytes (#248).
- `_with` variants of `write_bam_header_block`, `block_copy`, `reheader_bam`, `gather_bam_files`
  and `TabixIndex::write` that take the level and the deflater; the existing functions keep
  their signatures (#248).

### Fixed

- `FormatUtil` formatting now matches on all 41,678 corpus values (was 99.84%, 66 quarantined),
  the SAM text writer on all 67 records (`Float.MIN_VALUE` is `1.4E-45`), and `%f` / `%e` on all
  127,803 swept doubles (was 99.85%). Nothing formatting-related is licence-blocked any more.
- **A written GQ is capped at 99**, as `VCFEncoder` does through `GQAccessor`. The genotype keeps
  its real GQ, which GATK's `GQ_MEAN` reads; only the text is capped.
- **A file whose sample columns are not sorted has every record decoded**, as
  `AbstractVCFCodec.parseVCFLine` does when `samplesWereAlreadySorted()` is false, so it is written
  back re-encoded rather than copied verbatim. The order is `String.compareTo`'s (#242).
- **A Tribble index's double properties are written as `Double.toString` writes them**: a
  feature-length variance below a thousandth is `3.111081185151864E-4`, not `0.000311...` (#250).

### Changed

- `jmath` `log` and `log10` answer from a table, an exact reduction and a short polynomial whenever
  twice the error bound rounds to one double, and fall back to the double-double series otherwise:
  277 ns per call becomes 11.6, with 200 million inputs checked and none differing (decision 0045).
- `noodles-bam` 0.96.0, `noodles-sam` 0.91.0, `noodles-vcf` 0.94.0 and `noodles-core` 0.21.0, used
  by the test oracles only.

## [0.2.0] - 2026-10-01

Fixes found by gatk-rs's covering arrays, which run whole tools against the reference and so reach
corners of the library its own suites did not. Each one is a byte the reference writes and this
port did not.

### The claim

- **86 conformance suites, all oracle-backed**, unchanged in number: the fixes below are each
  pinned by a unit test or a frozen refusal rather than a new suite.

### Added

- `jmath::strict_log::log`: `StrictMath.log`, transcribed from FDLIBM 5.3's `e_log.c` in the C
  function's operation order. It is not `Math.log`, which is correctly rounded: the two differ on
  186 of the corpus's 44,996 points, and the test asserts both that this port matches the
  `StrictMath` column on all of them and that the two columns differ somewhere. gatk-rs needs it
  for `Random.nextGaussian`, which `QualByDepth` uses to jitter every QD above 35 (decision 0044).

### Fixed

- **GKL levels 1 and 2 reach ISA-L as themselves.** Decision 0031 had sent both to ISA-L level 1,
  read off four fixtures that happen to compress identically at both levels. A 15 KB VCF header
  written at GATKConfig's level 2 does not: `IntelDeflater` gives 5303 bytes, which is ISA-L level
  2, where level 1 gives 5321. Decision 0043 records the correction.
- **A sample held twice in one record answers with its later genotype**, as htsjdk's
  `sampleNameToOffset` does. CombineGVCFs produces that shape when a block left open on one contig
  is merged with the same sample's block on the next.
- **A QUAL of zero is written as `0`, not `-0`.** `getPhredScaledQual` adds `0.0` to the product,
  which turns `-0.0` into `0.0`; the port returned the negative zero and the encoder wrote it.
- **A FASTA reference closed with no sequence in it is refused** with htsjdk's
  `IllegalStateException`, after the three files are written, as `FastaReferenceWriter.close()`
  does. The port answered three empty files and success.

### Changed

- `noodles-bam` 0.95.0, `noodles-sam` 0.90.0 and `noodles-vcf` 0.93.0, used by the test oracles
  only.

## [0.1.0] - 2026-09-06

The first version worth naming: every format the consumers reach is ported, and every claim about
those bytes is re-derived by CI in a pinned container on a real x86-64 runner.

### The claim

- **86 conformance suites, all oracle-backed.** No committed golden is unchecked: CI regenerates
  each one on every push and compares it against the reference build, in the digest-pinned
  `linux/amd64` container on JDK 17.
- Formats reproduced byte for byte: BGZF, the BAM record codec and file writer, SAM text, the BAI
  and Tribble and Tabix indexes, interval lists, VCF headers, records and whole files, the CRAM
  container model with its codecs and CRAI, and Picard's metrics file layout and number formatting.
- Where a value cannot be matched exactly it is quarantined and reported with its measured
  divergence rate, and the output is called **bio-identical** rather than bit-identical. The two
  cases are `Math.exp` (decisions 0005, 0014, 0025) and the last 112 of 41,678 metrics doubles,
  which are licence-blocked (decisions 0013 and 0040).

### Added

- `htsjdk_vcf::genotypes_context::GenotypesContext`: htsjdk's `LazyGenotypesContext`, so a record
  nobody looked at is written from the file's own text, FORMAT column included. A *read* is what
  drops that text, which is the part a port gets wrong by assuming only a mutation matters.
- `htsjdk_bam::fasta_index`: the `.fai` parser and the indexed FASTA reader, whose query arithmetic
  is `getSubsequenceAt`'s: a seek computed from the index rather than a scan for newlines.
- `record-bench` and `vcf-bench` beside `bgzf-bench`: the I/O floor's three paths, each printing
  the digest of what it encoded so a speed change that moves a byte says so in the run.

### Changed

- The BGZF reader and writer keep one buffer and one zlib state per stream rather than per block,
  which is what htsjdk does. Inflate went from 933 MB/s to 3527 MB/s locally, and 1.4x to 3.2x
  against htsjdk on a real x86-64 runner.
- The BAM record codec stopped cloning the tags and the cigar of every record for the sake of a
  branch almost nothing takes. Decode 680 → 1185 MB/s, encode 175 → 262 MB/s, same bytes.
- The VCF line splitter borrows instead of building a `Vec<char>` and a `String` per column, and
  the genotype parser no longer takes the site columns it reads only when refusing. Reading went
  from 95k to 330k records/s.
- `gatk-engine` reads `.bai` and FASTA through this repository rather than through `noodles`, which
  leaves `noodles`, `rayon` and `crossbeam` out of its dependency tree entirely (decision 0041).

### Fixed

- A record read from one file and written under another file's header copied its genotype columns
  verbatim, putting one sample's genotype in another sample's column. The lazy text is now only an
  answer under the sample order it was written in.

### Known limitations

- The reference version is htsjdk 4.2.0 and stays there until the tool ports are done: all three
  repositories name one set of pins (decision 0042).
- Levels 1 and 2 of GKL's deflater need a linked ISA-L, and refuse rather than substituting zlib's
  bytes when the build cannot reach it (decision 0034).
