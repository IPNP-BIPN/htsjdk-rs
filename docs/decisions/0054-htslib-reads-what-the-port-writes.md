# 0054: HTSlib reads what the port writes, and every disagreement has a verdict

**Status.** Accepted. Measures what decision 0036 left unmeasured. (A decision numbered 0053 may
land from another branch first; this one keeps 0054 as briefed.)

## The question

Decision 0036 made `noodles` the independent reader of this port's output and set `rust-htslib`
aside without measuring it. The GATK lead's objection, that the port ignores the existing Rust
tools, is fair against that: HTSlib is the C library samtools and bcftools are built on, it is
what most of the field reads files with, and it shares no code with htsjdk, noodles or this
port. So it is now a third reader, measured.

## What was added

`rust-htslib` 1.0.2, a dev-dependency of `htsjdk-bam`, `htsjdk-vcf` and `htsjdk-cram` only. It
vendors HTSlib 1.19.1 through `hts-sys` 2.2.1. It reads what the port wrote and never writes a
byte the port ships.

- `crates/htsjdk-bam/tests/htslib_cross_check.rs`: BAM, SAM and BAI.
- `crates/htsjdk-vcf/tests/htslib_cross_check.rs`: VCF, BGZF VCF, tabix and BCF.
- `crates/htsjdk-cram/tests/htslib_cross_check.rs`: CRAM 3.1 and 3.0.
- `crates/htsjdk-bam/tests/htslib/fields.rs`: one BAM record as each reader states it, shared by
  the BAM and CRAM tests.

BGZF has no test of its own: every BAM, `.vcf.gz` and tabix file above is BGZF, and HTSlib
inflates each one.

**The method.** The port writes each case the existing suites and the noodles cross-checks build.
HTSlib reads it, and its reading is compared field by field with the port's own reading of the
same bytes, not with the model the port wrote from. A writer that must change what it is given
(htsjdk rounds QUAL to two decimals, stores a long CIGAR in a tag) then shows no false difference,
and a reader that agrees with the port on the bytes is what is being claimed. Values are typed: a
tag's type letter as well as its value, floats by their `f32` bits, GT as allele indices and
phasing. Text is never compared, because two correct writers format a float differently. Three
differences of representation are normalized, each with its reason in the code: absent qualities
(the port keeps none, BAM stores `0xFF`), SAM's `i` (no width on disk), and a genotype's
`FT=PASS` (htsjdk holds it as no filter).

**The gate.** Every disagreement is listed in the test's `KNOWN` with its verdict. One that
nobody has judged fails the test, and so does a judged one that no longer occurs, so the list
cannot rot. This is the gate gatk-rs uses for its own second reader.

## What was read

| Test | Files | Records | Index queries | Time (release, M-series) |
|---|---|---|---|---|
| BAM | 135 BAM, 68 SAM, 132 BAI | 176,072 BAM, 88,104 SAM | 10,406 BAI | 17 s |
| VCF | 125 VCF, 69 BGZF VCF, 69 TBI, 49 BCF | 69,971 VCF, 23,300 BCF | 41,123 tabix | 7 s |
| CRAM | 2 (3.1 and 3.0) | 12,280 | none (see below) | 0.2 s |

The BAI queries are every 16th placed record and the last of each reference, each over its own
span. One full run queried every placed record, 163,842, and HTSlib returned each one. The
sample keeps the test inside the CI budget. The tabix queries cover every record.

The VCF count includes 49 BCFs that HTSlib refuses whole (the version, below). The 23,300 BCF
records are from the experiment that relabels them as 2.2.

## Every disagreement, judged

### BAM, SAM, BAI

1. **Long CIGAR: an htsjdk-rs bug.** 12 disagreements, from the three `bam_codec` cases past
   65,535 CIGAR operators, in BAM and in SAM. On disk the BAM keeps the CIGAR in a `CG:B:I` tag
   behind a `kS mN` placeholder. htsjdk 5.0.0 (`BAMRecord.getCigar`) and HTSlib (`bam_read1` →
   `bam_tag2cigar`) both restore the real CIGAR and drop `CG`. The port keeps the placeholder and
   `CG` in its record, and so writes both into SAM text, where htsjdk writes the real CIGAR. A
   follow-up fixes the port. htsjdk is right, so there is no Java PR.
2. **`XS:Z:é`: outside the specification.** 1 disagreement. A `Z` value is printable ASCII. htsjdk
   writes U+00E9 as the single Latin-1 byte `E9`. HTSlib's C reader takes it (samtools prints
   `\351`); `rust-htslib` 1.0.2 refuses any `Z` value that is not UTF-8. Nothing to fix on either
   side of the port.

Headers, every other record field of every tag type and `B` subtype, unmapped and
placed-unmapped shapes, the BAI's per-reference counts and its unplaced reads: no disagreement.

### VCF, BGZF VCF, tabix

3. **Partial `AD`: an htsjdk defect the port keeps for conformance.** 10 disagreements, on the
   `missing-ad` case. htsjdk's `AbstractVCFCodec.decodeInts` returns null for a whole `AD` or `PL`
   with one missing element, so `5,.,7` becomes no `AD` and the 5 and 7 are lost. HTSlib keeps
   them. Known upstream: samtools/htsjdk#1385 (open), #340 before it, PR #1965 (a warning,
   closed), and listed on samtools/htsjdk#1973. Java PR: none new; this links them.
4. **INFO `-2147483647`: HTSlib stricter on purpose.** 21 disagreements. The VCF specification
   reserves the integers from -2^31 to -2^31+7 for BCF's missing and end-of-vector values. HTSlib
   reads `-2147483647` in VCF text as missing, with a warning; htsjdk keeps it.
5. **Undeclared IDs: HTSlib looser on purpose.** 14 disagreements. A record uses a contig, INFO,
   FORMAT or FILTER ID that the header does not declare. HTSlib adds a definition, with a warning;
   htsjdk leaves the header as it is. The test compares declared IDs so that this repair is not
   read as agreement.
6. **A Flag with a value: outside the specification.** 9 disagreements (`DB=1`, `DB=false`,
   `H2=true`). Both readers keep the flag. htsjdk also keeps the value, so its
   `getAttributeAsBoolean` reads `DB=false` as false, where HTSlib has the flag set.
7. **A Float in an Integer INFO field: outside the specification.** 3 disagreements (`DP=1.5`).
   HTSlib keeps the integer prefix 1; htsjdk keeps the text and fails only when asked for an int.
8. **Sample columns under a header with no samples: outside the specification.** 2 disagreements.
   htsjdk, and the port with it, refuses the line; HTSlib reads it.

Every BGZF VCF the port writes, and every `.tbi` it builds on the fly, HTSlib reads and queries
without a disagreement.

### BCF

9. **BCF 2.1: a version gap.** 49 disagreements, one per file. htsjdk 5.0.0, and the port with
   it, writes BCF 2.1; HTSlib 1.19.1 reads 2.2 only (`only BCFv2.2 is supported`). htsjdk `master`
   now writes 2.2 by default (samtools/htsjdk#628), so this closes when the port's reference moves
   past 5.0.0. Java PR: none; already done upstream.

To see how far apart the two versions are on these cases, the test also relabels each BCF as 2.2
and lets HTSlib read it. This is an experiment, not a format either writer emits. CHROM, POS, ID,
the alleles, QUAL, FILTER and every value that is not padding agree. The 300 differences are
the 2.1 encoding read under 2.2 rules, each class listed in `KNOWN`. 2.1 pads a short vector with
the missing value where 2.2 uses the end-of-vector value (263, GT included). htsjdk's 2.1 writes
a list of strings with a leading comma (12). The port writes a missing INFO value as a vector of
length 0, which HTSlib lists without a value (19). That one matters if the port ever writes
2.2. Finally, `-2147483647` is BCF's int32 end-of-vector value, so HTSlib reads no value
there (6; see item 4).

### CRAM

The port writes 6,140 records twice, as CRAM 3.1 (its default) and as CRAM 3.0, and HTSlib
reads them against a FASTA and `.fai` on disk. The records cover every read feature the writer
makes, every tag type and `B` subtype, `SA` and `XA` (which its tag trial compresses with
bzip2), absent qualities, attached and detached pairs, and placed-unmapped and unplaced reads.
HTSlib decodes all 12,280: every base, CIGAR, flag, mate field, quality, and the MD and NM both
readers regenerate. Two differences are normalized as representation, with the reason in the
code. htsjdk keeps a record's tags sorted by the packed tag name (`SAMBinaryTagAndValue.insert`),
and the port does the same, while HTSlib keeps the file's TL order. Each reader also picks its
own width for the `NM` it regenerates.

10. **A mate-reversed flag that contradicts the mate: outside the specification.** 30
    disagreements, 15 per version. The generator deliberately sets 0x20 on a placed-unmapped
    read whose mate is forward. In a pair the writer attaches, the port, as htsjdk does, sets
    the mate bits from the mate it decoded and so clears 0x20; HTSlib keeps the flags the record
    stores.

The BAI the port can write beside a CRAM is htsjdk's own; HTSlib indexes a CRAM with `.crai`, so
it is not read.

**A trap found on the way.** `hts-sys` defines `HAVE_LIBBZ2` only when `bzip2-sys` builds libbz2
itself. When pkg-config finds a system libbz2 (macOS has one), HTSlib is built without bzip2 and
says so only when it meets a bzip2 block. `htsjdk-cram` therefore also pins `bzip2-sys` with its
`static` feature.

## Build and CI cost

- **Dependencies.** `rust-htslib` 1.0.2 is pinned exactly, without default features (`bzip2` in
  `htsjdk-cram`). The pin matters for zlib. `hts-sys` asks `libz-sys` for `zlib-ng`, and only
  `rust-htslib`'s own default-feature edge to `libz-sys` (`stock-zlib`) keeps the workspace on
  stock zlib, which this port reproduces byte for byte. Verified: the build stays on zlib 1.3.2.
  Dev-dependencies cannot be optional, so a cargo feature gate would not remove the cost.
- **Toolchain.** `hts-sys` runs bindgen, so the build needs libclang and a C compiler.
  `ubuntu-latest` and macOS have both. A Debian `rust:1.98-bullseye` container needs
  `apt-get install --no-install-recommends libclang-dev`.
- **Platforms.** Built and passing on macOS arm64 and on Linux arm64 (`rust:1.98-bullseye`,
  libclang 11, same verdicts, same counts). Linux x86-64 is the CI `test` job on this PR.
- **Build time.** The crates it adds (`hts-sys`, `bindgen`, `clang-sys`, `bzip2-sys`,
  `libz-sys`, `rust-htslib`) take 10.3 s of compile time between them on an M-series Mac, about
  16 s of wall-clock time added to a cold build of the three crates' tests.
- **Test time.** 17 s (BAM), 7 s (VCF) and 0.2 s (CRAM) in release on an M-series Mac; 20 s, 8 s
  and 0.2 s on Linux arm64 under emulation-free Docker. No gate was needed: the CI test job runs
  them as part of `cargo test --release`.

## The rule

A reader the field uses is measured, not argued about. HTSlib now reads every BAM, SAM, BAI,
VCF, BGZF VCF, tabix and CRAM file the port's tests write, and the gate fails on any
disagreement without a verdict. A verdict is one of four things: an htsjdk-rs bug (fixed in the
port, with an oracle golden), an htsjdk defect the port keeps for conformance (linked upstream),
HTSlib stricter or looser on purpose, or input outside the specification. No disagreement is
tolerated silently. HTSlib is a reader to disagree with, like noodles (decision 0036). It is not
an oracle: htsjdk 5.0.0 stays the reference for bytes.

**Independence.** For CRAM, the port's rANS Nx16 order-1 decoder is ported from htscodecs 1.6
(decision 0052), the codec library HTSlib bundles. A CRAM that both read is therefore less
independent evidence for that one codec's decoding than for the rest. The encoder is htsjdk's.
