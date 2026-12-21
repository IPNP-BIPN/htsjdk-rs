# 0056. htsjdk-rs is retired; gatk-rs and picard-rs move to Rust libraries

**Status:** accepted, by the project owner's decision
**Date:** 2026-12-08
**Follows:** [0055](0055-the-target-is-identical-calls-not-identical-bytes.md) and its measurement
note `docs/notes/identical-calls-vs-identical-bytes.md`
**Goes further than 0055:** 0055 kept the model, the VCF value rules and the writers, and asked
that each removed item keep its public API. This decision drops both: nothing of htsjdk-rs stays,
and no API of it is kept.
**Supersedes and reverses:** the decisions listed at the end.

## The decision

1. htsjdk-rs gets no new work. Once gatk-rs and picard-rs no longer depend on it, the repository is
   archived with a README that points to noodles. Nothing of it moves into gatk-rs or picard-rs.
2. gatk-rs and picard-rs read and write files through established Rust libraries: noodles first
   (0.121.0: bam, sam, bgzf, cram, csi, tabix, vcf, bcf, fasta, core), flate2 for deflate.
3. What gatk-rs and picard-rs keep is code that belongs to GATK and Picard, written in idiomatic
   Rust from the specifications and from what GATK and Picard do. It is not ported from htsjdk.
   Examples: the reference query rule of GATK (upper case, IUPAC codes to `N`), Picard's
   `interval_list` reader and its metrics writer.
4. Own code only where no library does the job, or where a measurement shows a biological effect.
   In the second case a pull request to the library comes first.
5. A defect in a library is reported to the library, one issue at a time, and fixed there, not in
   a local copy.
6. Each library release is its own pull request in each repository, with the full suites.

## What is given up

Output identity with GATK Java wherever it comes from an htsjdk rule rather than from GATK's or
Picard's own code. 0055 had already given up the container bytes; this gives up the rules 0055
kept. Measured in the note, on GATK 4.7.0.0 and htsjdk 5.0.0:

- **Float text read as f64.** noodles' typed record holds a `Float` as `f32`. Fed the f32 values of
  the golden inputs, GATK moved 85 of 257 VQSLOD values in the recal file at the fourth decimal,
  3 of 300 as ApplyVQSR writes them, and one tranche `minVQSLod` from -75.0274 to -75.0279.
  Variants, QUAL, FILTER, GT, AD and PL did not move on those goldens.
- **A partial `PL` or `AD` is dropped whole** (`decodeInts`, htsjdk#1385). With htsjdk, a partial
  `PL` makes the site disappear from GenotypeGVCFs, and a partial `AD` turns the output `8,4` into
  `12,0`. noodles keeps the elements, so the output differs on such inputs.
- **`GL` without `PL` is converted to PL.** GATK genotypes the site; without the conversion the
  site is lost. Rare: VCF 4.0-era tools write such files.
- **`GQ` given as a float is rounded** (`40.6` gives RGQ 41). noodles' typed reader refuses the
  file.
- **`AS_MQ=57.52,`**, which GATK writes itself in Mutect2's gVCF: noodles' typed reader refuses the
  value as empty. This one is reached by GATK's own files.
- **QUAL and Float INFO as text.** noodles writes the shortest `f32`, which keeps two decimals only
  below 2^17 = 131,072. Above that, two GATK values can print as one. The goldens stop at a QUAL
  of 584.49; joint-called cohorts go past it.
- **The other htsjdk reading rules** (repair of standard header lines, upgrade of VCF 3.x and 4.0,
  genotypes parsed on first access, the sort and tie orders of 0002, 0018 and 0021, the SAM reader's
  stringency of 0015) are not reproduced and were not measured one by one.
- **fdlibm arithmetic.** `jmath` goes; `libm` replaces it. Whether a GIAB result moves is measured,
  not assumed.

Two rules of the note are kept by noodles as htsjdk keeps them: INFO `-2147483647` in VCF text is read as an
integer (so `DP < 10` still filters the site), and a CIGAR whose length disagrees with SEQ is read
(HTSlib refuses 20 such BAMs among the goldens). They are listed so that a later noodles release
that changes them is caught.

So gatk-rs and picard-rs no longer promise GATK's or Picard's output byte for byte, nor value for
value on inputs that reach these rules. For a cohort already processed with GATK Java, mixing in
results from the port is a possible batch effect. It is measured before it is accepted.

## How a result is judged instead

1. **Biological truth.** GIAB NA12878, HaplotypeCaller then VQSR, compared with the GIAB truth set
   by hap.py or vcfeval: precision, recall and F1 for SNVs and indels, per stratum. A 4 Mb region
   of chr20 first, then chr20 whole. Accepted when F1 for SNVs and for indels is not lower than
   GATK Java's on the same input.
2. **The GATK and Picard oracle, where it still holds.** The gatk-rs and picard-rs suites keep
   running. Each divergence from the oracle is listed in the pull request that causes it, traced
   to the rule behind it, and judged one by one. None is masked by regenerating a golden.
3. **Content, not storage.** A golden compares what a file holds (records and fields for BAM and
   CRAM, values for VCF and BCF, the answers to the same queries for an index), as 0055 set out.
   Text written by GATK's or Picard's own code (metrics, reports, tables) keeps its byte
   comparison.
4. **When a measurement shows an effect,** it is traced to one rule, and the project owner decides:
   a pull request to the library, or a few lines in gatk-rs or picard-rs.

Not measured yet, and owed before the claims above are made: the GIAB baseline itself, noodles'
reading of GATK's CRAM (MD and NM included), noodles' BAM writer against GATK's files, a whole
genome, and the cost of moving GATK's variant model onto noodles' types.

## The decisions this supersedes

They stand as records of what htsjdk, GKL and the JVM do. They stop being rules for any code.

| Decision | What it ruled | Now |
|---|---|---|
| [0001](0001-deflate-backend.md), [0003](0003-deflate-fallback-is-a-status-not-a-length.md) | zlib's bytes for BGZF, and htsjdk's fallback test | noodles-bgzf over flate2; the bytes are not a target |
| [0008](0008-the-bam-record-has-four-places-a-correct-encoder-diverges.md), [0009](0009-header-attribute-order-is-a-property-of-a-java-collection.md) | htsjdk's BAM record encoding and SAM header attribute order | noodles-bam and noodles-sam encode |
| [0010](0010-the-bai-index-is-where-a-divergence-is-least-likely-to-be-noticed.md) | htsjdk's `.bai` byte layout | noodles-csi; an index is judged by the answers to queries |
| [0015](0015-htsjdks-writer-emits-records-its-own-reader-rejects.md) | htsjdk's SAM stringency, both sides | noodles-sam's rules |
| [0022](0022-the-format-corpus-was-never-checked-against-the-oracle.md), [0040](0040-the-format-corpus-came-back-green.md) | the htsjdk-metrics format corpus | the corpus goes with the crate; Picard's metrics are judged by picard-rs's oracle |
| [0028](0028-gkl-is-igzip-below-seven-and-zlib-above.md) to [0031](0031-gkl-levels-one-and-two-are-isal-level-one.md), [0033](0033-the-whole-of-gkl-cuts-at-sse42.md), [0034](0034-igzips-reference-c-does-not-produce-igzips-bytes.md), [0043](0043-gkl-passes-levels-one-and-two-through.md), [0049](0049-zlibs-bytes-without-zlibs-cycles.md), [0050](0050-igzip-levels-one-and-two-ported-from-the-kernels.md) | GKL's and zlib's deflate bytes, and their port | flate2; `gkl-deflate` goes |
| [0038](0038-htsjdk-ships-the-cram-3-1-codecs-and-refuses-3-1-files.md) | CRAM scoped to what htsjdk accepts | noodles-cram reads and writes 3.0 and 3.1; 2.1 is not read |
| [0039](0039-two-surfaces-conformance-and-extension.md) | two surfaces, byte-identical to htsjdk and beyond it | one surface: what the libraries support |
| [0042](0042-the-reference-version-is-pinned-by-the-consumers-not-by-this-repository.md) | which htsjdk version is the reference (already superseded by 0047) | no htsjdk version is ported; gatk-rs and picard-rs pin GATK's and Picard's |
| `0052-htscodecs-and-htslib-are-sources-for-decoders.md` | which sources a decoder may be ported from | decoders come from noodles; a faster technique is proposed to noodles |
| 0054, "HTSlib reads what the port writes" (branch `claude/rust-htslib-second-reader-8bb157`, not merged) | HTSlib as a third reader of the port's output | ends with the port; its finding on the 20 BAMs HTSlib refuses stays a reason to prefer noodles |

## The decisions this reverses

| Decision | What it said | Now |
|---|---|---|
| [0036](0036-noodles-is-a-reader-to-disagree-with.md) | noodles is a reader to disagree with, never a source of bytes | noodles reads and writes for gatk-rs and picard-rs |
| [0037](0037-noodles-reads-htsjdks-cram-and-0036-said-otherwise.md) | reading may be borrowed once measured; writing never | writing is borrowed too, since the bytes are not a target |
| [0041](0041-a-patch-sent-upstream-is-not-a-dependency-removed.md) | the port answers what noodles' pull requests asked for | the dependency is taken; what it lacks is asked of noodles |

The decisions not named here (the JVM's number printing, Java's three maths, the orders and
comparators, the move to htsjdk 5.0.0 in 0047, 0055) stay as measurements. Where gatk-rs or
picard-rs must match one of those behaviours, because GATK's or Picard's own output depends on it,
it writes the behaviour itself from the record, and cites it.
