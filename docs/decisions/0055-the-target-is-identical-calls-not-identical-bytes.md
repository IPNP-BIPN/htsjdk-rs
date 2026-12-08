# 0055. The target is identical calls, not identical bytes

**Status:** accepted
**Date:** 2026-12-08
**Follows:** [0054](0054-htslib-reads-what-the-port-writes.md), the measurement note
`docs/notes/identical-calls-vs-identical-bytes.md`
**Supersedes, as a target:** the byte-identity goal stated in the README and relied on by
[0001](0001-deflate-backend.md) and [0028](0028-gkl-is-igzip-below-seven-and-zlib-above.md) to
[0034](0034-igzips-reference-c-does-not-produce-igzips-bytes.md),
[0049](0049-zlibs-bytes-without-zlibs-cycles.md) and
[0050](0050-igzip-levels-one-and-two-ported-from-the-kernels.md).

## The decision

gatk-rs and picard-rs aim at what GATK and Picard compute, not at the bytes htsjdk writes:

- the same variants, QUAL, FILTER, genotypes, AD, PL and annotations;
- the same QC metrics;
- the same records in the same order, with the same field values.

A container's bytes (deflate output, BGZF block boundaries, BAI and tabix layout, BCF and CRAM
encoding) are no longer part of the target. Code whose only job is to reproduce those bytes goes,
and an existing Rust crate (noodles) does that work instead.

## Why

The measurement note answered the question with numbers:

- On the files GATK writes, noodles reads every field the callers use as the port does: 88,224
  BAM records and HaplotypeCaller's whole input, with no disagreement.
- What changes GATK's result is not the container but how VCF text becomes values (f64 from text,
  the whole-field drop of `decodeInts`, GL to PL, GQ rounding, and the rest of layer 2 of the
  note). Those rules stay.
- The byte-only code is large: `gkl-deflate` (4,266 lines), the GKL side of `htsjdk-bgzf`, BCF2
  (3,480), most of `htsjdk-cram` (21,146), and the BAI and tabix byte layout.

## What goes

Each item keeps the public API gatk-rs and picard-rs call, so neither changes when it lands.

1. **`gkl-deflate`** and the GKL deflater choice in `htsjdk-bgzf`: BGZF compresses with flate2.
2. **The BCF2 encoder and decoder**: noodles-bcf. It writes BCF 2.2, which HTSlib reads; htsjdk
   5.0.0's 2.1 it refuses (0054).
3. **The BAI and tabix byte layout**: noodles' index writers, once their indices answer the same
   queries.
4. **The CRAM codecs and writer**: noodles-cram, once it is measured. That is not done yet:
   neither its reading of GATK's CRAM nor its MD and NM.

## What stays

- The record, variant, genotype, allele, CIGAR, tag and header model.
- The VCF value rules of layer 2 and the VCF and SAM text writers, since they carry GATK's own
  number formatting: `12345.67` stays `12345.67`.
- Leniency on malformed CIGARs, which GATK reads and HTSlib refuses.
- The metrics writers, whose text is the QC output.

## How a change is accepted

A golden compares what the file holds, not how it is stored: records and their fields for BAM and
CRAM, values for VCF and BCF, the results of the same queries for an index. Text outputs (SAM,
VCF, metrics) keep their byte comparisons, because their text is the value.

An item is removed only once its replacement passes those goldens and the gatk-rs and picard-rs
suites that consume it.
