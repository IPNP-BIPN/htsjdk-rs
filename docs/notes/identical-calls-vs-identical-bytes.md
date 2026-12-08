# Identical calls or identical bytes: what an existing Rust reader would cost

**Question.** Suppose gatk-rs aimed at "the same variants, QUAL and genotypes as GATK Java"
instead of "the same bytes as htsjdk". Could it read and write through `noodles` or `rust-htslib`
instead of the htsjdk port? What would that cost in results?

## Answer, measured

1. **The port cannot be dropped entirely, under either target.**
   - gatk-rs is written against htsjdk's in-memory model: `VariantContext`, `Genotype`, `Allele`,
     the SAM record, CIGAR, tags and headers. It is not written against htsjdk's readers.
   - That model stays, and so do the VCF value rules in layer 2 below.
   - What the weaker target lets go are the codecs whose only job is the bytes.
2. **Container layer: noodles could stand in; HTSlib only with a caveat.**
   - On the files GATK writes, both readers state every field the callers use exactly as the
     port does.
   - HaplotypeCaller's end-to-end input reads identically through all three.
   - HTSlib refuses 20 of the 552 BAMs the goldens carry, each because one record's CIGAR and
     SEQ lengths differ. GATK reads those files and drops the record.
3. **VCF value layer: what an adapter must rebuild.**
   - Both readers' typed records hold a `Float` as `f32`. GATK reparses the text as `f64`.
   - GATK 4.7.0.0 was fed the f32 values of the golden inputs. Variants, QUAL, FILTER, GT, AD and
     PL did not move on the VariantRecalibrator, ApplyVQSR and FilterMutectCalls goldens.
     VQSLOD did: 85 of 257 in the recal file at the 4th decimal, 3 of 300 as ApplyVQSR writes
     them, and one tranche's `minVQSLod`. Whether VQSLOD belongs to "identical calls" is a choice
     for the target, not a measurement.
   - HTSlib keeps no text, so this cannot be undone over it. noodles' lazy record keeps the text
     (verified for INFO), so an adapter can reparse it.
4. **Write side: "same QUAL" breaks at large QUAL.**
   - HTSlib prints QUAL and Float INFO to 6 significant digits. GATK writes `12345.67`; HTSlib
     writes `12345.7`.
   - noodles prints the shortest f32, which is exact at two decimals only below 2^17 (131,072).
   - The goldens never reach either limit: their largest QUAL is 584.49. Joint-called cohorts
     routinely do.

Measured below means run here, on 2026-12-08. Read from code means the htsjdk 5.0.0 source
(`htsjdk/` at tag `5.0.0`) and the gatk-rs and htsjdk-rs sources. Quoted means taken from an
existing note, not re-run.

## What was run

The tools sit outside the repository, in the shared notes folder under `identical-calls-probe/`,
next to their raw outputs.

- **HTSlib over every gatk-rs golden.**
  - HTSlib 1.19.1, reached through `rust-htslib` 1.0.2, the pin of decision 0054.
  - It read every base64 BGZF stream (BAM or BGZF VCF) and every text VCF in the 373
    `crates/*/tests/data/*.txt.gz` goldens of gatk-rs `main` (`c333e38f`).
  - Its reading was compared with htsjdk-rs's reading of the same bytes, field by field and
    typed. The comparators are copied from decision 0054's branch: `fields.rs`, and
    `compare_record` of the VCF cross-check.
  - These are files GATK 4.7.0.0 read or wrote, not files the port wrote.
- **HaplotypeCaller's input through three readers.**
  - The `hc_end_to_end` golden carries its input as SAM text. The port (`read_sam`), HTSlib and
    noodles 0.120.0 each read it.
  - Compared per record: name, flags, reference, position, MAPQ, CIGAR, mate, TLEN, bases,
    qualities and tag count.
- **The f32 question, through GATK itself.**
  - The container is `broadinstitute/gatk@sha256:7da5cf58…`, which reports GATK 4.7.0.0 and
    HTSJDK 5.0.0.
  - Each tool ran on golden inputs twice. Once as written. Once with every `Float` value (QUAL,
    INFO, FORMAT, chosen by the header's types) replaced by the f64 of its f32, which is what an
    adapter over an f32 record would hand GATK.
- **The read quirks, through GATK itself.**
  - Each quirk was injected into the GenotypeGVCFs or SelectVariants golden input.
  - GATK ran on the text as written. Where such a text exists, it also ran on the text whose
    htsjdk reading equals HTSlib's reading.
  - The gatk-rs CLI ran on each as-written input. Its binary is `target/debug/gatk-rs`, built
    from `main` on 7 December.
  - noodles 0.120.0 (typed `record_bufs` and lazy `records`) and HTSlib then read each input, to
    see what an adapter over them would receive.
- **The write side.**
  - HTSlib read every text VCF in the goldens and wrote it back: 560 files, all compared. Each
    QUAL, INFO and FORMAT value it wrote was compared with GATK's text, as a number at the
    decimals GATK printed.
  - Separately, HTSlib wrote QUALs of 33.33 to 1,234,567.89. noodles' QUAL writer is
    `write!("{n}")` on an `f32`, so its output is Rust's f32 `Display`.

**Not run.**
- A full swap of gatk-rs's reader. `ReadsDataSource` and the feature sources read through
  htsjdk-rs types; swapping them is the adapter this note sizes. When two readers hand the engine
  the same record, the calls are the same by construction. So the reading layer was measured,
  plus GATK's own response to each difference.
- CRAM through noodles.

## Layer 1: containers (BGZF, BAM records, indices)

| | Files | Records | Disagreements |
|---|---|---|---|
| noodles 0.119.0 over the goldens, **quoted** from gatk-rs `docs/a-second-reader.md` (368 goldens then; the gate now pins 0.120.0 over 373) | 582 BGZF streams, 228 BAI, 13 tabix, 527 VCF | 88,224 BAM, 2,599 VCF | 4: three where noodles is stricter on purpose, one htsjdk-rs bug (`FT=PASS`) |
| HTSlib over the goldens, BAM | 532 read by both, 20 refused by HTSlib | 88,094 | 0 field disagreements in the files both read |
| HTSlib over the goldens, VCF | 567 read by both, 142 refused by both | 2,826 | 6 values (below) and 56 header repairs, none in a value a caller uses |
| HC end-to-end input, SAM text | 1 | 1,447 by each reader | 0, for HTSlib and for noodles |
| HTSlib over the port's own output, decision 0054 (quoted) | 135 BAM, 68 SAM, 132 BAI, 125 VCF, 69 BGZF VCF, 69 TBI | 264,176 BAM/SAM, 69,971 VCF | each judged in 0054 |

**The 20 BAMs HTSlib refuses.**
- They come from `split_n_cigar_reads`, `apply_bqsr`, `print_reads`, `counting_walkers`,
  `interval_walker`, `read_walker`, `reads_query`, `read_anonymizer` and `spark_walkers`.
- Each holds a record whose CIGAR consumes fewer or more bases than SEQ carries, such as `5M` or
  `3M2N5M` over 10 bases. That is outside the SAM specification.
- HTSlib's `bam_read1` refuses that record (`CIGAR and query sequence lengths differ`), and
  `rust-htslib` stops the file there.
- GATK reads the file under its default `SILENT` stringency, and `WellformedReadFilter` drops the
  record. GATK even writes such records: line 22 of the SplitNCigarReads golden carries `3M5S`
  over 10 bases.
- noodles reads all of them.
- Under HTSlib, a tool fails where GATK calls. `rust-htslib` offers no way to skip that check.

**The VCF disagreements.**
- **56 header repairs.** HTSlib adds contigs to a VCF that has no `##contig` lines.
- **`AS_MQ=57.52,` from Mutect2's gVCF (2).**
  - HTSlib reads `[57.52, missing]` and the port reads `["57.52", ""]`: the same meaning.
  - noodles refuses this value, which GATK writes itself.
- **`AS_UNIQ_ALT_READ_COUNT=4|0` (2).**
  - GATK writes raw allele-specific data into a field it declares Integer, and HTSlib keeps the
    prefix `4`.
  - This is the one place where a GATK-written file loses data in HTSlib. Its consumers are the
    gVCF reducers.
- **`VQSLOD=nonsense` (1).** A malformed input, on purpose.
- **Genotype `FT=LowQD;LowGQ` (1).** htsjdk sorts a genotype's filters
  (`GenotypeBuilder.filters`), and HTSlib keeps the text order.

**Fields read from code, not measured here:**

| Field | Who reads it in gatk-rs | Reader dependence |
|---|---|---|
| CRAM `MD`/`NM` | `NM`: HC's pileup-based alleles (`pileup_based_alleles.rs`, which computes it when absent), SA tags, SV tools, AddOriginalAlignmentTags, PathSeq. `MD`: SetNmMdAndUqTags writes it. | htsjdk and HTSlib regenerate both on CRAM decode when a reference is loaded (0054's CRAM cross-check: no value disagreement once tags are compared by name). noodles' CRAM was not measured. |
| CRAM `0x20` (mate reversed) | `has_well_defined_fragment_size` (adaptor clipping in HC and Mutect2), `MateDifferentStrandReadFilter` | 0054 found that htsjdk and the port rebuild a pair's mate bits from the decoded mate, while HTSlib keeps the stored flag. This reaches adaptor clipping, but only where the stored flag contradicts the mate, which is outside the specification. |
| Tag order and integer width | read by name and as an integer everywhere | presentation; no call reads either |
| Read filters | operate on the model | depend on the reader only through the fields above: CIGAR and SEQ lengths, `0x20` |

## Layer 2: how VCF text becomes values

Each row is a reading rule htsjdk applies.

- The middle columns were measured: GATK ran on both texts, and noodles and HTSlib read the
  injected input.
- "GATK-written" says whether a file GATK or Picard writes can trigger the rule.
- "Adapter can recover" says whether code over that reader can rebuild what htsjdk reads.
- On GenotypeGVCFs, a QD above 35 is replaced by a draw from a generator seeded once per JVM.
  Losing a site therefore shifts the QD of the sites after it, one draw each. Those shifts are
  not listed as effects.

| Rule (htsjdk 5.0.0) | GATK-written? | Reaches GATK's result? (measured) | HTSlib holds | noodles holds | Adapter can recover |
|---|---|---|---|---|---|
| **Float text parsed as f64** | **yes, every file** | variants, QUAL, FILTER, GT, AD, PL: no change. VQSLOD: 85 of 257 in the recal file (4th decimal), 3 of 300 as ApplyVQSR writes them, one tranche `minVQSLod` −75.0274 → −75.0279. FilterMutectCalls: nothing moved on its 8 records | f32, no text | typed: f32. lazy: the text | HTSlib: no. noodles: yes, by parsing the text itself |
| Partial `PL` (`900,.,900,…`) dropped whole (`decodeInts`, htsjdk#1385) | no | yes: the site disappears from GenotypeGVCFs, exactly as with no PL | `[900, missing, …]` | `[Some(900), None, …]` | yes, both: drop the field when any element is missing |
| Partial `AD` (`8,.,0`) dropped whole | no | yes: the output AD `8,4` becomes `12,0`, exactly as with no AD | the elements | the elements | yes, both |
| `GL` without `PL` converted to PL | rare (VCF 4.0-era tools) | yes: GATK genotypes the site as if PL were there; without the conversion the site is lost | GL, f32 | GL, f32 | yes, both: port `GenotypeLikelihoods.fromGLField(…).getAsPLs()` |
| `REF` upper-cased (`parts[3].toUpperCase()`) | no | lower-case `a`/`c` gives the same calls as `A`/`C` | case kept | case kept | yes, both |
| `GQ` given as a float, rounded (`Math.round`) | no | 40.6 gives RGQ 41 on five reference sites; 40 would give 40 | refuses the record (`Invalid character '.' in 'GQ'`) | typed: refuses the file. lazy: reads it | HTSlib: no. noodles: yes, through the lazy record |
| A Flag with a value (`DB=false`) kept as text | no | GATK's VariantFiltration on `DB` throws `ClassCastException` (String to Boolean). With the flag set, it runs | `flag()` is true; `string()` refuses the field, so the value is not exposed | typed: refuses the file (`InvalidFlag`). lazy: the text `DB=false` | HTSlib: no. noodles: yes |
| INFO `-2147483647` kept as an integer | no | yes: `DP < 10` filters the site (`lowDP`); read as missing, the site passes | missing, with a warning | `Integer(-2147483647)` | HTSlib: no. noodles: yes |
| Undeclared INFO key, header left as it is | no | GATK refuses to write (`Key XX … isn't defined in the VCFHeader`). With HTSlib's added definition, it runs | adds `Type=String` | keeps `String("5")`, no definition | yes, both: refuse at write, as htsjdk does |

On every as-written input, the gatk-rs CLI gave GATK's output field for field, or GATK's refusal,
with one exception: on `DB=false`, the port writes a VCF where GATK throws (follow-ups below).

Read from code, not measured here:
- htsjdk repairs standard header lines on read (`VCFStandardHeaderLines.repairStandardHeaderLines`:
  AD to `Number=R`, GQ to `Type=Integer`, and so on);
- it upgrades VCF 3.x and 4.0 on the fly;
- it parses genotypes lazily, so a malformed genotype fails only when touched.

An adapter would carry each of these. htsjdk-rs already does: `standard_header_lines.rs`,
`genotype_parse.rs`, decision 0048.

## Write side

**HTSlib writing back the goldens' 560 text VCFs:**
- 21,405 values came out as the same text;
- 2,432 came out as the same value at GATK's printed precision, in other text (`0.500` becomes
  `0.5`);
- 5 came out as other text, all from the rows above: `AS_MQ`'s trailing empty value,
  `AS_UNIQ_ALT_READ_COUNT`, `VQSLOD=nonsense`;
- none came out as another value.

**But the goldens' largest QUAL is 584.49.** At realistic magnitudes:

| GATK writes | HTSlib writes | noodles writes (f32 `Display`) |
|---|---|---|
| 33.33 | 33.33 | 33.33 |
| 12345.67 | 12345.7 | 12345.67 |
| 98765.43 | 98765.4 | 98765.43 |
| 123456.78 | 123457 | 123456.78 |
| 1234567.89 | 1.23457e+06 | 1234567.9 |

HTSlib keeps two decimals only below 10,000. noodles keeps them while the f32 spacing is below
0.01, which holds up to 2^17 = 131,072; above that, two GATK values can print as one. GATK
formats its annotations as strings ("%.3f" and the like), and a typed writer reformats them.

**So under "same QUAL", neither writer can carry the output as it is.** The adapter would hand
the writer GATK's own strings for QUAL and INFO. Neither writer's typed API takes a preformatted
QUAL.

## What could go, and what must stay

gatk-rs imports the port's model far more than its readers or writers. These are counts of `use`
paths in `crates/*/src` of gatk-rs `main`, over 241 files:

- `htsjdk_vcf::variant` 263, `header` 184, `allele` 93;
- `htsjdk_bam::header` 155, `record` 154, `tag` 112, `cigar` 64;
- the readers and writers: `htsjdk_vcf::reader` 96, `htsjdk_bam::reader` 35, `writer` 10,
  `htsjdk_cram::reader` 10.

GATK's arithmetic is written against `VariantContext`, `Genotype`, `Allele` and `SAMRecord`
behaviour, so the model is a port whatever reads the file.

**Could go under "same calls".** Line counts are of htsjdk-rs `src`.
- `gkl-deflate` (4,266);
- the byte-exact side of `htsjdk-bgzf` (part of 3,404);
- the BAM encoder's byte-exact choices, and the BAI and tabix byte layout;
- the CRAM codecs and writer (most of `htsjdk-cram`'s 21,146), once a CRAM reader is measured;
- BCF2 (3,480).

These are what byte identity costs, and a reader of the field could stand in for them. For BAM
that means noodles, which agreed on 88,224 records and on HC's input. HTSlib could too, except on
the 20 malformed BAMs.

**Must stay under either target:**
- the record, variant, genotype, allele, CIGAR, tag and header model;
- the VCF value rules in layer 2: f64 from text, the whole-field drop of `decodeInts`, GL to PL,
  REF upper-casing, GQ rounding, flag values kept as text, `-2147483647` kept, header repair,
  lazy genotypes;
- GATK's own number formatting on output;
- leniency on malformed CIGARs.

In htsjdk-rs the VCF decode is about 4,850 lines: `reader`, `record_parse`, `genotype_parse`,
`header_parse`, `standard_header_lines`, `genotype_likelihoods`, `allele`, `attributes`. Over
noodles' lazy record it would shrink to the rules alone, since noodles already tokenizes the
line.

HTSlib cannot carry it. Four rows (f64, GQ rounding, flag values, `-2147483647`) are lost before
an adapter sees them, and its writer rounds QUAL above 10,000.

**The cut in lines**, counted over htsjdk-rs `src` without benches (64,607 lines in all):

| Goes under "same calls" | Lines | Replaced by | Measured? |
|---|---|---|---|
| CRAM, every codec, the reader and the writer | 20,797 | noodles CRAM | no: measure first, MD/NM regeneration included |
| BAM/SAM reader and writer, BAI/CSI/SBI, query, SAM text | 5,912 | noodles `bam`, `sam`, `csi` | reading: yes (88,224 records, HC input). Writing: no |
| `gkl-deflate` | 4,266 | `flate2` | not needed: a BGZF reader inflates to what the stream says |
| BCF2 | 3,480 | noodles `bcf` | no |
| BGZF reader and writer (the terminator check stays) | 3,165 | noodles `bgzf` | reading: yes (582 streams) |
| Tribble indices, tabix | 2,648 | noodles `tabix`, `csi` | reading: yes (13 tabix, 112 queries) |
| VCF gz, indexed writer, tabix query | 601 | noodles | no |
| **Total** | **40,869 (63%)** | | |

| Stays under "same calls" | Lines | Why, measured |
|---|---|---|
| VCF value rules (`reader`, `record_parse`, `genotype_parse`, `header_parse`, `standard_header_lines`, `genotype_likelihoods`, `attributes`) | 4,409 | each row of layer 2 changes GATK's result; over noodles' lazy record the tokenizing part goes, and the rules stay |
| VCF formatting (`encoder`, `jformat`) | 1,165 | neither writer gives GATK's QUAL above 10,000 (HTSlib) or 131,072 (noodles) |
| The model and the utilities GATK calls (record, tag, CIGAR, header, variant, allele, genotypes, intervals, sequence, MD/NM, liftover, FASTA, overlap, sorting…) | about 18,000 | gatk-rs imports them 1,000+ times; GATK's arithmetic is written against them |

**Net.** Under "same calls", noodles could replace the container decode (BGZF reading, BAM
records, indices) and tokenize VCF lines. A Rust reimplementation of htsjdk's model and of its
VCF value and formatting rules stays: a smaller port than today's, but still a port. HTSlib
cannot carry the VCF side without moving VQSLOD and QUAL text.

## Follow-ups this found

- **Port divergence.** VariantFiltration on `DB=false` throws in GATK 4.7.0.0
  (`ClassCastException` on its path into JEXL), and gatk-rs writes a VCF. The input is outside
  the specification, but the oracle's answer is the error.
- **Java side.** The `DB=false` crash is GATK's behaviour on malformed input, not an improvement
  found here, so no Java PR is prepared. htsjdk#1385 already covers the partial AD/PL drop
  (decision 0054).
- **More f32 runs.** The f32 run covers the VQSR and FilterMutectCalls goldens only.
  CalculateGenotypePosteriors and a Mutect2 germline resource (gnomAD `AF`) are the next
  consumers of input floats, worth one run each.
- **CRAM through noodles**, MD/NM included, is unmeasured.
- **Port version.** The probe used htsjdk-rs `main` (`0a80fc9`). gatk-rs pins `1e71283`, 232
  commits behind, so a reading rule changed in between would not show here.
