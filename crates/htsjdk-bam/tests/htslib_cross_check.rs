//! HTSlib reads the BAM, SAM and BAI this crate writes (decision 0054).
//!
//! The reader is HTSlib 1.19.1, the C library samtools is built on, through `rust-htslib` 1.0.2
//! (which vendors it in `hts-sys` 2.2.1). It shares no code with htsjdk, with noodles or with this
//! port. A dev-dependency only: it reads what the port wrote and never writes a byte of it.
//!
//! What is written, every case by the port's own writers:
//!
//!  * every record `bam_codec`'s golden holds (each tag type, every `B` subtype, long CIGARs past
//!    65,535 operators, unmapped and placed-unmapped shapes, every boundary of every field). The
//!    `bam-codec` suite holds the port's encoding of each to htsjdk's bytes; here the port decodes
//!    those bytes, writes them as one BAM and as SAM text, and HTSlib reads both;
//!  * every BAM in this crate's goldens, read by the port and written again by `BamWriter`, with a
//!    BAI from the indexing writer when it is coordinate-sorted; the golden bytes themselves are
//!    read too, since the suites hold the port to them;
//!  * a BAI from `build_bam_index` over each sorted golden BAM.
//!
//! HTSlib's reading of each file is compared with the port's own reading of the same bytes, field
//! by field and typed: the tag's type letter as well as its value (except in SAM, whose `i` has no
//! width), floats by their bits. Text is never compared, because two correct writers format a float
//! differently. A BAI is read by HTSlib and queried: its per-reference counts, every
//! mapped record over its own span, and the unplaced reads.
//!
//! Every disagreement is in [`KNOWN`] with its verdict. One nobody has judged fails the test, and so
//! does a judged one that no longer occurs, so the list cannot rot (decision 0054).

use std::collections::BTreeMap;
use std::io::Read as _;
use std::path::{Path, PathBuf};

use htsjdk_bam::build_index::build_bam_index;
use htsjdk_bam::header::{SamHeader, SequenceRecord};
use htsjdk_bam::reader::BamReader;
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::sam_file::{read_sam_with, write_sam};
use htsjdk_bam::text_parse::ValidationStringency;
use htsjdk_bam::writer::BamWriter;
use rust_htslib::bam::{self, FetchDefinition, Read as _};

#[path = "htslib/fields.rs"]
mod fields;
use fields::{htslib_fields, ours_fields};

/// Every disagreement found, with its verdict: `(where it starts, what it contains, verdict)`.
const KNOWN: &[(&str, &str, &str)] = &[
    (
        "bam: ",
        " cigar: port \"6553",
        "htsjdk-rs bug. Above 65535 operators the BAM keeps the CIGAR in a CG tag behind a \
         kS mN placeholder; htsjdk 5.0.0 (BAMRecord.getCigar) and HTSlib (bam_tag2cigar) both \
         restore it and drop CG, the port keeps the placeholder and CG, and so writes them into \
         SAM. htsjdk is right: no Java PR.",
    ),
    (
        "bam: ",
        "CG:B:i:[",
        "htsjdk-rs bug. Above 65535 operators the BAM keeps the CIGAR in a CG tag behind a \
         kS mN placeholder; htsjdk 5.0.0 (BAMRecord.getCigar) and HTSlib (bam_tag2cigar) both \
         restore it and drop CG, the port keeps the placeholder and CG, and so writes them into \
         SAM. htsjdk is right: no Java PR.",
    ),
    (
        "sam: ",
        " cigar: port \"6553",
        "htsjdk-rs bug. Above 65535 operators the BAM keeps the CIGAR in a CG tag behind a \
         kS mN placeholder; htsjdk 5.0.0 (BAMRecord.getCigar) and HTSlib (bam_tag2cigar) both \
         restore it and drop CG, the port keeps the placeholder and CG, and so writes them into \
         SAM. htsjdk is right: no Java PR.",
    ),
    (
        "sam: ",
        "CG:B:i:[",
        "htsjdk-rs bug. Above 65535 operators the BAM keeps the CIGAR in a CG tag behind a \
         kS mN placeholder; htsjdk 5.0.0 (BAMRecord.getCigar) and HTSlib (bam_tag2cigar) both \
         restore it and drop CG, the port keeps the placeholder and CG, and so writes them into \
         SAM. htsjdk is right: no Java PR.",
    ),
    (
        "bam: ",
        "XS:Z:\u{e9}",
        "Outside the specification: a Z value is printable ASCII. htsjdk writes U+00E9 as the \
         single Latin-1 byte E9; HTSlib's C reader takes it (samtools shows \\351), \
         rust-htslib 1.0.2 refuses a Z value that is not UTF-8.",
    ),
];

#[derive(Default)]
struct Report {
    read: BTreeMap<&'static str, usize>,
    disagreements: Vec<String>,
}

impl Report {
    fn count(&mut self, kind: &'static str, n: usize) {
        *self.read.entry(kind).or_default() += n;
    }
    fn differ(&mut self, kind: &str, at: &str, what: String) {
        self.disagreements.push(format!("{kind}: {at}: {what}"));
    }
}

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data")
}

fn golden(name: &str) -> String {
    let mut text = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(data().join(name)).expect("golden"))
        .read_to_string(&mut text)
        .expect("golden is gzip");
    text
}

fn unhex(hex: &str) -> Vec<u8> {
    (0..hex.len() / 2)
        .map(|i| u8::from_str_radix(&hex[2 * i..2 * i + 2], 16).unwrap())
        .collect()
}

/// A scratch file HTSlib can open: it reads paths, not slices.
fn scratch(name: &str, bytes: &[u8]) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("htslib-cross-check-bam");
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join(name);
    std::fs::write(&path, bytes).unwrap();
    path
}

// ---------------------------------------------------------------------------------------------
// A file

/// SAM's `i` carries no width: each reader picks one for itself, so only the value is compared.
fn widthless(fields: Vec<(&'static str, String)>) -> Vec<(&'static str, String)> {
    fields
        .into_iter()
        .map(|(f, v)| match f {
            "tags" => (
                f,
                v.split(' ')
                    .map(|t| match t.get(2..5) {
                        Some(":c:" | ":C:" | ":s:" | ":S:" | ":I:") => {
                            format!("{}:i:{}", &t[..2], &t[5..])
                        }
                        _ => t.to_string(),
                    })
                    .collect::<Vec<_>>()
                    .join(" "),
            ),
            _ => (f, v),
        })
        .collect()
}

/// HTSlib reads `path` (BAM or SAM), and its header and records are compared with the port's.
fn compare_file(
    kind: &'static str,
    at: &str,
    path: &Path,
    dictionary: &[(String, i32)],
    text: &str,
    ours: &[BamRecord],
    report: &mut Report,
) {
    let mut reader = match bam::Reader::from_path(path) {
        Ok(r) => r,
        Err(e) => {
            report.differ(kind, at, format!("HTSlib refuses the file: {e}"));
            return;
        }
    };
    let header = reader.header().clone();
    let theirs: Vec<(String, i32)> = (0..header.target_count())
        .map(|tid| {
            (
                String::from_utf8_lossy(header.tid2name(tid)).into_owned(),
                header.target_len(tid).map_or(-1, |l| l as i32),
            )
        })
        .collect();
    if theirs != dictionary {
        report.differ(
            kind,
            at,
            format!("dictionary: port {dictionary:?}, HTSlib {theirs:?}"),
        );
    }
    let their_text = String::from_utf8_lossy(header.as_bytes()).into_owned();
    if their_text != text {
        report.differ(
            kind,
            at,
            format!("header text: port {text:?}, HTSlib {their_text:?}"),
        );
    }
    let mut theirs = Vec::new();
    for result in reader.records() {
        match result {
            Ok(r) => theirs.push(r),
            Err(e) => {
                report.differ(
                    kind,
                    at,
                    format!("HTSlib refuses record {}: {e}", theirs.len()),
                );
                return;
            }
        }
    }
    if theirs.len() != ours.len() {
        report.differ(
            kind,
            at,
            format!("{} records, HTSlib reads {}", ours.len(), theirs.len()),
        );
    }
    for (n, (o, t)) in ours.iter().zip(&theirs).enumerate() {
        let (ours, theirs) = match kind {
            "sam" => (widthless(ours_fields(o)), widthless(htslib_fields(t))),
            _ => (ours_fields(o), htslib_fields(t)),
        };
        for ((field, a), (_, b)) in ours.into_iter().zip(theirs) {
            if a != b {
                report.differ(
                    kind,
                    at,
                    format!(
                        "record {n} ({}) {field}: port {a:?}, HTSlib {b:?}",
                        o.read_name
                    ),
                );
            }
        }
    }
    report.count(kind, 1);
    report.count(
        match kind {
            "sam" => "sam records",
            _ => "bam records",
        },
        theirs.len(),
    );
}

/// The port's records in coordinate order, which is what a BAI can index.
fn coordinate_sorted(records: &[BamRecord]) -> bool {
    let key = |r: &BamRecord| match r.reference_index {
        -1 => (u32::MAX, 0),
        i => (i as u32, r.alignment_start),
    };
    records.windows(2).all(|w| key(&w[0]) <= key(&w[1]))
}

/// HTSlib loads `bai` for `bam` and answers from it: counts, each record's span, the unplaced.
fn check_bai(
    at: &str,
    bam_path: &Path,
    bai: &[u8],
    references: usize,
    records: &[BamRecord],
    report: &mut Report,
) {
    let bai_path = scratch(
        &format!("{}.bai", bam_path.file_name().unwrap().to_string_lossy()),
        bai,
    );
    let mut reader = match bam::IndexedReader::from_path_and_index(bam_path, &bai_path) {
        Ok(r) => r,
        Err(e) => {
            report.differ("bai", at, format!("HTSlib refuses the index: {e}"));
            return;
        }
    };
    report.count("bai", 1);

    // The pseudo-bin's counts, which htsjdk and HTSlib both keep per reference.
    let mut wanted = vec![(0u64, 0u64); references];
    let mut unplaced = 0u64;
    for r in records {
        match r.reference_index {
            -1 => unplaced += 1,
            i if r.read_unmapped() => wanted[i as usize].1 += 1,
            i => wanted[i as usize].0 += 1,
        }
    }
    match reader.index_stats() {
        Ok(stats) => {
            let theirs: Vec<(u64, u64)> = stats
                .iter()
                .filter(|s| s.0 >= 0)
                .map(|s| (s.2, s.3))
                .collect();
            let their_unplaced = stats.iter().find(|s| s.0 == -1).map_or(0, |s| s.3);
            if theirs != wanted || their_unplaced != unplaced {
                report.differ(
                    "bai",
                    at,
                    format!(
                        "counts: records {wanted:?} + {unplaced} unplaced, HTSlib {theirs:?} + \
                         {their_unplaced}"
                    ),
                );
            }
        }
        Err(e) => report.differ("bai", at, format!("HTSlib has no counts: {e}")),
    }

    // Placed records over their own span: the query must return each. Every 16th, and the last of
    // each reference; a full run returned all 163,842 (decision 0054).
    for (n, r) in records.iter().enumerate() {
        let last = records
            .get(n + 1)
            .is_none_or(|next| next.reference_index != r.reference_index);
        if r.reference_index < 0 || (n % 16 != 0 && !last) {
            continue;
        }
        let start = r.alignment_start as i64 - 1;
        let end = (r.alignment_end() as i64).max(start + 1);
        if let Err(e) = reader.fetch((r.reference_index, start, end)) {
            report.differ("bai query", at, format!("record {n}: {e}"));
            continue;
        }
        report.count("bai queries", 1);
        let found = reader.records().filter_map(Result::ok).any(|h| {
            h.qname() == r.read_name.as_bytes() && h.flags() == r.flags && h.pos() == start
        });
        if !found {
            report.differ(
                "bai query",
                at,
                format!(
                    "record {n} ({}) is not returned over {}:{}-{end}",
                    r.read_name, r.reference_index, start
                ),
            );
        }
    }
    if reader.fetch(FetchDefinition::Unmapped).is_ok() {
        let theirs = reader.records().filter_map(Result::ok).count() as u64;
        if theirs != unplaced {
            report.differ(
                "bai query",
                at,
                format!("{unplaced} unplaced records, HTSlib's query returns {theirs}"),
            );
        }
    }
}

/// One BAM, through every writer this crate has for it.
fn write_and_compare(
    name: &str,
    at: &str,
    header: &SamHeader,
    records: &[BamRecord],
    report: &mut Report,
) {
    // The BAM writer, indexing when the order allows it.
    let sorted = coordinate_sorted(records);
    let mut writer = BamWriter::new(Vec::new(), header).expect("a writer");
    if sorted {
        writer = writer.with_index();
    }
    for (n, record) in records.iter().enumerate() {
        if let Err(e) = writer.write(record) {
            report.differ(
                "bam",
                at,
                format!("the port refuses to write record {n}: {e}"),
            );
            return;
        }
    }
    let (bam, bai) = if sorted {
        let (bam, bai) = writer.finish_with_index().expect("the file closes");
        (bam, Some(bai))
    } else {
        (writer.finish().expect("the file closes"), None)
    };
    let path = scratch(&format!("{name}.bam"), &bam);
    // The port's own reading of what it wrote is what HTSlib's is held against.
    let inflated = htsjdk_bgzf::read::decompress_all(&bam).expect("the port reads its BGZF");
    let reader = BamReader::new(&inflated).expect("the port reads its header");
    let back = reader.header.clone();
    let back_records: Vec<BamRecord> = reader.collect::<Result<_, _>>().expect("and its records");
    compare_file(
        "bam",
        at,
        &path,
        &back.binary_sequences,
        &back.raw_text,
        &back_records,
        report,
    );
    if let Some(bai) = bai {
        check_bai(
            at,
            &path,
            &bai,
            back.binary_sequences.len(),
            &back_records,
            report,
        );
    }

    // SAM text, from the records the port read back, as a BAM-to-SAM conversion would write it.
    // Read back SILENT: htsjdk writes records its own STRICT reader refuses (see `read_sam_with`).
    match write_sam(header, &back_records) {
        Some(sam) => {
            let path = scratch(&format!("{name}.sam"), sam.as_bytes());
            let (_, sam_records) =
                read_sam_with(&sam, ValidationStringency::Silent).expect("the port reads its SAM");
            let sam_header: String = sam
                .lines()
                .take_while(|l| l.starts_with('@'))
                .map(|l| format!("{l}\n"))
                .collect();
            compare_file(
                "sam",
                at,
                &path,
                &back.binary_sequences,
                &sam_header,
                &sam_records,
                report,
            );
        }
        None => report.count("sam the port declines to write", 1),
    }
}

// ---------------------------------------------------------------------------------------------
// The cases

/// `bam_codec`'s records, decoded by the port, written as one file.
fn codec_cases(report: &mut Report) {
    let mut records = Vec::new();
    for line in golden("bam_codec.txt.gz").lines() {
        let Some((name, hex)) = line.split_once('\t') else {
            continue;
        };
        if line.starts_with('#') {
            continue;
        }
        match BamRecord::decode(&unhex(hex)) {
            Ok(Some((record, _))) => records.push((name.to_string(), record)),
            other => report.differ(
                "bam",
                &format!("bam_codec.txt.gz:{name}"),
                format!("the port does not decode htsjdk's bytes: {other:?}"),
            ),
        }
    }
    let references = records
        .iter()
        .map(|(_, r)| r.reference_index.max(r.mate_reference_index))
        .max()
        .unwrap_or(0)
        + 1;
    let mut header = SamHeader::new();
    for i in 0..references {
        // Long enough for the furthest start plus the longest span the cases carry.
        header
            .sequences
            .push(SequenceRecord::new(&format!("chr{}", i + 1), 1 << 29));
    }
    let names: Vec<String> = records.iter().map(|(n, _)| n.clone()).collect();
    let records: Vec<BamRecord> = records.into_iter().map(|(_, r)| r).collect();
    report.count("bam_codec cases", records.len());
    write_and_compare(
        "bam_codec",
        &format!("bam_codec.txt.gz ({} cases)", names.len()),
        &header,
        &records,
        report,
    );
}

/// Every BGZF BAM a golden of this crate carries, as hex.
fn golden_bams() -> Vec<(String, Vec<u8>)> {
    let mut out = Vec::new();
    let mut files: Vec<_> = std::fs::read_dir(data())
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|f| f.ends_with(".txt.gz"))
        .collect();
    files.sort();
    for file in files {
        for (n, line) in golden(&file).lines().enumerate() {
            let mut from = 0;
            while let Some(i) = line[from..].find("1f8b0804") {
                let start = from + i;
                let end = line[start..]
                    .find(|c: char| !c.is_ascii_hexdigit())
                    .map_or(line.len(), |e| start + e);
                from = end;
                let bytes = unhex(&line[start..end]);
                if htsjdk_bgzf::read::decompress_all(&bytes)
                    .is_ok_and(|d| d.starts_with(b"BAM\x01"))
                {
                    out.push((format!("{file}:{}:{start}", n + 1), bytes));
                }
            }
        }
    }
    out
}

fn corpus(report: &mut Report) {
    for (i, (at, bytes)) in golden_bams().into_iter().enumerate() {
        let inflated = htsjdk_bgzf::read::decompress_all(&bytes).unwrap();
        let reader = match BamReader::new(&inflated) {
            Ok(r) => r,
            Err(e) => {
                report.differ("bam", &at, format!("the port refuses the header: {e:?}"));
                continue;
            }
        };
        let header = reader.header.clone();
        let records: Result<Vec<BamRecord>, _> = reader.collect();
        let records = match records {
            Ok(r) => r,
            Err(e) => {
                // A golden made unreadable on purpose: HTSlib must refuse it too.
                let path = scratch(&format!("golden{i}.bam"), &bytes);
                let theirs = bam::Reader::from_path(&path)
                    .map(|mut r| r.records().filter(|r| r.is_err()).count());
                if !matches!(theirs, Ok(n) if n > 0) && theirs.is_ok() {
                    report.differ(
                        "bam",
                        &at,
                        format!("the port refuses a record ({e:?}), HTSlib reads them all"),
                    );
                } else {
                    report.count("bam refused by both", 1);
                }
                continue;
            }
        };

        // The golden itself: htsjdk's bytes, which the suites hold the port to.
        let path = scratch(&format!("golden{i}.bam"), &bytes);
        compare_file(
            "bam",
            &format!("{at} as the fixture holds it"),
            &path,
            &header.binary_sequences,
            &header.raw_text,
            &records,
            report,
        );
        if coordinate_sorted(&records) {
            match build_bam_index(&bytes) {
                Ok(bai) => check_bai(
                    &format!("{at} build_bam_index"),
                    &path,
                    &bai,
                    header.binary_sequences.len(),
                    &records,
                    report,
                ),
                Err(e) => report.differ("bai", &at, format!("build_bam_index refuses: {e:?}")),
            }
        }

        // Written again by the port, whenever the text header and the binary dictionary agree:
        // the writer takes one header, and a golden that makes them differ is about exactly that.
        let text_dictionary: Vec<(String, i32)> = header
            .text
            .sequences
            .iter()
            .map(|s| (s.name.clone(), s.length))
            .collect();
        if text_dictionary == header.binary_sequences {
            write_and_compare(
                &format!("rewritten{i}"),
                &at,
                &header.text,
                &records,
                report,
            );
        } else {
            report.count("bam whose dictionaries differ, not rewritten", 1);
        }
    }
}

#[test]
fn htslib_reads_what_htsjdk_rs_writes() {
    let mut report = Report::default();
    codec_cases(&mut report);
    corpus(&mut report);

    let mut known: BTreeMap<usize, usize> = BTreeMap::new();
    let mut unknown = Vec::new();
    for d in &report.disagreements {
        match KNOWN
            .iter()
            .position(|(at, what, _)| d.starts_with(at) && d.contains(what))
        {
            Some(i) => *known.entry(i).or_default() += 1,
            None => unknown.push(d),
        }
    }
    eprintln!("read: {:#?}", report.read);
    for (i, (at, _, verdict)) in KNOWN.iter().enumerate() {
        eprintln!(
            "known, {} times: {at} {verdict}",
            known.get(&i).copied().unwrap_or(0)
        );
    }
    for d in unknown.iter().take(200) {
        eprintln!("{d}");
    }
    assert!(
        unknown.is_empty(),
        "{} disagreements nobody has judged",
        unknown.len()
    );
    let gone: Vec<&str> = (0..KNOWN.len())
        .filter(|i| !known.contains_key(i))
        .map(|i| KNOWN[i].0)
        .collect();
    assert!(
        gone.is_empty(),
        "known disagreements that no longer occur: {gone:?}"
    );
}
