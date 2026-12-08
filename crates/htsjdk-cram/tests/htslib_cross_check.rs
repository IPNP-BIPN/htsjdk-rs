//! HTSlib reads the CRAM this crate writes (decision 0054).
//!
//! The reader is HTSlib 1.19.1 through `rust-htslib` 1.0.2, a dev-dependency only, with the
//! reference as a FASTA and `.fai` on disk. The port writes one set of records as CRAM 3.1, its
//! default, and as CRAM 3.0: every read feature its writer makes (substitutions, `N`, soft and hard
//! clips, insertions, deletions, skips), every tag type and every `B` subtype, the `SA` and `XA`
//! tags its trial compresses with bzip2, absent qualities, pairs in one slice and across
//! references, placed-unmapped and unplaced reads, and the flags that change how a record is
//! stored. HTSlib's reading of each file is compared field by field with the port's own reading of
//! the same bytes, as in `htsjdk-bam`'s cross-check, whose record fields this test shares.
//!
//! The BAI the port can write beside a CRAM is htsjdk's own: HTSlib indexes a CRAM with `.crai`,
//! so it is not read here.
//!
//! Every disagreement is in [`KNOWN`] with its verdict. One nobody has judged fails the test, and so
//! does a judged one that no longer occurs (decision 0054).

use std::collections::{BTreeMap, HashMap};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use htsjdk_bam::header::{ReadGroup, SamHeader, SequenceRecord};
use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{Tag, TagValue};
use htsjdk_cram::reader::{CramReader, ReferenceSource};
use htsjdk_cram::writer::{write_cram_with, WriterOptions};
use rust_htslib::bam::{self, Read as _};

#[path = "../../htsjdk-bam/tests/htslib/fields.rs"]
mod fields;
use fields::{htslib_fields, ours_fields};

/// Every disagreement found, with its verdict: `(where it starts, what it contains, verdict)`.
const KNOWN: &[(&str, &str, &str)] = &[(
    "cram 3.",
    "flags: port \"133\", HTSlib \"165\"",
    "Outside the specification: a read flagged 0x20 (mate reversed) whose mate is forward. In a \
     pair the writer attaches, the port, as htsjdk does, sets the mate bits from the mate it \
     decoded and so clears 0x20; HTSlib keeps the flags the record stores.",
)];

struct Memory(HashMap<String, Arc<Vec<u8>>>);

impl ReferenceSource for Memory {
    fn sequence_bases(&mut self, name: &str) -> Option<Arc<Vec<u8>>> {
        self.0.get(name).cloned()
    }
}

fn scratch(name: &str, bytes: &[u8]) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("htslib-cross-check-cram");
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join(name);
    std::fs::write(&path, bytes).unwrap();
    path
}

/// A deterministic contig: a linear congruential walk over ACGT.
fn contig(length: usize, seed: u64) -> Vec<u8> {
    let mut x = seed;
    (0..length)
        .map(|_| {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            b"ACGT"[(x >> 33) as usize % 4]
        })
        .collect()
}

const CONTIGS: [(&str, usize); 2] = [("chr1", 40_000), ("chr2", 12_000)];

/// The header, the reference in memory, and the same reference as FASTA with its `.fai`.
fn reference() -> (SamHeader, Memory, PathBuf) {
    let mut header = SamHeader::new();
    header.set_sort_order("coordinate");
    let (mut map, mut fasta, mut fai) = (HashMap::new(), Vec::new(), String::new());
    for (i, (name, length)) in CONTIGS.iter().enumerate() {
        header
            .sequences
            .push(SequenceRecord::new(name, *length as i32));
        let bases = contig(*length, i as u64 + 7);
        fasta.extend_from_slice(format!(">{name}\n").as_bytes());
        fai.push_str(&format!("{name}\t{length}\t{}\t60\t61\n", fasta.len()));
        for line in bases.chunks(60) {
            fasta.extend_from_slice(line);
            fasta.push(b'\n');
        }
        map.insert(name.to_string(), Arc::new(bases));
    }
    for id in ["rg1", "rg2"] {
        let mut group = ReadGroup::new(id);
        group.attributes.set("SM", "sample");
        header.read_groups.push(group);
    }
    let path = scratch("reference.fa", &fasta);
    scratch("reference.fa.fai", fai.as_bytes());
    (header, Memory(map), path)
}

fn record(name: String, reference: i32, start: i32, cigar: &str, bases: Vec<u8>) -> BamRecord {
    let mut r = BamRecord {
        read_name: name,
        reference_index: reference,
        alignment_start: start,
        mapping_quality: 37,
        cigar: htsjdk_bam::text_parse::parse_cigar(cigar).unwrap(),
        base_qualities: (0..bases.len()).map(|i| (i % 41) as u8).collect(),
        read_bases: bases,
        ..BamRecord::default()
    };
    r.tags
        .insert(Tag::new(b"RG"), TagValue::Str("rg1".to_string()));
    r
}

/// Every shape the writer stores differently, `count` times over.
fn records(source: &mut Memory, count: usize) -> Vec<BamRecord> {
    let chr1 = source.sequence_bases("chr1").unwrap();
    let chr2 = source.sequence_bases("chr2").unwrap();
    let at =
        |c: &[u8], start: i32, n: usize| c[start as usize - 1..start as usize - 1 + n].to_vec();
    let mut out = Vec::new();
    for i in 0..count {
        let start = 1 + (i * 3) as i32 % 39_000;
        let mut bases = at(&chr1, start, 60);
        let cigar = match i % 8 {
            0 => "60M",
            1 => {
                bases[10] = if bases[10] == b'A' { b'C' } else { b'A' };
                bases[20] = b'N';
                bases[30] = b'R';
                "60M"
            }
            2 => "5S50M5S",
            3 => {
                bases.truncate(57);
                "20M3D20M3I14M"
            }
            4 => "30M100N30M",
            5 => "4H60M6H",
            6 => {
                bases.truncate(59);
                "1S28M2P30M"
            }
            _ => "10M1I10M1D39M",
        };
        let mut r = record(format!("read{i:06}"), 0, start, cigar, bases);
        r.flags = [0, 0x10, 0x100, 0x200, 0x400, 0x800, 0x10 | 0x400, 0][i % 8];
        if i % 9 == 0 {
            r.base_qualities.clear();
        }
        if i % 3 == 0 {
            r.tags.insert(Tag::new(b"XK"), TagValue::Char(b'q'));
            r.tags.insert(Tag::new(b"Xc"), TagValue::Int(-100));
            r.tags.insert(Tag::new(b"XC"), TagValue::Int(200));
            r.tags.insert(Tag::new(b"Xs"), TagValue::Int(-30_000));
            r.tags.insert(Tag::new(b"XS"), TagValue::Int(60_000));
            r.tags
                .insert(Tag::new(b"Xi"), TagValue::Int(-2_000_000_000));
            r.tags.insert(Tag::new(b"XI"), TagValue::Int(4_000_000_000));
            r.tags
                .insert(Tag::new(b"XF"), TagValue::Float(i as f32 / 3.0));
            r.tags
                .insert(Tag::new(b"XZ"), TagValue::Str(format!("value {i}")));
        }
        if i % 5 == 0 {
            let small: Vec<i8> = vec![1, -2, 127, -128];
            r.tags.insert(
                Tag::new(b"Bc"),
                TagValue::ByteArray {
                    values: small.clone(),
                    unsigned: false,
                },
            );
            r.tags.insert(
                Tag::new(b"BC"),
                TagValue::ByteArray {
                    values: small,
                    unsigned: true,
                },
            );
            r.tags.insert(
                Tag::new(b"Bs"),
                TagValue::ShortArray {
                    values: vec![-32_768, 32_767],
                    unsigned: false,
                },
            );
            r.tags.insert(
                Tag::new(b"BS"),
                TagValue::ShortArray {
                    values: vec![-1, 1],
                    unsigned: true,
                },
            );
            r.tags.insert(
                Tag::new(b"Bi"),
                TagValue::IntArray {
                    values: vec![i32::MIN, i32::MAX],
                    unsigned: false,
                },
            );
            r.tags.insert(
                Tag::new(b"BI"),
                TagValue::IntArray {
                    values: vec![-1, 7],
                    unsigned: true,
                },
            );
            r.tags.insert(
                Tag::new(b"Bf"),
                TagValue::FloatArray(vec![0.5, -1.25, f32::MIN_POSITIVE]),
            );
            r.tags.insert(
                Tag::new(b"Be"),
                TagValue::ByteArray {
                    values: vec![],
                    unsigned: false,
                },
            );
        }
        if i % 7 == 0 {
            // The tags htsjdk's trial compresses with bzip2 when that is smallest.
            r.tags.insert(
                Tag::new(b"SA"),
                TagValue::Str(format!("chr2,{},+,30M30S,60,{};", 100 + i % 50, i % 4)),
            );
            r.tags.insert(
                Tag::new(b"XA"),
                TagValue::Str(format!(
                    "chr1,-{},60M,{};chr2,+{},60M,1;",
                    start + 7,
                    i % 3,
                    i
                )),
            );
        }
        if i % 13 == 0 {
            // A wrong NM is kept verbatim.
            r.tags.insert(Tag::new(b"NM"), TagValue::Int(99));
        }
        out.push(r);
    }
    for i in 0..60i32 {
        let start = 100 + i * 150;
        let mate = start + 120;
        let mut first = record(format!("pair{i}"), 1, start, "50M", at(&chr2, start, 50));
        let mut second = record(format!("pair{i}"), 1, mate, "50M", at(&chr2, mate, 50));
        first.flags = 0x1 | 0x2 | 0x20 | 0x40;
        second.flags = 0x1 | 0x2 | 0x10 | 0x80;
        (first.mate_reference_index, first.mate_alignment_start) = (1, mate);
        (second.mate_reference_index, second.mate_alignment_start) = (1, start);
        (first.inferred_insert_size, second.inferred_insert_size) = (170, -170);
        match i % 4 {
            // Mate unmapped, placed at its mate; its 0x20 contradicts the mate, on purpose.
            1 => {
                second.flags = 0x1 | 0x4 | 0x80 | 0x20;
                second.cigar = Default::default();
                second.alignment_start = start;
                second.mapping_quality = 0;
                (first.flags, first.mate_alignment_start) = (0x1 | 0x8 | 0x40, start);
                (second.mate_alignment_start, first.inferred_insert_size) = (start, 0);
                second.inferred_insert_size = 0;
            }
            // Mate on the other reference: a detached pair.
            2 => {
                let other = 1 + i * 20;
                second.reference_index = 0;
                second.alignment_start = other;
                second.read_bases = at(&chr1, other, 50);
                (first.mate_reference_index, first.mate_alignment_start) = (0, other);
                (first.inferred_insert_size, second.inferred_insert_size) = (0, 0);
                first.flags = 0x1 | 0x20 | 0x40;
                second.flags = 0x1 | 0x10 | 0x80;
            }
            _ => {}
        }
        out.push(first);
        out.push(second);
    }
    out.sort_by_key(|r| (r.reference_index, r.alignment_start));
    for i in 0..20 {
        let mut r = record(format!("unmapped{i}"), -1, 0, "*", contig(40 + i, i as u64));
        r.cigar = Default::default();
        (r.flags, r.mapping_quality) = (0x4, 0);
        if i % 2 == 0 {
            r.base_qualities.clear();
        }
        r.tags
            .insert(Tag::new(b"RG"), TagValue::Str("rg2".to_string()));
        out.push(r);
    }
    out
}

/// The tags of one record, in name order, a regenerated `NM` without its width. htsjdk's record
/// keeps its tags sorted by the packed name (`SAMBinaryTagAndValue.insert`), the port with it,
/// where HTSlib keeps the file's TL order; and each reader picks its own width for the `NM` it
/// regenerates. Neither carries meaning.
fn in_name_order(tags: &str) -> String {
    let mut out: Vec<String> = Vec::new();
    for word in tags.split(' ').filter(|w| !w.is_empty()) {
        let b = word.as_bytes();
        match b.len() > 5 && b[2] == b':' && b[4] == b':' || out.is_empty() {
            true => out.push(word.to_string()),
            // A space inside a `B` array's list.
            false => *out.last_mut().unwrap() += &format!(" {word}"),
        }
    }
    for tag in &mut out {
        if let Some(value) = tag.strip_prefix("NM:").and_then(|t| t.get(2..)) {
            *tag = format!("NM:i:{value}");
        }
    }
    out.sort();
    out.join(" ")
}

#[derive(Default)]
struct Report {
    read: BTreeMap<&'static str, usize>,
    disagreements: Vec<String>,
}

/// HTSlib reads the CRAM at `path` against `fasta`; its records are compared with the port's.
fn compare(
    at: &str,
    path: &Path,
    fasta: &Path,
    cram: &[u8],
    source: &mut Memory,
    report: &mut Report,
) {
    let mut differ = |what: String| report.disagreements.push(format!("{at}: {what}"));
    let mut port = CramReader::new(cram).expect("the port reads its own CRAM");
    let ours = port.read_all(source).expect("the port reads its own CRAM");
    let mut reader = match bam::Reader::from_path(path) {
        Ok(r) => r,
        Err(e) => return differ(format!("HTSlib refuses the file: {e}")),
    };
    reader.set_reference(fasta).unwrap();
    let their_text = String::from_utf8_lossy(reader.header().as_bytes()).into_owned();
    if their_text != port.header_text {
        differ(format!(
            "header text: port {:?}, HTSlib {their_text:?}",
            port.header_text
        ));
    }
    let mut theirs = Vec::new();
    for result in reader.records() {
        match result {
            Ok(r) => theirs.push(r),
            Err(e) => return differ(format!("HTSlib refuses record {}: {e}", theirs.len())),
        }
    }
    if theirs.len() != ours.len() {
        differ(format!(
            "{} records, HTSlib reads {}",
            ours.len(),
            theirs.len()
        ));
    }
    for (n, (o, t)) in ours.iter().zip(&theirs).enumerate() {
        for ((field, a), (_, b)) in ours_fields(o).into_iter().zip(htslib_fields(t)) {
            let (a, b) = match field {
                "tags" => (in_name_order(&a), in_name_order(&b)),
                _ => (a, b),
            };
            if a != b {
                differ(format!(
                    "record {n} ({}) {field}: port {a:?}, HTSlib {b:?}",
                    o.read_name
                ));
            }
        }
    }
    *report.read.entry("cram").or_default() += 1;
    *report.read.entry("cram records").or_default() += theirs.len();
}

#[test]
fn htslib_reads_what_htsjdk_rs_writes() {
    let (header, mut source, fasta) = reference();
    let written = records(&mut source, 6_000);
    let mut report = Report::default();
    for minor in [1u8, 0] {
        let options = WriterOptions {
            minor_version: minor,
            ..WriterOptions::default()
        };
        let (cram, _) = write_cram_with(
            &header,
            &written,
            "file:///x.cram",
            &mut source,
            options,
            false,
        )
        .expect("the port writes the CRAM");
        assert_eq!(&cram[..6], &[b'C', b'R', b'A', b'M', 3, minor]);
        let path = scratch(&format!("cram3{minor}.cram"), &cram);
        compare(
            &format!("cram 3.{minor}"),
            &path,
            &fasta,
            &cram,
            &mut source,
            &mut report,
        );
    }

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
    for d in unknown.iter().take(300) {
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
