//! HTSlib reads the VCF, BGZF VCF, tabix index and BCF this crate writes (decision 0054).
//!
//! The reader is HTSlib 1.19.1, the C library bcftools is built on, through `rust-htslib` 1.0.2.
//! It shares no code with htsjdk, with noodles or with this port, and is a dev-dependency only.
//!
//! The cases are every VCF this crate's goldens carry, as text, as hex or BGZF-compressed, and the
//! BGZF VCFs of `htsjdk-tribble`'s `tabix-query` golden. Each is read by the port and written again
//! by each of its writers: `write_vcf`, `VcfGzWriter` with the `.tbi` it builds on the fly, and
//! `Bcf2Writer`. HTSlib reads every one, and also the golden bytes themselves, which the suites
//! hold the port to. Its reading is compared with the port's field by field: CHROM, POS, the
//! end, ID, the alleles, QUAL as `f32` bits, FILTER, every INFO key and value, the samples, and
//! every FORMAT value of every sample, GT as allele indices and phasing. A value is compared after
//! flattening it on commas, and a float by its `f32` bits: htsjdk splits an INFO value on `,`
//! whatever its `Number` and keeps an unknown FORMAT value as one string, where HTSlib types both.
//! The header's declared IDs are compared too, because HTSlib repairs a header it reads (it defines
//! an undeclared tag rather than refusing it) and a repair read as agreement would hide one.
//!
//! A `.tbi` is loaded by HTSlib's tabix reader and queried: each record over its own span.
//!
//! Every disagreement is in [`KNOWN`] with its verdict. One nobody has judged fails the test, and so
//! does a judged one that no longer occurs (decision 0054).

use std::collections::{BTreeMap, BTreeSet};
use std::io::Read as _;
use std::path::{Path, PathBuf};

use htsjdk_bgzf::BgzfWriter;
use htsjdk_vcf::bcf2::codec::read_bcf;
use htsjdk_vcf::bcf2::writer::{Bcf2Writer, Origin};
use htsjdk_vcf::gz_writer::VcfGzWriter;
use htsjdk_vcf::header::{HeaderLine, VcfHeader};
use htsjdk_vcf::reader::{read_vcf, VcfFile};
use htsjdk_vcf::variant::{Value, VariantContext, NO_LOG10_PERROR};
use htsjdk_vcf::vcf_file::write_vcf;
use rust_htslib::bcf::{self, header::HeaderRecord, header::Id, header::TagType, Read as _};
use rust_htslib::tbx::{self, Read as _};

/// Every disagreement found, with its verdict: `(where it starts, what it contains, verdict)`.
const KNOWN: &[(&str, &str, &str)] = &[
    (
        "bcf: ",
        "HTSlib refuses the header",
        "Version. htsjdk 5.0.0, and the port with it, writes BCF 2.1; HTSlib reads 2.2 only \
         (\"only BCFv2.2 is supported\"). htsjdk master writes 2.2 by default \
         (samtools/htsjdk#628).",
    ),
    (
        "bcf as 2.2: ",
        "None]\"",
        "Experiment only. BCF 2.1 pads a short or missing vector with the missing value, 2.2 \
         with the vector end, so HTSlib reads the padding as values.",
    ),
    (
        "bcf as 2.2: ",
        "-1073741825",
        "Experiment only. The same 2.1 padding in GT: an int8 0x80 after the last allele, \
         where 2.2 puts the vector end.",
    ),
    (
        "bcf as 2.2: ",
        "Some(\\\"\\\"), Some(",
        "Experiment only. htsjdk's BCF 2.1 writes a list of strings with a leading comma; 2.2 \
         dropped it, so HTSlib reads an empty first string.",
    ),
    (
        "bcf as 2.2: ",
        "Some(\\\",",
        "Experiment only. The same leading comma in a FORMAT list of strings.",
    ),
    (
        "bcf as 2.2: ",
        "unreadable None",
        "Experiment only. The port writes a missing INFO value as a typed vector of length 0; \
         HTSlib lists the key and returns no value. Matters if the port ever writes 2.2.",
    ),
    (
        "bcf as 2.2: ",
        "HTSlib \"[Some(\\\"\\\")]\"",
        "Experiment only. The same length-0 vector for a missing INFO string: HTSlib reads \"\".",
    ),
    (
        "bcf as 2.2: ",
        "INFO BIG",
        "Experiment only. -2147483647 is the BCF int32 vector end, so HTSlib reads no value: the \
         reserved range below.",
    ),
    (
        "vcf",
        "INFO BIG: port \"[\\\"-2147483647\\\"]\", HTSlib \"[None]\"",
        "HTSlib stricter on purpose. The VCF specification reserves -2^31..-2^31+7 for BCF's \
         missing and end values; HTSlib reads -2147483647 as missing with a warning, htsjdk keeps \
         it.",
    ),
    (
        "vcf",
        "INFO DP: port \"[\\\"1.5\\\"]\", HTSlib \"[Some(\\\"1\\\")]\"",
        "Outside the specification: a Float in an Integer INFO field. HTSlib keeps the integer \
         prefix 1, htsjdk keeps the text and fails only when asked for an int.",
    ),
    (
        "vcf",
        "INFO DB: port",
        "Outside the specification: a Flag given a value (DB=1, DB=false). Both readers keep the \
         flag; htsjdk also keeps the value, so its getAttributeAsBoolean reads DB=false as false.",
    ),
    (
        "vcf",
        "INFO H2: port",
        "Outside the specification: the same Flag with a value (H2=true).",
    ),
    (
        "vcf",
        " AD: port \"[\\\".\\\"]\", HTSlib \"[",
        "htsjdk defect, kept by the port for conformance: AbstractVCFCodec.decodeInts drops a \
         whole AD with one missing element (5,.,7 becomes no AD); HTSlib keeps 5 and 7. Known \
         upstream: samtools/htsjdk#1385.",
    ),
    (
        "vcf",
        "header IDs: HTSlib adds",
        "HTSlib looser on purpose: it defines a contig, INFO, FORMAT or FILTER ID a record uses \
         and the header does not declare, with a warning; htsjdk leaves the header as it is.",
    ),
    (
        "vcf: ",
        "the port refuses it",
        "Outside the specification: sample columns under a header that names no sample. htsjdk \
         refuses the line, HTSlib reads it.",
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

fn unhex(hex: &str) -> Vec<u8> {
    (0..hex.len() / 2)
        .map(|i| u8::from_str_radix(&hex[2 * i..2 * i + 2], 16).unwrap())
        .collect()
}

/// The goldens' escaping of a text inside one TSV field.
fn unescape(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut chars = text.chars();
    while let Some(c) = chars.next() {
        if c != '\\' {
            out.push(c);
            continue;
        }
        match chars.next() {
            Some('n') => out.push('\n'),
            Some('t') => out.push('\t'),
            Some('r') => out.push('\r'),
            Some('\\') => out.push('\\'),
            Some(other) => {
                out.push('\\');
                out.push(other);
            }
            None => out.push('\\'),
        }
    }
    out
}

/// A scratch file HTSlib can open: it reads paths, not slices.
fn scratch(name: &str, bytes: &[u8]) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("htslib-cross-check-vcf");
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join(name);
    std::fs::write(&path, bytes).unwrap();
    path
}

enum Found {
    Text(String),
    /// A BGZF VCF, and the `.tbi` the golden carries for it, when it does.
    Gz(Vec<u8>, Option<Vec<u8>>),
}

/// Every VCF the goldens carry, named by where it was found.
fn goldens() -> Vec<(String, Found)> {
    const VCF_HEX: &str = "232366696c65666f726d61743d564346";
    let crates = Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
    let mut files: Vec<PathBuf> = std::fs::read_dir(crates.join("htsjdk-vcf/tests/data"))
        .unwrap()
        .map(|e| e.unwrap().path())
        .collect();
    files.push(crates.join("htsjdk-tribble/tests/data/tabix_query.txt.gz"));
    files.retain(|f| f.to_string_lossy().ends_with(".txt.gz"));
    files.sort();
    let mut out: Vec<(String, Found)> = Vec::new();
    for file in files {
        let name = file.file_name().unwrap().to_string_lossy().into_owned();
        let mut text = String::new();
        flate2::read::GzDecoder::new(std::fs::File::open(&file).unwrap())
            .read_to_string(&mut text)
            .unwrap();
        for (n, line) in text.lines().enumerate() {
            if line.starts_with('#') {
                continue;
            }
            for (f, field) in line.split('\t').enumerate() {
                let at = format!("{name}:{}:{}", n + 1, f + 1);
                if field.starts_with("##fileformat=VCF") {
                    out.push((at, Found::Text(unescape(field))));
                } else if field.starts_with(VCF_HEX) {
                    let bytes = unhex(field);
                    out.push((
                        at,
                        Found::Text(String::from_utf8_lossy(&bytes).into_owned()),
                    ));
                } else if field.starts_with("1f8b0804") {
                    let bytes = unhex(field);
                    let Ok(inflated) = htsjdk_bgzf::read::decompress_all(&bytes) else {
                        continue;
                    };
                    if inflated.starts_with(b"##fileformat=VCF") {
                        out.push((at, Found::Gz(bytes, None)));
                    } else if inflated.starts_with(b"TBI\x01") {
                        // A `.tbi` follows the BGZF VCF it indexes in every golden carrying both.
                        if let Some((_, Found::Gz(_, tbi @ None))) = out.last_mut() {
                            *tbi = Some(bytes);
                        }
                    }
                }
            }
        }
    }
    out
}

// ---------------------------------------------------------------------------------------------
// A record, as each reader states it

fn ours_strings(value: &Value) -> Vec<String> {
    match value {
        Value::Missing => vec![".".to_string()],
        Value::Int(i) => vec![i.to_string()],
        Value::Double(d) => vec![d.to_string()],
        Value::Bool(_) => Vec::new(),
        Value::Str(s) => vec![s.clone()],
        Value::List(items) => items.iter().flat_map(ours_strings).collect(),
    }
}

/// Both sides flattened on commas; a missing value is `.`; a float compares by its `f32` bits.
fn same_values(ours: &[String], theirs: &[Option<String>], floats: bool) -> bool {
    let ours: Vec<&str> = ours.iter().flat_map(|s| s.split(',')).collect();
    let theirs: Vec<Option<&str>> = theirs
        .iter()
        .flat_map(|s| match s {
            None => vec![None],
            Some(s) => s.split(',').map(Some).collect(),
        })
        .collect();
    ours.len() == theirs.len()
        && ours.iter().zip(&theirs).all(|(a, b)| match b {
            None => *a == ".",
            Some(b) if floats => {
                let (x, y) = (a.parse::<f32>(), b.parse::<f32>());
                match (x, y) {
                    (Ok(x), Ok(y)) => x.to_bits() == y.to_bits() || (x.is_nan() && y.is_nan()),
                    _ => a == b,
                }
            }
            // `01` and `1` are one Integer: htsjdk keeps the text, HTSlib the value.
            Some(b) => {
                a == b || matches!((a.parse::<i64>(), b.parse::<i64>()), (Ok(x), Ok(y)) if x == y)
            }
        })
}

const INT_MISSING: i32 = i32::MIN;
const INT_END: i32 = i32::MIN + 1;
const FLOAT_MISSING: u32 = 0x7F80_0001;
const FLOAT_END: u32 = 0x7F80_0002;

fn htslib_ints(values: &[i32]) -> Vec<Option<String>> {
    values
        .iter()
        .filter(|&&v| v != INT_END)
        .map(|&v| (v != INT_MISSING).then(|| v.to_string()))
        .collect()
}

fn htslib_floats(values: &[f32]) -> Vec<Option<String>> {
    values
        .iter()
        .filter(|v| v.to_bits() != FLOAT_END)
        .map(|v| (v.to_bits() != FLOAT_MISSING).then(|| v.to_string()))
        .collect()
}

/// HTSlib's GT, one sample: allele indices and the separators before each.
fn htslib_gt(values: &[i32]) -> String {
    let mut out = String::new();
    for (i, &v) in values.iter().filter(|&&v| v != INT_END).enumerate() {
        if i > 0 {
            out.push(if v & 1 == 1 { '|' } else { '/' });
        }
        match (v >> 1) - 1 {
            -1 => out.push('.'),
            a => out.push_str(&a.to_string()),
        }
    }
    out
}

fn ours_gt(vc: &VariantContext, g: &htsjdk_vcf::variant::Genotype) -> String {
    let indices: Vec<String> = g
        .alleles
        .iter()
        .map(|a| {
            if a.is_no_call() {
                ".".to_string()
            } else {
                vc.alleles
                    .iter()
                    .position(|b| b == a || b.equals_ignore_ref(a))
                    .map_or("?".to_string(), |i| i.to_string())
            }
        })
        .collect();
    indices.join(if g.phased { "|" } else { "/" })
}

/// The port's FORMAT value of one sample, as strings, or `None` when the port has none.
fn ours_format(g: &htsjdk_vcf::variant::Genotype, key: &str) -> Option<Vec<String>> {
    let ints = |v: &Option<Vec<i32>>| v.as_ref().map(|v| v.iter().map(i32::to_string).collect());
    match key {
        "GQ" => g.gq.map(|v| vec![v.to_string()]),
        "DP" => g.dp.map(|v| vec![v.to_string()]),
        "AD" => ints(&g.ad),
        "PL" => ints(&g.pl),
        "FT" => g.filters.clone().map(|f| vec![f]),
        other => g
            .extended
            .iter()
            .find(|(k, _)| k == other)
            .map(|(_, v)| ours_strings(v)),
    }
}

fn htslib_keys(header: &bcf::header::HeaderView, ids: impl Iterator<Item = i32>) -> Vec<String> {
    ids.map(|id| String::from_utf8_lossy(&header.id_to_name(Id(id as u32))).into_owned())
        .collect()
}

fn compare_record(
    vc: &VariantContext,
    samples: &[String],
    t: &mut bcf::Record,
) -> Vec<(String, String, String)> {
    let mut out = Vec::new();
    let mut push = |field: &str, a: String, b: String| {
        if a != b {
            out.push((field.to_string(), a, b));
        }
    };
    t.unpack();
    let header = t.header().clone();
    let chrom = t
        .rid()
        .and_then(|rid| header.rid2name(rid).ok())
        .map_or("?".to_string(), |n| String::from_utf8_lossy(n).into_owned());
    push("chrom", vc.contig.clone(), chrom);
    push("pos", vc.start.to_string(), (t.pos() + 1).to_string());
    push("end", vc.stop.to_string(), t.end().to_string());
    push(
        "id",
        vc.id.clone(),
        String::from_utf8_lossy(&t.id()).into_owned(),
    );
    let alleles: Vec<String> = vc.alleles.iter().map(|a| a.display_string()).collect();
    let theirs: Vec<String> = t
        .alleles()
        .iter()
        .map(|a| String::from_utf8_lossy(a).into_owned())
        .collect();
    push("alleles", alleles.join(","), theirs.join(","));
    let ours_qual = (vc.log10_p_error != NO_LOG10_PERROR)
        .then(|| format!("{:#010x}", ((-10.0 * vc.log10_p_error) as f32).to_bits()));
    let theirs_qual =
        (t.qual().to_bits() != FLOAT_MISSING).then(|| format!("{:#010x}", t.qual().to_bits()));
    push("qual", format!("{ours_qual:?}"), format!("{theirs_qual:?}"));
    let ours_filters = match &vc.filters {
        None => String::new(),
        Some(f) if f.is_empty() => "PASS".to_string(),
        Some(f) => f.join(";"),
    };
    let theirs_filters: Vec<String> = t
        .filters()
        .map(|id| String::from_utf8_lossy(&header.id_to_name(id)).into_owned())
        .collect();
    push("filter", ours_filters, theirs_filters.join(";"));

    // INFO, every key both ways.
    let inner = t.inner();
    let info_ids: Vec<i32> = (0..inner.n_info() as usize)
        .map(|i| unsafe { (*inner.d.info.add(i)).key })
        .collect();
    let theirs_info = htslib_keys(&header, info_ids.into_iter());
    let ours_keys: BTreeSet<&str> = vc.attributes.iter().map(|(k, _)| k.as_str()).collect();
    let their_keys: BTreeSet<&str> = theirs_info.iter().map(String::as_str).collect();
    push(
        "info keys",
        format!("{ours_keys:?}"),
        format!("{their_keys:?}"),
    );
    for (key, value) in &vc.attributes {
        if !their_keys.contains(key.as_str()) {
            continue;
        }
        let ours = ours_strings(value);
        let (theirs, floats) = match header.info_type(key.as_bytes()).map(|t| t.0) {
            Ok(TagType::Flag) => (Vec::new(), false),
            Ok(TagType::Integer) => match t.info(key.as_bytes()).integer() {
                Ok(Some(v)) => (htslib_ints(&v), false),
                other => (vec![Some(format!("unreadable {:?}", other.err()))], false),
            },
            Ok(TagType::Float) => match t.info(key.as_bytes()).float() {
                Ok(Some(v)) => (htslib_floats(&v), true),
                other => (vec![Some(format!("unreadable {:?}", other.err()))], false),
            },
            Ok(TagType::String) => match t.info(key.as_bytes()).string() {
                Ok(Some(v)) => (
                    v.iter()
                        .map(|s| Some(String::from_utf8_lossy(s).into_owned()))
                        .collect(),
                    false,
                ),
                other => (vec![Some(format!("unreadable {:?}", other.err()))], false),
            },
            Err(e) => (vec![Some(format!("undeclared: {e}"))], false),
        };
        if !same_values(&ours, &theirs, floats) {
            push(
                &format!("INFO {key}"),
                format!("{ours:?}"),
                format!("{theirs:?}"),
            );
        }
    }

    // The samples, and every FORMAT value of each.
    let genotypes = match vc.genotypes.try_peek() {
        Ok(g) => g.to_vec(),
        Err(e) => {
            push("genotypes", format!("refused: {e:?}"), String::new());
            return out;
        }
    };
    push(
        "samples",
        genotypes.len().to_string(),
        t.sample_count().to_string(),
    );
    let fmt_ids: Vec<i32> = (0..inner.n_fmt() as usize)
        .map(|i| unsafe { (*inner.d.fmt.add(i)).id })
        .collect();
    let keys = htslib_keys(&header, fmt_ids.into_iter());
    for key in &keys {
        let per_sample: Vec<(Vec<Option<String>>, bool)> = if key == "GT" {
            match t.format(b"GT").integer() {
                Ok(v) => v
                    .iter()
                    .map(|s| (vec![Some(htslib_gt(s))], false))
                    .collect(),
                Err(e) => vec![(vec![Some(format!("unreadable {e}"))], false)],
            }
        } else {
            match header.format_type(key.as_bytes()).map(|t| t.0) {
                Ok(TagType::Integer) => match t.format(key.as_bytes()).integer() {
                    Ok(v) => v.iter().map(|s| (htslib_ints(s), false)).collect(),
                    Err(e) => vec![(vec![Some(format!("unreadable {e}"))], false)],
                },
                Ok(TagType::Float) => match t.format(key.as_bytes()).float() {
                    Ok(v) => v.iter().map(|s| (htslib_floats(s), true)).collect(),
                    Err(e) => vec![(vec![Some(format!("unreadable {e}"))], false)],
                },
                Ok(_) => match t.format(key.as_bytes()).string() {
                    Ok(v) => v
                        .iter()
                        .map(|s| {
                            let s = String::from_utf8_lossy(s).into_owned();
                            // A sample with no value for a string field reads as `.`.
                            (vec![(s != "." && !s.is_empty()).then_some(s)], false)
                        })
                        .collect(),
                    Err(e) => vec![(vec![Some(format!("unreadable {e}"))], false)],
                },
                Err(e) => vec![(vec![Some(format!("undeclared: {e}"))], false)],
            }
        };
        for (i, g) in genotypes.iter().enumerate() {
            let name = samples.get(i).map_or("?", String::as_str);
            let Some((theirs, floats)) = per_sample.get(i) else {
                push(&format!("{name} {key}"), "a value".into(), "none".into());
                continue;
            };
            if key == "GT" {
                let theirs = theirs[0].clone().unwrap_or_default();
                push(&format!("{name} GT"), ours_gt(vc, g), theirs);
                continue;
            }
            let ours = ours_format(g, key).unwrap_or_else(|| vec![".".to_string()]);
            // htsjdk holds a genotype's `FT=PASS` as no filter: `GenotypeBuilder.filters` of an
            // empty list is null. The same meaning, in the model htsjdk gives it.
            let pass = [Some("PASS".to_string())];
            let theirs = match key.as_str() {
                "FT" if theirs.as_slice() == pass.as_slice() => &[None][..],
                _ => theirs.as_slice(),
            };
            if !same_values(&ours, theirs, *floats) {
                push(
                    &format!("{name} {key}"),
                    format!("{ours:?}"),
                    format!("{theirs:?}"),
                );
            }
        }
    }
    // A FORMAT value the port holds that HTSlib does not have at all.
    for g in &genotypes {
        let mut ours: Vec<String> = Vec::new();
        if !g.alleles.is_empty() {
            ours.push("GT".into());
        }
        for (key, present) in [
            ("GQ", g.gq.is_some()),
            ("DP", g.dp.is_some()),
            ("AD", g.ad.is_some()),
            ("PL", g.pl.is_some()),
            ("FT", g.filters.is_some()),
        ] {
            if present {
                ours.push(key.into());
            }
        }
        ours.extend(g.extended.iter().map(|(k, _)| k.clone()));
        for key in ours {
            if !keys.contains(&key) {
                push(
                    &format!("{} {key}", g.sample_name),
                    "present".into(),
                    "absent".into(),
                );
            }
        }
    }
    out
}

/// The IDs a header declares, as `KIND:ID`.
fn ours_ids(header: &VcfHeader) -> BTreeSet<String> {
    let id = |fields: &[(String, String)]| {
        fields
            .iter()
            .find(|(k, _)| k == "ID")
            .map(|(_, v)| v.clone())
    };
    header
        .lines
        .iter()
        .filter_map(|line| match line {
            HeaderLine::Compound { key, id, .. } => Some(format!("{key}:{id}")),
            HeaderLine::Filter { id, .. } => Some(format!("FILTER:{id}")),
            HeaderLine::Contig { fields, .. } => id(fields).map(|v| format!("contig:{v}")),
            // A FILTER line as read is kept as the structured line it is.
            HeaderLine::Structured { key, fields }
                if matches!(key.as_str(), "FILTER" | "INFO" | "FORMAT" | "contig") =>
            {
                id(fields).map(|v| format!("{key}:{v}"))
            }
            _ => None,
        })
        .collect()
}

fn htslib_ids(header: &bcf::header::HeaderView) -> BTreeSet<String> {
    header
        .header_records()
        .into_iter()
        .filter_map(|r| {
            let (kind, values) = match &r {
                HeaderRecord::Filter { values, .. } => ("FILTER", values),
                HeaderRecord::Info { values, .. } => ("INFO", values),
                HeaderRecord::Format { values, .. } => ("FORMAT", values),
                HeaderRecord::Contig { values, .. } => ("contig", values),
                _ => return None,
            };
            values.get("ID").map(|id| format!("{kind}:{id}"))
        })
        .collect()
}

/// HTSlib reads `path` (VCF, BGZF VCF or BCF), and it is compared with the port's `file`.
fn compare_file(
    kind: &'static str,
    at: &str,
    path: &Path,
    header: &VcfHeader,
    records: &[VariantContext],
    report: &mut Report,
) {
    let mut reader = match bcf::Reader::from_path(path) {
        Ok(r) => r,
        Err(e) => {
            report.differ(kind, at, format!("HTSlib refuses the file: {e}"));
            return;
        }
    };
    // rust-htslib 1.0.2 returns a reader whose header HTSlib refused to read: `bcf_hdr_read`'s
    // NULL, unchecked. Every later call through it dereferences that NULL.
    if unsafe { reader.header().as_ptr() }.is_null() {
        report.differ(kind, at, "HTSlib refuses the header".to_string());
        return;
    }
    let samples: Vec<String> = reader
        .header()
        .samples()
        .iter()
        .map(|s| String::from_utf8_lossy(s).into_owned())
        .collect();
    if samples != header.samples {
        report.differ(
            kind,
            at,
            format!("samples: port {:?}, HTSlib {samples:?}", header.samples),
        );
    }
    let mut n = 0;
    for result in reader.records() {
        let mut theirs = match result {
            Ok(r) => r,
            Err(e) => {
                report.differ(kind, at, format!("HTSlib refuses record {n}: {e}"));
                return;
            }
        };
        if let Some(vc) = records.get(n) {
            for (field, a, b) in compare_record(vc, &samples, &mut theirs) {
                report.differ(
                    kind,
                    at,
                    format!("record {n} {field}: port {a:?}, HTSlib {b:?}"),
                );
            }
        }
        n += 1;
    }
    if n != records.len() {
        report.differ(
            kind,
            at,
            format!("{} records, HTSlib reads {n}", records.len()),
        );
    }
    // After every record, so a definition HTSlib added on the way is in it.
    let mut ours = ours_ids(header);
    let theirs = htslib_ids(reader.header());
    // HTSlib defines PASS in every header it holds, as the specification's implicit filter.
    if !ours.contains("FILTER:PASS") {
        ours.insert("FILTER:PASS".into());
    }
    if ours != theirs {
        let added: Vec<&String> = theirs.difference(&ours).collect();
        let lost: Vec<&String> = ours.difference(&theirs).collect();
        report.differ(
            kind,
            at,
            format!("header IDs: HTSlib adds {added:?}, lacks {lost:?}"),
        );
    }
    report.count(kind, 1);
    report.count(
        match kind {
            "bcf" | "bcf as 2.2" => "bcf records",
            _ => "vcf records",
        },
        n,
    );
}

/// HTSlib's tabix reader over `gz` and its `tbi`: each record over its own span.
fn check_tbi(at: &str, name: &str, gz: &[u8], tbi: &[u8], file: &VcfFile, report: &mut Report) {
    let path = scratch(&format!("{name}.vcf.gz"), gz);
    scratch(&format!("{name}.vcf.gz.tbi"), tbi);
    let mut reader = match tbx::Reader::from_path(&path) {
        Ok(r) => r,
        Err(e) => {
            report.differ("tbi", at, format!("HTSlib refuses the index: {e}"));
            return;
        }
    };
    report.count("tbi", 1);
    for (n, vc) in file.records.iter().enumerate() {
        let tid = match reader.tid(&vc.contig) {
            Ok(tid) => tid,
            Err(e) => {
                report.differ("tbi query", at, format!("record {n}: {} {e}", vc.contig));
                continue;
            }
        };
        let start = (vc.start - 1).max(0) as u64;
        let end = (vc.stop.max(vc.start)) as u64;
        if let Err(e) = reader.fetch(tid, start, end) {
            report.differ("tbi query", at, format!("record {n}: {e}"));
            continue;
        }
        report.count("tbi queries", 1);
        let wanted = format!("{}\t{}\t", vc.contig, vc.start);
        let found = reader
            .records()
            .filter_map(Result::ok)
            .any(|line| line.starts_with(wanted.as_bytes()));
        if !found {
            report.differ(
                "tbi query",
                at,
                format!(
                    "record {n} is not returned over {}:{start}-{end}",
                    vc.contig
                ),
            );
        }
    }
}

/// One VCF, through every writer this crate has for it.
fn write_and_compare(name: &str, at: &str, file: &VcfFile, report: &mut Report) {
    match write_vcf(&file.header, &file.records) {
        Ok(text) => {
            let path = scratch(&format!("{name}.vcf"), text.as_bytes());
            // HTSlib's reading is held against the port's reading of the same bytes, so a
            // writer that rounds (QUAL to two decimals, as htsjdk does) is not a disagreement.
            let back = read_vcf(&text).expect("the port reads what it wrote");
            compare_file("vcf", at, &path, &back.header, &back.records, report);
        }
        Err(_) => report.count("vcf the port refuses to write", 1),
    }

    // BGZF, indexed on the fly when the records are in an order the index takes.
    let gz = (|| {
        let mut writer =
            VcfGzWriter::indexed(BgzfWriter::new(Vec::new()), &file.header, None).ok()?;
        for vc in &file.records {
            writer.add(vc).ok()?;
        }
        let (bytes, index) = writer.finish().ok()?;
        Some((bytes, index?.write()))
    })();
    match gz {
        Some((bytes, tbi)) => {
            let path = scratch(&format!("{name}.vcf.gz"), &bytes);
            let inflated = htsjdk_bgzf::read::decompress_all(&bytes).expect("the port's BGZF");
            let back = read_vcf(&String::from_utf8_lossy(&inflated)).expect("and its VCF");
            compare_file("vcf.gz", at, &path, &back.header, &back.records, report);
            check_tbi(at, name, &bytes, &tbi, &back, report);
        }
        None => report.count("vcf.gz the port does not index", 1),
    }

    // BCF, as htsjdk writes it, and again with the version byte HTSlib reads.
    let bcf = (|| {
        let mut writer = Bcf2Writer::new(&file.header, false).ok()?;
        let mut out = writer.header_bytes();
        for vc in &file.records {
            out.extend(writer.encode(vc, Origin::VcfCodec).ok()?);
        }
        Some(out)
    })();
    match bcf {
        Some(mut bytes) => {
            let back = read_bcf(&bytes).expect("the port reads the BCF it wrote");
            let path = scratch(&format!("{name}.bcf"), &bytes);
            compare_file("bcf", at, &path, &back.header, &back.records, report);
            // An experiment, not a claim of compatibility: what HTSlib makes of the 2.1 encoding
            // when told it is 2.2, which is how far apart the two versions are on these cases.
            bytes[4] = 2;
            let path = scratch(&format!("{name}.as22.bcf"), &bytes);
            compare_file("bcf as 2.2", at, &path, &back.header, &back.records, report);
        }
        None => report.count("bcf the port refuses to write", 1),
    }
}

#[test]
fn htslib_reads_what_htsjdk_rs_writes() {
    let mut report = Report::default();
    for (i, (at, found)) in goldens().into_iter().enumerate() {
        let (text, golden_path) = match &found {
            Found::Text(text) => (
                text.clone(),
                scratch(&format!("golden{i}.vcf"), text.as_bytes()),
            ),
            Found::Gz(bytes, _) => {
                let inflated = htsjdk_bgzf::read::decompress_all(bytes).unwrap();
                (
                    String::from_utf8_lossy(&inflated).into_owned(),
                    scratch(&format!("golden{i}.vcf.gz"), bytes),
                )
            }
        };
        let file = match read_vcf(&text) {
            Ok(file) => file,
            Err(e) => {
                // The port refuses it, as htsjdk does: HTSlib may read it, and that is a finding.
                let theirs = bcf::Reader::from_path(&golden_path)
                    .map(|mut r| r.records().all(|r| r.is_ok()));
                if matches!(theirs, Ok(true)) {
                    report.differ(
                        "vcf",
                        &at,
                        format!(
                            "the port refuses it ({}), HTSlib reads it",
                            e.error.message()
                        ),
                    );
                } else {
                    report.count("vcf refused by both", 1);
                }
                continue;
            }
        };
        let kind = if matches!(found, Found::Gz(..)) {
            "vcf.gz"
        } else {
            "vcf"
        };
        compare_file(
            kind,
            &format!("{at} as the fixture holds it"),
            &golden_path,
            &file.header,
            &file.records,
            &mut report,
        );
        if let Found::Gz(bytes, Some(tbi)) = &found {
            check_tbi(
                &format!("{at} as the fixture holds it"),
                &format!("golden{i}"),
                bytes,
                tbi,
                &file,
                &mut report,
            );
        }
        write_and_compare(&format!("case{i}"), &at, &file, &mut report);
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
