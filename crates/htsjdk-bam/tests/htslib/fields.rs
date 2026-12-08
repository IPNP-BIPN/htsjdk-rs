//! One BAM record as the port and as HTSlib state it, field by field and typed: the tag's type
//! letter as well as its value, floats by their bits. Shared by the HTSlib cross-checks of
//! `htsjdk-bam` and `htsjdk-cram` (decision 0054).

use htsjdk_bam::record::BamRecord;
use htsjdk_bam::tag::{integer_type, TagValue};
use rust_htslib::bam::{self, record::Aux};

/// A tag as `type:value`, the type letter being the one on disk.
fn ours_tag(value: &TagValue) -> String {
    let ints = |sub: char, v: Vec<i64>| format!("B:{sub}:{v:?}");
    match value {
        TagValue::Char(c) => format!("A:{}", *c as char),
        TagValue::Int(i) => match integer_type(*i) {
            Ok(t) => format!("{}:{i}", t as char),
            Err(e) => format!("unwritable:{e:?}"),
        },
        TagValue::Float(f) => format!("f:{:#010x}", f.to_bits()),
        TagValue::Str(s) => format!("Z:{s}"),
        TagValue::ByteArray { values, unsigned } => match unsigned {
            true => ints('C', values.iter().map(|&v| v as u8 as i64).collect()),
            false => ints('c', values.iter().map(|&v| v as i64).collect()),
        },
        TagValue::ShortArray { values, unsigned } => match unsigned {
            true => ints('S', values.iter().map(|&v| v as u16 as i64).collect()),
            false => ints('s', values.iter().map(|&v| v as i64).collect()),
        },
        TagValue::IntArray { values, unsigned } => match unsigned {
            true => ints('I', values.iter().map(|&v| v as u32 as i64).collect()),
            false => ints('i', values.iter().map(|&v| v as i64).collect()),
        },
        TagValue::FloatArray(values) => format!(
            "B:f:{:?}",
            values.iter().map(|f| f.to_bits()).collect::<Vec<_>>()
        ),
    }
}

fn htslib_tag(value: &Aux) -> String {
    let ints = |sub: char, v: Vec<i64>| format!("B:{sub}:{v:?}");
    match value {
        Aux::Char(c) => format!("A:{}", *c as char),
        Aux::I8(v) => format!("c:{v}"),
        Aux::U8(v) => format!("C:{v}"),
        Aux::I16(v) => format!("s:{v}"),
        Aux::U16(v) => format!("S:{v}"),
        Aux::I32(v) => format!("i:{v}"),
        Aux::U32(v) => format!("I:{v}"),
        Aux::Float(f) => format!("f:{:#010x}", f.to_bits()),
        Aux::Double(d) => format!("d:{d}"),
        Aux::String(s) => format!("Z:{s}"),
        Aux::HexByteArray(s) => format!("H:{s}"),
        Aux::ArrayI8(a) => ints('c', a.iter().map(i64::from).collect()),
        Aux::ArrayU8(a) => ints('C', a.iter().map(i64::from).collect()),
        Aux::ArrayI16(a) => ints('s', a.iter().map(i64::from).collect()),
        Aux::ArrayU16(a) => ints('S', a.iter().map(i64::from).collect()),
        Aux::ArrayI32(a) => ints('i', a.iter().map(i64::from).collect()),
        Aux::ArrayU32(a) => ints('I', a.iter().map(i64::from).collect()),
        Aux::ArrayFloat(a) => format!("B:f:{:?}", a.iter().map(f32::to_bits).collect::<Vec<_>>()),
    }
}

/// Absent qualities: the port keeps none, the format stores `0xFF` for each base.
fn qualities(q: &[u8]) -> String {
    if !q.is_empty() && q.iter().all(|&b| b == 0xFF) {
        "*".to_string()
    } else {
        format!("{q:?}")
    }
}

pub fn ours_fields(r: &BamRecord) -> Vec<(&'static str, String)> {
    let cigar: String = r
        .cigar
        .elements
        .iter()
        .map(|e| format!("{}{}", e.length, e.op.to_char() as char))
        .collect();
    let tags: Vec<String> = r
        .tags
        .iter()
        .map(|(t, v)| format!("{t}:{}", ours_tag(v)))
        .collect();
    vec![
        ("name", r.read_name.clone()),
        ("flags", r.flags.to_string()),
        ("reference", r.reference_index.to_string()),
        ("start", r.alignment_start.to_string()),
        ("mapq", r.mapping_quality.to_string()),
        ("cigar", cigar),
        ("mate reference", r.mate_reference_index.to_string()),
        ("mate start", r.mate_alignment_start.to_string()),
        ("tlen", r.inferred_insert_size.to_string()),
        ("bases", String::from_utf8_lossy(&r.read_bases).into_owned()),
        (
            "qualities",
            match r.base_qualities.is_empty() && !r.read_bases.is_empty() {
                true => "*".to_string(),
                false => qualities(&r.base_qualities),
            },
        ),
        ("tags", tags.join(" ")),
    ]
}

pub fn htslib_fields(r: &bam::Record) -> Vec<(&'static str, String)> {
    let tags: Vec<String> = r
        .aux_iter()
        .map(|item| match item {
            Ok((t, v)) => format!("{}:{}", String::from_utf8_lossy(t), htslib_tag(&v)),
            Err(e) => format!("unreadable:{e}"),
        })
        .collect();
    vec![
        ("name", String::from_utf8_lossy(r.qname()).into_owned()),
        ("flags", r.flags().to_string()),
        ("reference", r.tid().to_string()),
        ("start", (r.pos() + 1).to_string()),
        ("mapq", r.mapq().to_string()),
        ("cigar", r.cigar().to_string()),
        ("mate reference", r.mtid().to_string()),
        ("mate start", (r.mpos() + 1).to_string()),
        ("tlen", r.insert_size().to_string()),
        (
            "bases",
            String::from_utf8_lossy(&r.seq().as_bytes()).into_owned(),
        ),
        ("qualities", qualities(r.qual())),
        ("tags", tags.join(" ")),
    ]
}
