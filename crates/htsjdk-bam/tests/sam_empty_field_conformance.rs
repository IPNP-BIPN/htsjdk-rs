//! An empty SAM field, at each stringency, against htsjdk 5.0.0's `SAMLineParser`.
//!
//! 5.0.0 reports "Empty field at position N" through the stringency, so only `STRICT` refuses a
//! line on that alone. At `LENIENT` and `SILENT` the line parses on: an empty number is then
//! fatal, an empty name, CIGAR, SEQ or QUAL is kept, and an empty tag is dropped. The golden is
//! `tools/sam-text-conformance/SamEmptyFieldDump.java` run against the 5.0.0 jars.

use std::collections::BTreeMap;
use std::io::Read;

use htsjdk_bam::text::sam_string;
use htsjdk_bam::text_parse::{parse_line_with, ValidationStringency};

fn golden() -> BTreeMap<String, String> {
    let p =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/sam_empty_field.txt.gz");
    let mut s = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(p).expect("golden"))
        .read_to_string(&mut s)
        .expect("gzip");
    s.lines()
        .filter_map(|l| l.split_once('\t'))
        .map(|(k, v)| (k.to_string(), v.to_string()))
        .collect()
}

/// The port's record holds a reference index and a parsed CIGAR, not the text 5.0.0's
/// `SAMRecord` keeps, so an empty RNAME, RNEXT or CIGAR renders as `*` where 5.0.0 echoes the
/// empty string back. The record is the same one: both resolve the name to no reference and
/// both encode an empty CIGAR as zero operations. Only the SAM text of these three differs.
fn as_the_port_renders(case: &str, java: &str) -> String {
    let mut f: Vec<&str> = java.split('\t').collect();
    match case {
        "rname" => {
            f[2] = "*";
            f[6] = "*";
        }
        "rnext" => f[6] = "*",
        "cigar" => f[5] = "*",
        _ => {}
    }
    f.join("\t")
}

#[test]
fn an_empty_field_is_refused_only_where_5_0_0_refuses_it() {
    let g = golden();
    let names = vec!["chr1".to_string()];
    let resolve = |n: &str| (n == "chr1").then_some(0);
    let mut checked = 0;
    for (key, line) in g.iter().filter(|(k, _)| k.ends_with(".in")) {
        let case = key.trim_end_matches(".in");
        let line = line.replace("\\t", "\t");
        for (label, s) in [
            ("STRICT", ValidationStringency::Strict),
            ("LENIENT", ValidationStringency::Lenient),
            ("SILENT", ValidationStringency::Silent),
        ] {
            let want = &g[&format!("{case}.{label}")];
            let ours = match parse_line_with(&line, resolve, s) {
                Ok(r) => format!("ok\t{}", sam_string(&r, &names)),
                Err(_) => "err\tSAMFormatException".to_string(),
            };
            let want = match want.split_once('\t') {
                Some(("ok", rec)) => format!("ok\t{}", as_the_port_renders(case, rec)),
                _ => want.clone(),
            };
            assert_eq!(ours, want, "{case} at {label}");
            checked += 1;
        }
    }
    assert_eq!(checked, 48, "16 lines at three stringencies");
}
