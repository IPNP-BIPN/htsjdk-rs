//! Reads of public objects only: the Broad's reference bucket, GATK's test data and GIAB. They
//! need the network, so they are `#[ignore]`d in `cargo test` and run by `.github/workflows/remote-io.yml`
//! with `cargo test -p htsjdk-nio -- --ignored`.
//!
//! Each query asserts how much came over the network: a test that passed by downloading the
//! whole file would prove nothing about the index.

use htsjdk_bam::indexed::IndexedBamReader;
use htsjdk_bam::query::QueryInterval;
use htsjdk_bgzf::read::BgzfReader;
use htsjdk_nio::{open, Input};
use htsjdk_vcf::reader::GenotypeParsing;
use htsjdk_vcf::tabix_query::VcfTabixReader;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;

const BAM: &str = "gs://gatk-test-data/wgs_bam/NA12878_24RG_hg38/NA12878_24RG_small.hg38.bam";
const BAI: &str = "gs://gatk-test-data/wgs_bam/NA12878_24RG_hg38/NA12878_24RG_small.hg38.bai";
const KNOWN_INDELS: &str =
    "gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.known_indels.vcf.gz";
const GIAB: &str = "release/NA12878_HG001/latest/GRCh38/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz";

fn counter(input: &Input) -> Arc<AtomicU64> {
    match input {
        Input::Remote(remote) => remote.fetch_counter(),
        Input::Local(_) => panic!("a remote path opened locally"),
    }
}

/// The records of one region through the `.tbi`, and the bytes it took.
fn tabix_region(vcf: &str, chr: &str, start: i32, end: i32) -> (Vec<(String, i64)>, u64, u64) {
    htsjdk_nio::configure(htsjdk_nio::Settings {
        prefetch_bytes: 1 << 20,
        ..Default::default()
    });
    let tbi = htsjdk_nio::read(&format!("{vcf}.tbi")).unwrap();
    let input = open(vcf).unwrap();
    let len = input.len().unwrap();
    let fetched = counter(&input);
    let mut reader =
        VcfTabixReader::new(BgzfReader::new(input), &tbi, GenotypeParsing::default()).unwrap();
    let records: Vec<_> = reader
        .query(chr, start, end)
        .map(|record| {
            let record = record.unwrap();
            (record.contig.clone(), record.start)
        })
        .collect();
    (records, fetched.load(Ordering::Relaxed), len)
}

#[test]
#[ignore = "network"]
fn bam_query_reads_only_the_indexed_blocks() {
    htsjdk_nio::configure(htsjdk_nio::Settings {
        prefetch_bytes: 1 << 20,
        ..Default::default()
    });
    let bai = htsjdk_bam::index::read_bai(&htsjdk_nio::read(BAI).unwrap()).unwrap();
    let input = open(BAM).unwrap();
    let len = input.len().unwrap();
    let fetched = counter(&input);
    let mut reader = IndexedBamReader::new(BgzfReader::new(input), bai).unwrap();
    let chr20 = reader
        .header()
        .binary_sequences
        .iter()
        .position(|(name, _)| name == "chr20")
        .unwrap() as i32;
    let interval = QueryInterval {
        reference_index: chr20,
        start: 10_000_000,
        end: 10_001_000,
    };
    let reads: Vec<_> = reader
        .query_one(interval, false)
        .unwrap()
        .map(|read| read.unwrap())
        .collect();
    assert!(!reads.is_empty());
    assert!(reads
        .iter()
        .all(|read| read.reference_index == chr20 && read.alignment_start <= 10_001_000));
    let fetched = fetched.load(Ordering::Relaxed);
    assert!(fetched < 16 << 20, "{fetched} bytes of {len}");
}

#[test]
#[ignore = "network"]
fn tabix_query_on_gcs() {
    let (records, fetched, len) = tabix_region(KNOWN_INDELS, "chr20", 10_000_000, 10_100_000);
    assert!(!records.is_empty());
    assert!(records
        .iter()
        .all(|(chr, pos)| chr == "chr20" && (10_000_000..=10_100_000).contains(pos)));
    assert!(fetched < len / 10, "{fetched} bytes of {len}");
}

#[test]
#[ignore = "network"]
fn tabix_query_over_https_and_s3_agree() {
    let https = format!("https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/{GIAB}");
    let s3 = format!("s3://giab/{GIAB}");
    let (over_https, fetched, len) = tabix_region(&https, "chr20", 10_000_000, 10_050_000);
    assert!(!over_https.is_empty());
    assert!(fetched < len / 10, "{fetched} bytes of {len}");
    let (over_s3, _, _) = tabix_region(&s3, "chr20", 10_000_000, 10_050_000);
    assert_eq!(over_https, over_s3);
}

#[test]
#[ignore = "network"]
fn a_missing_object_is_not_found() {
    let missing = "gs://gcp-public-data--broad-references/hg38/v0/no-such-file.vcf.gz";
    assert!(!htsjdk_nio::exists(missing).unwrap());
    assert_eq!(
        open(missing).err().unwrap().kind(),
        std::io::ErrorKind::NotFound
    );
}
