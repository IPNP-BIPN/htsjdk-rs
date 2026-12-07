//! Writes, against local emulators only: fake-gcs-server for `gs://` and Adobe S3Mock for `s3://`
//! (S3Mock also takes the multipart upload that fake-gcs-server does not). `#[ignore]`d in
//! `cargo test`; `.github/workflows/remote-io.yml` starts both and runs them with
//! `STORAGE_EMULATOR_HOST`, `AWS_ENDPOINT` and dummy AWS credentials set.

use std::io::Read;

fn written(bytes: &[u8], url: &str) -> Vec<u8> {
    let dir = std::env::temp_dir().join(format!("htsjdk-nio-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let local = dir.join(url.rsplit('/').next().unwrap());
    std::fs::write(&local, bytes).unwrap();
    htsjdk_nio::upload(&local, url).unwrap();
    assert!(htsjdk_nio::exists(url).unwrap());
    let back = dir.join("back");
    htsjdk_nio::download(url, &back).unwrap();
    let mut whole = Vec::new();
    htsjdk_nio::open(url)
        .unwrap()
        .read_to_end(&mut whole)
        .unwrap();
    assert_eq!(std::fs::read(&back).unwrap(), whole);
    whole
}

fn pattern(len: usize) -> Vec<u8> {
    (0..len).map(|i| (i % 251) as u8).collect()
}

#[test]
#[ignore = "needs fake-gcs-server at STORAGE_EMULATOR_HOST with bucket `remote-io`"]
fn gcs_write_then_ranged_read() {
    assert!(std::env::var("STORAGE_EMULATOR_HOST").is_ok());
    let bytes = pattern(3 << 20);
    let url = "gs://remote-io/out/reads.bam";
    assert_eq!(written(&bytes, url), bytes);
    let input = htsjdk_nio::open(url).unwrap();
    let mut middle = [0u8; 4];
    input.read_exact_at(&mut middle, 1_000_003).unwrap();
    assert_eq!(&middle[..], &bytes[1_000_003..1_000_007]);
}

#[test]
#[ignore = "needs S3Mock at AWS_ENDPOINT with bucket `remote-io`"]
fn s3_multipart_write() {
    assert!(std::env::var("AWS_ENDPOINT").is_ok());
    let bytes = pattern(21 << 20);
    assert_eq!(written(&bytes, "s3://remote-io/out/big.bam"), bytes);
}

#[test]
#[ignore = "needs fake-gcs-server"]
fn http_cannot_be_written() {
    let local = std::env::temp_dir().join("htsjdk-nio-http");
    std::fs::write(&local, b"x").unwrap();
    let error = htsjdk_nio::upload(&local, "https://example.org/x").unwrap_err();
    assert_eq!(error.kind(), std::io::ErrorKind::Unsupported);
}
