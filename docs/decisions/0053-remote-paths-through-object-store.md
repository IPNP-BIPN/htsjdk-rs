# 0053: `gs://`, `s3://` and `http(s)://` paths go through `object_store`, in their own crate

Status: proposed, 2026-12-07.

## Context

GATK reads and writes `gs://` and `http(s)://` paths through java.nio providers that htsjdk sees as
ordinary `Path`s (`BucketUtils`, google-cloud-nio, htsjdk's `HttpFileSystemProvider`); S3 is not
in GATK 4.7.0.0's jar, but Terra and Cromwell's AWS backend hand tools `s3://` paths. A port
that takes those as local paths cannot run a Broad workflow that streams from a bucket, and
the Broad would cite it.

Every reader here is generic over `Read + Seek`, so the gap is an opener, not a codec.

## Decision

`crates/htsjdk-nio` opens a path as a local `File` or as a `RemoteFile` that fetches byte ranges
with `object_store` 0.14 (the Apache Arrow project's client; no hand-written HTTP or auth). It
writes by uploading a local file once the tool has written it (`upload`), in one request below
8 MiB and in parts above. It depends on no other htsjdk-rs crate, so gatk-rs and picard-rs can
take it without moving the revision they pin the codecs at.

GATK's settings are taken as GATK sets them (`BucketUtils.setGlobalNIODefaultOptions`,
`setGenerousTimeouts`, GATKConfig.properties): `--gcs-max-retries` 20, a first retry after 1 s
doubling to 256 s and 4000 s in all, 120 s connect and read timeouts, a 40 MB prefetch window
(`--cloud-prefetch-buffer`), `--gcs-project-for-requester-pays` sent as `x-goog-user-project`
once a bucket answers 400 without it (`autoDetectRequesterPays`), Application Default
Credentials in Google's order, `STORAGE_EMULATOR_HOST`. With no credentials found, requests go
unsigned, which is what reaches a public bucket.

## Consequences

- An indexed BAM, tabix or FASTA query over a remote file fetches the index, then only the
  windows the query touches: `tests/public_buckets.rs` asserts it on a 5 GB BAM and two VCFs.
- Writes are tested against fake-gcs-server and S3Mock only; no test writes to a real bucket.
  fake-gcs-server does not take a multipart upload, so the parts path is tested on S3.
- The crate brings tokio, reqwest and rustls with aws-lc-rs into a consumer's build.
- A write is not streamed: the object appears when the tool has finished, as with Cromwell's
  delocalization, not part by part as with google-cloud-nio's channel.
