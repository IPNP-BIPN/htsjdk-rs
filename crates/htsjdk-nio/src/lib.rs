//! `gs://`, `s3://` and `http(s)://` paths, read and written as GATK reads and writes them through
//! the NIO providers it hands htsjdk (`BucketUtils`, google-cloud-nio, `HttpFileSystemProvider`).
//!
//! A remote file is read through [`open`], which answers a [`Input`]: a local `File` or a
//! [`RemoteFile`] that fetches byte ranges as they are asked for. Every htsjdk-rs reader is generic
//! over `Read + Seek`, so an indexed BAM, tabix or FASTA query over a [`RemoteFile`] fetches the
//! index and then only the blocks the query touches, as htsjdk's `SeekableByteChannel` does.
//!
//! What GATK sets, and what this crate sets in its place ([`Settings`]):
//!
//! | GATK | here |
//! |---|---|
//! | `--gcs-max-retries` (default 20) | the retry count of every request |
//! | `--gcs-project-for-requester-pays` | `x-goog-user-project`, sent to a bucket once it answers that it is requester-pays (GATK's `autoDetectRequesterPays`) |
//! | `--cloud-prefetch-buffer` (default 40 MB) | the bytes fetched ahead of a read |
//! | `setGenerousTimeouts`: 1 s first retry delay, doubling, 256 s at most, 4000 s in all, 120 s connect and read timeouts | the same |
//! | Application Default Credentials | the same order: `GOOGLE_APPLICATION_CREDENTIALS`, gcloud's ADC file, a GCE metadata server (one that answers `Metadata-Flavor: Google`; Azure's, at the same address, is not one); none of them means anonymous requests, which reach public buckets |
//! | `STORAGE_EMULATOR_HOST` | the same: requests go to the emulator, with no credentials |
//!
//! Writing goes through a local file: [`upload`] copies it to the bucket once the tool has written
//! it, in one request or in parts.

pub mod stage;

use object_store::aws::AmazonS3Builder;
use object_store::gcp::GoogleCloudStorageBuilder;
use object_store::http::HttpBuilder;
use object_store::path::Path as ObjectPath;
use object_store::{BackoffConfig, ClientOptions, ObjectStore, ObjectStoreExt, RetryConfig};
use std::collections::HashMap;
use std::fs::File;
use std::future::Future;
use std::io::{self, Read, Seek, SeekFrom};
use std::path::Path;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex, OnceLock, RwLock};
use std::time::Duration;

/// What GATK's `CommandLineProgram` and `GATKTool` take from the command line for cloud paths.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Settings {
    /// `--gcs-max-retries`.
    pub max_retries: usize,
    /// `--gcs-project-for-requester-pays`; empty or `None` is unset.
    pub requester_pays_project: Option<String>,
    /// `--cloud-prefetch-buffer`, in bytes; 0 fetches only what a read asks for.
    pub prefetch_bytes: usize,
}

impl Default for Settings {
    /// GATKConfig.properties: `gcsMaxRetries = 20`, `cloudPrefetchBuffer = 40`.
    fn default() -> Self {
        Settings {
            max_retries: 20,
            requester_pays_project: None,
            prefetch_bytes: 40 << 20,
        }
    }
}

static SETTINGS: OnceLock<RwLock<Settings>> = OnceLock::new();
static STORES: OnceLock<Mutex<HashMap<String, Arc<dyn ObjectStore>>>> = OnceLock::new();

fn settings() -> Settings {
    SETTINGS
        .get_or_init(Default::default)
        .read()
        .unwrap()
        .clone()
}

/// `BucketUtils.setGlobalNIODefaultOptions`: the settings every later open uses.
pub fn configure(settings: Settings) {
    *SETTINGS.get_or_init(Default::default).write().unwrap() = settings;
    if let Some(stores) = STORES.get() {
        stores.lock().unwrap().clear();
    }
}

/// Whether `path` names a remote object rather than a local file.
pub fn is_remote(path: &str) -> bool {
    scheme(path).is_some()
}

fn scheme(path: &str) -> Option<&'static str> {
    ["gs://", "s3://", "http://", "https://"]
        .into_iter()
        .find(|prefix| path.starts_with(prefix))
}

fn runtime() -> &'static tokio::runtime::Runtime {
    static RUNTIME: OnceLock<tokio::runtime::Runtime> = OnceLock::new();
    RUNTIME.get_or_init(|| {
        tokio::runtime::Builder::new_multi_thread()
            .worker_threads(2)
            .thread_name("htsjdk-nio")
            .enable_all()
            .build()
            .expect("the I/O runtime starts")
    })
}

fn block_on<F: Future>(future: F) -> F::Output {
    runtime().block_on(future)
}

fn to_io(error: object_store::Error) -> io::Error {
    match error {
        object_store::Error::NotFound { path, .. } => {
            io::Error::new(io::ErrorKind::NotFound, format!("{path}: not found"))
        }
        other => io::Error::other(other.to_string()),
    }
}

/// A remote path split into the store that serves it and the object's key in that store.
struct Location {
    /// `gs`, `s3` or `http`.
    kind: &'static str,
    /// The bucket, or for http the origin.
    root: String,
    key: ObjectPath,
}

fn locate(url: &str) -> io::Result<Location> {
    let invalid = |why: &str| io::Error::new(io::ErrorKind::InvalidInput, format!("{url}: {why}"));
    let prefix = scheme(url).ok_or_else(|| invalid("not a remote path"))?;
    let rest = &url[prefix.len()..];
    let (root, key) = rest.split_once('/').unwrap_or((rest, ""));
    if root.is_empty() {
        return Err(invalid("no bucket or host"));
    }
    let (kind, root) = match prefix {
        "gs://" => ("gs", root.to_string()),
        "s3://" => ("s3", root.to_string()),
        _ => ("http", format!("{prefix}{root}")),
    };
    let key = if kind == "http" {
        ObjectPath::from_url_path(key)
    } else {
        ObjectPath::parse(key)
    }
    .map_err(|error| invalid(&error.to_string()))?;
    Ok(Location { kind, root, key })
}

/// GATK's `setGenerousTimeouts`, with `--gcs-max-retries` as the retry count.
fn retry(settings: &Settings) -> RetryConfig {
    RetryConfig {
        backoff: BackoffConfig {
            init_backoff: Duration::from_millis(1_000),
            max_backoff: Duration::from_millis(256_000),
            base: 2.0,
        },
        max_retries: settings.max_retries,
        retry_timeout: Duration::from_millis(4_000_000),
    }
}

fn client_options(headers: Option<(&str, &str)>) -> io::Result<ClientOptions> {
    let mut options = ClientOptions::new()
        .with_timeout(Duration::from_millis(120_000))
        .with_connect_timeout(Duration::from_millis(120_000))
        .with_allow_http(true);
    if let Some((name, value)) = headers {
        let mut map = http::HeaderMap::new();
        let name = http::HeaderName::from_bytes(name.as_bytes()).map_err(io::Error::other)?;
        let value = http::HeaderValue::from_str(value).map_err(io::Error::other)?;
        map.insert(name, value);
        options = options.with_default_headers(map);
    }
    Ok(options)
}

/// One HTTP/1.0 request to the link-local metadata address, the whole response as text. Other
/// clouds answer there too (Azure's IMDS does), so a connection alone says nothing about which.
fn metadata_request(request: &str) -> Option<String> {
    use std::io::Write;
    let address = std::net::SocketAddr::from(([169, 254, 169, 254], 80));
    let timeout = Duration::from_millis(500);
    let mut stream = std::net::TcpStream::connect_timeout(&address, timeout).ok()?;
    stream.set_read_timeout(Some(timeout)).ok()?;
    stream.set_write_timeout(Some(timeout)).ok()?;
    stream.write_all(request.as_bytes()).ok()?;
    let mut response = String::new();
    stream.read_to_string(&mut response).ok()?;
    Some(response)
}

/// A 200 response's body, if the response is a 200 carrying `header` (lower case) when one is asked.
fn ok_body<'a>(response: &'a str, header: Option<&str>) -> Option<&'a str> {
    let (head, body) = response.split_once("\r\n\r\n")?;
    let status_ok = head.lines().next()?.split_whitespace().nth(1) == Some("200");
    let has_header = header.is_none_or(|wanted| {
        head.lines()
            .skip(1)
            .any(|line| line.to_ascii_lowercase().replace(' ', "") == wanted)
    });
    (status_ok && has_header).then_some(body)
}

/// A GCE metadata server with a service account, as ADC finds it: Google's answers carry
/// `Metadata-Flavor: Google`.
fn gce_service_account() -> bool {
    static FOUND: OnceLock<bool> = OnceLock::new();
    *FOUND.get_or_init(|| {
        metadata_request(
            "GET /computeMetadata/v1/instance/service-accounts/default/email HTTP/1.0\r\n\
             Host: metadata.google.internal\r\nMetadata-Flavor: Google\r\n\r\n",
        )
        .is_some_and(|response| ok_body(&response, Some("metadata-flavor:google")).is_some())
    })
}

/// An EC2 instance with an IAM role: an IMDSv2 token, then a non-empty role list. An instance
/// without a role cannot sign either, so it reads public buckets unsigned.
fn ec2_instance_role() -> bool {
    static FOUND: OnceLock<bool> = OnceLock::new();
    *FOUND.get_or_init(|| {
        let Some(response) = metadata_request(
            "PUT /latest/api/token HTTP/1.0\r\nHost: 169.254.169.254\r\n\
             X-aws-ec2-metadata-token-ttl-seconds: 60\r\nContent-Length: 0\r\n\r\n",
        ) else {
            return false;
        };
        let Some(token) = ok_body(&response, None)
            .map(str::trim)
            .filter(|t| !t.is_empty())
        else {
            return false;
        };
        metadata_request(&format!(
            "GET /latest/meta-data/iam/security-credentials/ HTTP/1.0\r\n\
             Host: 169.254.169.254\r\nX-aws-ec2-metadata-token: {token}\r\n\r\n"
        ))
        .is_some_and(|response| {
            ok_body(&response, None).is_some_and(|roles| !roles.trim().is_empty())
        })
    })
}

fn env_set(name: &str) -> bool {
    std::env::var_os(name).is_some_and(|value| !value.is_empty())
}

fn google_credentials_available() -> bool {
    let adc_file = std::env::var_os("HOME").is_some_and(|home| {
        Path::new(&home)
            .join(".config/gcloud/application_default_credentials.json")
            .exists()
    });
    [
        "GOOGLE_APPLICATION_CREDENTIALS",
        "GOOGLE_SERVICE_ACCOUNT",
        "GOOGLE_SERVICE_ACCOUNT_PATH",
        "GOOGLE_SERVICE_ACCOUNT_KEY",
    ]
    .iter()
    .any(|name| env_set(name))
        || adc_file
        || gce_service_account()
}

fn aws_credentials_available() -> bool {
    [
        "AWS_ACCESS_KEY_ID",
        "AWS_WEB_IDENTITY_TOKEN_FILE",
        "AWS_CONTAINER_CREDENTIALS_RELATIVE_URI",
    ]
    .iter()
    .any(|name| env_set(name))
        || ec2_instance_role()
}

fn build(kind: &str, root: &str, user_project: Option<&str>) -> io::Result<Arc<dyn ObjectStore>> {
    let settings = settings();
    let retry = retry(&settings);
    let store: Arc<dyn ObjectStore> = match kind {
        "gs" => {
            let headers = user_project.map(|project| ("x-goog-user-project", project));
            let mut builder = GoogleCloudStorageBuilder::from_env()
                .with_bucket_name(root)
                .with_retry(retry)
                .with_client_options(client_options(headers)?);
            if let Some(host) = std::env::var("STORAGE_EMULATOR_HOST")
                .ok()
                .filter(|host| !host.is_empty())
            {
                let host = if host.contains("://") {
                    host
                } else {
                    format!("http://{host}")
                };
                builder = builder.with_base_url(&host).with_bearer_token("");
            } else if !google_credentials_available() {
                builder = builder.with_skip_signature(true);
            }
            Arc::new(builder.build().map_err(to_io)?)
        }
        "s3" => {
            let mut builder = AmazonS3Builder::from_env()
                .with_bucket_name(root)
                .with_retry(retry)
                .with_client_options(client_options(None)?);
            if !env_set("AWS_REGION") && !env_set("AWS_DEFAULT_REGION") {
                builder = builder.with_region("us-east-1");
            }
            if !aws_credentials_available() {
                builder = builder.with_skip_signature(true);
            }
            Arc::new(builder.build().map_err(to_io)?)
        }
        _ => Arc::new(
            HttpBuilder::new()
                .with_url(root)
                .with_retry(retry)
                .with_client_options(client_options(None)?)
                .build()
                .map_err(to_io)?,
        ),
    };
    Ok(store)
}

fn store(kind: &str, root: &str, user_project: Option<&str>) -> io::Result<Arc<dyn ObjectStore>> {
    let cache_key = format!("{kind}|{root}|{}", user_project.unwrap_or(""));
    let stores = STORES.get_or_init(Default::default);
    if let Some(store) = stores.lock().unwrap().get(&cache_key) {
        return Ok(store.clone());
    }
    let store = build(kind, root, user_project)?;
    stores.lock().unwrap().insert(cache_key, store.clone());
    Ok(store)
}

/// What GCS answers a request to a requester-pays bucket that names no project: 400
/// `UserProjectMissing`, which a `HEAD` carries in its status alone, with no body to name it.
fn is_requester_pays_refusal(error: &object_store::Error) -> bool {
    let text = error.to_string();
    text.contains("UserProjectMissing")
        || text.contains("requester pays")
        || text.contains("400 Bad Request")
}

/// Runs `op` against the location's store; a requester-pays refusal is retried once with the
/// configured project, as `autoDetectRequesterPays` does, and with none configured it stands.
fn with_store<T, F, Fut>(location: &Location, op: F) -> io::Result<(Arc<dyn ObjectStore>, T)>
where
    F: Fn(Arc<dyn ObjectStore>) -> Fut,
    Fut: Future<Output = object_store::Result<T>>,
{
    let plain = store(location.kind, &location.root, None)?;
    match block_on(op(plain.clone())) {
        Ok(value) => Ok((plain, value)),
        Err(error) if location.kind == "gs" && is_requester_pays_refusal(&error) => {
            let project = settings()
                .requester_pays_project
                .filter(|project| !project.is_empty());
            match project {
                Some(project) => {
                    let paid = store("gs", &location.root, Some(&project))?;
                    let value = block_on(op(paid.clone())).map_err(to_io)?;
                    Ok((paid, value))
                }
                None => Err(to_io(error)),
            }
        }
        Err(error) => Err(to_io(error)),
    }
}

/// A remote object read by byte ranges, with one window of read-ahead.
pub struct RemoteFile {
    store: Arc<dyn ObjectStore>,
    key: ObjectPath,
    url: String,
    len: u64,
    pos: u64,
    window: usize,
    cache: Mutex<(u64, Vec<u8>)>,
    fetched: Arc<AtomicU64>,
}

impl RemoteFile {
    fn open(url: &str) -> io::Result<RemoteFile> {
        let location = locate(url)?;
        let key = location.key.clone();
        let (store, meta) = with_store(&location, |store| {
            let key = key.clone();
            async move { store.head(&key).await }
        })?;
        Ok(RemoteFile {
            store,
            key,
            url: url.to_string(),
            len: meta.size,
            pos: 0,
            window: settings().prefetch_bytes,
            cache: Mutex::new((0, Vec::new())),
            fetched: Arc::default(),
        })
    }

    /// The object's size, from the `HEAD` the open made.
    pub fn len(&self) -> u64 {
        self.len
    }

    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// The URL it was opened with.
    pub fn url(&self) -> &str {
        &self.url
    }

    /// How many bytes have come over the network so far.
    pub fn fetched(&self) -> u64 {
        self.fetched.load(Ordering::Relaxed)
    }

    /// The counter behind [`RemoteFile::fetched`], to read after a reader has taken the file.
    pub fn fetch_counter(&self) -> Arc<AtomicU64> {
        self.fetched.clone()
    }

    /// `pread`: up to `buf.len()` bytes from `offset`, without moving the cursor.
    pub fn read_at(&self, buf: &mut [u8], offset: u64) -> io::Result<usize> {
        if offset >= self.len || buf.is_empty() {
            return Ok(0);
        }
        let mut cache = self.cache.lock().unwrap();
        let (start, bytes) = &*cache;
        let cached = offset >= *start && offset < *start + bytes.len() as u64;
        if !cached {
            let end = self.len.min(offset + self.window.max(buf.len()) as u64);
            let range = offset..end;
            let fetched = block_on(self.store.get_range(&self.key, range)).map_err(to_io)?;
            self.fetched
                .fetch_add(fetched.len() as u64, Ordering::Relaxed);
            *cache = (offset, fetched.to_vec());
        }
        let (start, bytes) = &*cache;
        let from = (offset - start) as usize;
        let count = buf.len().min(bytes.len() - from);
        buf[..count].copy_from_slice(&bytes[from..from + count]);
        Ok(count)
    }
}

impl Read for RemoteFile {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let count = self.read_at(buf, self.pos)?;
        self.pos += count as u64;
        Ok(count)
    }
}

impl Seek for RemoteFile {
    fn seek(&mut self, to: SeekFrom) -> io::Result<u64> {
        let target = match to {
            SeekFrom::Start(at) => Some(at),
            SeekFrom::End(delta) => self.len.checked_add_signed(delta),
            SeekFrom::Current(delta) => self.pos.checked_add_signed(delta),
        };
        self.pos = target
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "seek before the start"))?;
        Ok(self.pos)
    }
}

/// A file to read: local, or remote and read by ranges.
pub enum Input {
    Local(File),
    Remote(RemoteFile),
}

impl Input {
    pub fn len(&self) -> io::Result<u64> {
        match self {
            Input::Local(file) => Ok(file.metadata()?.len()),
            Input::Remote(remote) => Ok(remote.len()),
        }
    }

    pub fn is_empty(&self) -> io::Result<bool> {
        Ok(self.len()? == 0)
    }

    /// `pread` on either.
    pub fn read_at(&self, buf: &mut [u8], offset: u64) -> io::Result<usize> {
        match self {
            Input::Local(file) => std::os::unix::fs::FileExt::read_at(file, buf, offset),
            Input::Remote(remote) => remote.read_at(buf, offset),
        }
    }

    /// `read_exact_at` on either.
    pub fn read_exact_at(&self, mut buf: &mut [u8], mut offset: u64) -> io::Result<()> {
        while !buf.is_empty() {
            match self.read_at(buf, offset) {
                Ok(0) => return Err(io::ErrorKind::UnexpectedEof.into()),
                Ok(count) => {
                    buf = &mut buf[count..];
                    offset += count as u64;
                }
                Err(error) if error.kind() == io::ErrorKind::Interrupted => {}
                Err(error) => return Err(error),
            }
        }
        Ok(())
    }
}

impl Read for Input {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        match self {
            Input::Local(file) => file.read(buf),
            Input::Remote(remote) => remote.read(buf),
        }
    }
}

impl Seek for Input {
    fn seek(&mut self, to: SeekFrom) -> io::Result<u64> {
        match self {
            Input::Local(file) => file.seek(to),
            Input::Remote(remote) => remote.seek(to),
        }
    }
}

/// `Files.newByteChannel(IOUtils.getPath(path))`: a local path or a remote URL, opened to read.
pub fn open(path: &str) -> io::Result<Input> {
    if is_remote(path) {
        RemoteFile::open(path).map(Input::Remote)
    } else {
        File::open(path).map(Input::Local)
    }
}

/// `Files.exists`. A remote error other than "not found" is an error, not `false`.
pub fn exists(path: &str) -> io::Result<bool> {
    if !is_remote(path) {
        return Ok(Path::new(path).exists());
    }
    match RemoteFile::open(path) {
        Ok(_) => Ok(true),
        Err(error) if error.kind() == io::ErrorKind::NotFound => Ok(false),
        Err(error) => Err(error),
    }
}

/// `Files.readAllBytes`.
pub fn read(path: &str) -> io::Result<Vec<u8>> {
    let mut input = open(path)?;
    let mut bytes = Vec::with_capacity(input.len()? as usize);
    input.read_to_end(&mut bytes)?;
    Ok(bytes)
}

/// Copies a remote object to a local file, streamed.
pub fn download(url: &str, local: &Path) -> io::Result<()> {
    let location = locate(url)?;
    let key = location.key.clone();
    let (_, result) = with_store(&location, |store| {
        let key = key.clone();
        async move { store.get(&key).await }
    })?;
    block_on(async {
        use tokio::io::AsyncWriteExt;
        let mut out = tokio::fs::File::create(local).await?;
        let mut stream = result.into_stream();
        while let Some(chunk) = futures_next(&mut stream).await {
            out.write_all(&chunk.map_err(to_io)?).await?;
        }
        out.flush().await
    })
}

/// `StreamExt::next` without the futures crate.
async fn futures_next<S>(stream: &mut S) -> Option<S::Item>
where
    S: futures_core::Stream + Unpin,
{
    std::future::poll_fn(|cx| std::pin::Pin::new(&mut *stream).poll_next(cx)).await
}

/// Copies a local file to a remote object: one request below 8 MiB, parts above it.
pub fn upload(local: &Path, url: &str) -> io::Result<()> {
    if url.starts_with("http://") || url.starts_with("https://") {
        return Err(io::Error::new(
            io::ErrorKind::Unsupported,
            format!("{url}: an http(s) URL cannot be written"),
        ));
    }
    let location = locate(url)?;
    let key = location.key.clone();
    with_store(&location, |store| {
        let key = key.clone();
        async move {
            use tokio::io::{AsyncReadExt, AsyncWriteExt};
            let generic = |error: io::Error| object_store::Error::Generic {
                store: "upload",
                source: Box::new(error),
            };
            let mut file = tokio::fs::File::open(local).await.map_err(generic)?;
            let mut writer = object_store::buffered::BufWriter::with_capacity(store, key, 8 << 20);
            let mut buffer = vec![0u8; 8 << 20];
            loop {
                let read = file.read(&mut buffer).await.map_err(generic)?;
                if read == 0 {
                    break;
                }
                if let Err(error) = writer.write_all(&buffer[..read]).await {
                    let _ = writer.abort().await;
                    return Err(generic(error));
                }
            }
            writer.shutdown().await.map_err(generic)
        }
    })
    .map(|_| ())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_metadata_answer_counts_only_from_its_own_cloud() {
        let google = "HTTP/1.0 200 OK\r\nMetadata-Flavor: Google\r\n\r\nsa@p.iam";
        assert_eq!(
            ok_body(google, Some("metadata-flavor:google")),
            Some("sa@p.iam")
        );
        // Azure's IMDS at the same address: a 404 to Google's path, a 411 to AWS's token PUT.
        let azure = "HTTP/1.1 404 Not Found\r\nContent-Type: application/xml\r\n\r\n<Error/>";
        assert_eq!(ok_body(azure, Some("metadata-flavor:google")), None);
        let unflavoured = "HTTP/1.1 200 OK\r\nServer: x\r\n\r\nbody";
        assert_eq!(ok_body(unflavoured, Some("metadata-flavor:google")), None);
        assert_eq!(ok_body("HTTP/1.1 411 Length Required\r\n\r\n", None), None);
        assert_eq!(ok_body(unflavoured, None), Some("body"));
    }

    #[test]
    fn locations() {
        let gs = locate("gs://bucket/a/b.bam").unwrap();
        assert_eq!(
            (gs.kind, gs.root.as_str(), gs.key.as_ref()),
            ("gs", "bucket", "a/b.bam")
        );
        let http = locate("https://host.org/x/y%20z.vcf.gz").unwrap();
        assert_eq!(
            (http.kind, http.root.as_str()),
            ("http", "https://host.org")
        );
        assert_eq!(http.key.as_ref(), "x/y z.vcf.gz");
        assert!(locate("gs:///key").is_err());
        assert!(!is_remote("/data/x.bam") && is_remote("s3://b/k"));
    }

    #[test]
    fn requester_pays_refusal_is_recognised() {
        let error = object_store::Error::Generic {
            store: "GCS",
            source:
                "Bucket is a requester pays bucket but no user project provided. UserProjectMissing"
                    .into(),
        };
        assert!(is_requester_pays_refusal(&error));
    }
}
