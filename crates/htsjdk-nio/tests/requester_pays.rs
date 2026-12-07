//! `--gcs-project-for-requester-pays`, offline: a local server stands in for a requester-pays
//! bucket, refusing any request that names no project as GCS does (400 `UserProjectMissing`).

use std::io::{BufRead, BufReader, Write};
use std::net::TcpListener;
use std::sync::{Arc, Mutex};

/// Serves one 5-byte object to requests that carry `x-goog-user-project`, and records the
/// project each request named.
fn serve() -> (String, Arc<Mutex<Vec<Option<String>>>>) {
    let listener = TcpListener::bind("127.0.0.1:0").unwrap();
    let address = listener.local_addr().unwrap().to_string();
    let seen = Arc::new(Mutex::new(Vec::new()));
    let log = seen.clone();
    std::thread::spawn(move || {
        for stream in listener.incoming() {
            let mut stream = stream.unwrap();
            let log = log.clone();
            std::thread::spawn(move || {
                let mut reader = BufReader::new(stream.try_clone().unwrap());
                let mut request = String::new();
                reader.read_line(&mut request).unwrap();
                let mut project = None;
                let mut range = None;
                loop {
                    let mut line = String::new();
                    reader.read_line(&mut line).unwrap();
                    let line = line.trim_end();
                    if line.is_empty() {
                        break;
                    }
                    let (name, value) = line.split_once(": ").unwrap_or((line, ""));
                    match name.to_ascii_lowercase().as_str() {
                        "x-goog-user-project" => project = Some(value.to_string()),
                        "range" => range = Some(value.to_string()),
                        _ => {}
                    }
                }
                log.lock().unwrap().push(project.clone());
                let head = request.starts_with("HEAD");
                let response = match project {
                    None => {
                        let body = "<Error><Code>UserProjectMissing</Code></Error>";
                        let body = if head { "" } else { body };
                        format!(
                            "HTTP/1.1 400 Bad Request\r\nContent-Length: {}\r\n\r\n{body}",
                            body.len()
                        )
                    }
                    Some(_) => {
                        let object = b"hello";
                        let (status, body): (&str, &[u8]) = match range {
                            Some(_) => ("206 Partial Content", &object[1..3]),
                            None => ("200 OK", object),
                        };
                        let range_header = if status.starts_with("206") {
                            "Content-Range: bytes 1-2/5\r\n"
                        } else {
                            ""
                        };
                        let length = if head { object.len() } else { body.len() };
                        let mut out = format!(
                            "HTTP/1.1 {status}\r\nContent-Length: {length}\r\n{range_header}Last-Modified: Mon, 07 Dec 2026 00:00:00 GMT\r\nETag: \"1\"\r\n\r\n"
                        )
                        .into_bytes();
                        if !head {
                            out.extend_from_slice(body);
                        }
                        String::from_utf8(out).unwrap()
                    }
                };
                let response = response.replacen("\r\n", "\r\nConnection: close\r\n", 1);
                stream.write_all(response.as_bytes()).unwrap();
            });
        }
    });
    (address, seen)
}

#[test]
fn a_requester_pays_bucket_is_retried_with_the_project_and_refused_without_it() {
    let (address, seen) = serve();
    std::env::set_var("STORAGE_EMULATOR_HOST", &address);
    let url = "gs://paid-bucket/object.txt";

    htsjdk_nio::configure(htsjdk_nio::Settings {
        max_retries: 0,
        ..Default::default()
    });
    assert!(
        htsjdk_nio::open(url).is_err(),
        "no project: GATK cannot reach it either"
    );

    htsjdk_nio::configure(htsjdk_nio::Settings {
        max_retries: 0,
        requester_pays_project: Some("billed-project".into()),
        prefetch_bytes: 0,
    });
    let input = htsjdk_nio::open(url).unwrap();
    assert_eq!(input.len().unwrap(), 5);
    let mut two = [0u8; 2];
    input.read_exact_at(&mut two, 1).unwrap();
    assert_eq!(&two, b"el");
    let seen = seen.lock().unwrap();
    assert_eq!(
        seen.first(),
        Some(&None),
        "the first request names no project"
    );
    assert_eq!(seen.last(), Some(&Some("billed-project".to_string())));
}
