//! Remote paths on a command line, for the code that opens its files by local path.
//!
//! A tool that reads through [`crate::open`] reads a remote file by ranges. Every other argument
//! that names a remote path is staged here, as Cromwell stages a task's `File`s:
//!
//! - an input (an object that exists, on an argument not named as an output) is copied into the
//!   temporary directory, with whichever of its index and dictionary files exist beside it;
//! - an output is given a local path in a directory of its own, and once the tool has succeeded
//!   every file in that directory, the output and whatever index or checksum the tool wrote
//!   beside it, is uploaded beside the remote path.
//!
//! The argument then names the local copy, and [`Staged::rewrite`] puts the remote path back into
//! whatever the tool printed.

use std::io;
use std::path::{Path, PathBuf};

/// Files a tool may look for beside an input: `<file><suffix>`.
const SIDECARS: &[&str] = &[
    ".bai", ".crai", ".csi", ".tbi", ".idx", ".fai", ".gzi", ".sbi", ".md5",
];

/// Files a tool may look for beside an input, named from its stem: `(<file> - ext) + new`.
const STEM_SIDECARS: &[(&str, &str)] = &[
    (".bam", ".bai"),
    (".cram", ".crai"),
    (".fasta", ".dict"),
    (".fa", ".dict"),
    (".fna", ".dict"),
    (".fasta.gz", ".dict"),
    (".fa.gz", ".dict"),
    (".fna.gz", ".dict"),
];

/// How a remote argument is handled.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Role {
    /// Left as the URL: the tool reads it through [`crate::open`].
    Remote,
    /// Written by the tool: never downloaded, uploaded after success.
    Output,
    /// Decided by the object: copied in if it exists, else treated as an output.
    Unknown,
}

/// A command line with its remote paths staged.
pub struct Staged {
    pub args: Vec<String>,
    root: PathBuf,
    /// The local directory of each output and the remote directory it goes to.
    outputs: Vec<(PathBuf, String)>,
    /// Local path, remote path: for [`Staged::rewrite`], longest first.
    names: Vec<(String, String)>,
}

fn remote_dir(url: &str) -> (&str, &str) {
    url.rsplit_once('/').unwrap_or((url, ""))
}

/// Splits `--name value`, `--name=value`, `-n value` and Picard's `NAME=value` into the name the
/// value belongs to and the value, for every token that holds a remote path.
fn remote_values(args: &[String]) -> Vec<(usize, Option<String>, String)> {
    let mut found = Vec::new();
    for (index, token) in args.iter().enumerate() {
        if crate::is_remote(token) {
            let name = index
                .checked_sub(1)
                .map(|previous| &args[previous])
                .filter(|previous| previous.starts_with('-'))
                .map(|previous| previous.trim_start_matches('-').to_string());
            found.push((index, name, token.clone()));
        } else if let Some((name, value)) = token.split_once('=') {
            if crate::is_remote(value) && !name.contains('/') {
                found.push((
                    index,
                    Some(name.trim_start_matches('-').to_string()),
                    value.to_string(),
                ));
            }
        }
    }
    found
}

/// Stages every remote path in `args` under `tmp`. `role` is asked for each with the name of
/// the argument it is the value of, when there is one.
pub fn stage(
    args: &[String],
    tmp: &Path,
    role: impl Fn(Option<&str>, &str) -> Role,
) -> io::Result<Staged> {
    let root = tmp.join(format!("htsjdk-nio-{}", std::process::id()));
    let mut staged = Staged {
        args: args.to_vec(),
        root: root.clone(),
        outputs: Vec::new(),
        names: Vec::new(),
    };
    for (count, (index, name, url)) in remote_values(args).into_iter().enumerate() {
        let role = role(name.as_deref(), &url);
        if role == Role::Remote {
            continue;
        }
        let dir = root.join(count.to_string());
        std::fs::create_dir_all(&dir)?;
        let (remote_parent, file_name) = remote_dir(&url);
        if file_name.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("{url}: a directory cannot be staged"),
            ));
        }
        let local = dir.join(file_name);
        let is_input = role == Role::Unknown && crate::exists(&url)?;
        if is_input {
            crate::download(&url, &local)?;
            for sidecar in sidecars(&url) {
                if crate::exists(&sidecar)? {
                    crate::download(&sidecar, &dir.join(remote_dir(&sidecar).1))?;
                }
            }
        } else {
            staged
                .outputs
                .push((dir.clone(), remote_parent.to_string()));
        }
        let local_text = local.to_string_lossy().into_owned();
        staged.args[index] = staged.args[index].replacen(&url, &local_text, 1);
        staged.names.push((local_text, url.clone()));
        staged.names.push((
            dir.to_string_lossy().into_owned(),
            remote_parent.to_string(),
        ));
    }
    staged
        .names
        .sort_by_key(|(local, _)| std::cmp::Reverse(local.len()));
    Ok(staged)
}

fn sidecars(url: &str) -> Vec<String> {
    let mut names: Vec<String> = SIDECARS
        .iter()
        .map(|suffix| format!("{url}{suffix}"))
        .collect();
    for (extension, sidecar) in STEM_SIDECARS {
        if let Some(stem) = url.strip_suffix(extension) {
            names.push(format!("{stem}{sidecar}"));
        }
    }
    names
}

impl Staged {
    /// Puts the remote paths back where a local copy's path was printed.
    pub fn rewrite(&self, text: &str) -> String {
        let mut text = text.to_string();
        for (local, remote) in &self.names {
            text = text.replace(local.as_str(), remote);
        }
        text
    }

    /// Uploads the outputs if the tool succeeded, then removes the local copies. An output the
    /// tool did not write is not uploaded.
    pub fn finish(self, succeeded: bool) -> io::Result<()> {
        let mut result = Ok(());
        if succeeded {
            'outputs: for (dir, remote_parent) in &self.outputs {
                let mut files: Vec<PathBuf> = match std::fs::read_dir(dir) {
                    Ok(entries) => entries.flatten().map(|entry| entry.path()).collect(),
                    Err(error) => {
                        result = Err(error);
                        break 'outputs;
                    }
                };
                files.sort();
                for file in files.iter().filter(|file| file.is_file()) {
                    let name = file.file_name().unwrap().to_string_lossy();
                    if let Err(error) = crate::upload(file, &format!("{remote_parent}/{name}")) {
                        result = Err(error);
                        break 'outputs;
                    }
                }
            }
        }
        let _ = std::fs::remove_dir_all(&self.root);
        result
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_values_and_their_names() {
        let args: Vec<String> = [
            "-I",
            "gs://b/x.bam",
            "OUTPUT=s3://b/o.bam",
            "--x=https://h/y",
            "-L",
            "chr1",
        ]
        .iter()
        .map(|arg| arg.to_string())
        .collect();
        let values = remote_values(&args);
        assert_eq!(values[0], (1, Some("I".into()), "gs://b/x.bam".into()));
        assert_eq!(values[1], (2, Some("OUTPUT".into()), "s3://b/o.bam".into()));
        assert_eq!(values[2], (3, Some("x".into()), "https://h/y".into()));
        assert_eq!(values.len(), 3);
    }

    #[test]
    fn an_output_is_given_a_local_path_and_printed_back_as_the_url() {
        let args: Vec<String> = ["-O", "gs://b/out/x.vcf.gz", "-I", "gs://b/in.bam"]
            .iter()
            .map(|arg| arg.to_string())
            .collect();
        let tmp = std::env::temp_dir();
        let staged = stage(&args, &tmp, |name, _| match name {
            Some("O") => Role::Output,
            _ => Role::Remote,
        })
        .unwrap();
        assert_eq!(staged.args[3], "gs://b/in.bam");
        assert!(staged.args[1].ends_with("/x.vcf.gz") && !crate::is_remote(&staged.args[1]));
        let printed = format!("wrote {}", staged.args[1]);
        assert_eq!(staged.rewrite(&printed), "wrote gs://b/out/x.vcf.gz");
        staged.finish(false).unwrap();
    }

    #[test]
    fn sidecar_names() {
        let names = sidecars("gs://b/ref.fasta");
        assert!(names.contains(&"gs://b/ref.fasta.fai".to_string()));
        assert!(names.contains(&"gs://b/ref.dict".to_string()));
        assert!(sidecars("gs://b/x.bam").contains(&"gs://b/x.bai".to_string()));
    }
}
