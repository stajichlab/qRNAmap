//! Downloads of public FASTQ files (the public-data page, site/sra/) into a folder the user chose: one file at a time
//! in a background thread, resumed from a `.part` file, checked against the ENA MD5 and then renamed. A file that is
//! there already with the right MD5 is skipped, so a download can be started again after an interruption. The page
//! starts it with `start_download`, polls `download_status` and can stop it with `cancel_download`.

use std::fs::{self, OpenOptions};
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Mutex;

use serde::{Deserialize, Serialize};

/// One file to get.
#[derive(Debug, Clone, Deserialize)]
pub struct DownloadFile {
    pub url: String,
    pub name: String,
    #[serde(default)]
    pub md5: String,
    #[serde(default)]
    pub bytes: u64,
}

/// What the page shows while a download runs.
#[derive(Debug, Clone, Default, Serialize)]
pub struct DownloadStatus {
    pub running: bool,
    pub dir: String,
    pub files_total: usize,
    pub files_done: usize,
    pub bytes_total: u64,
    pub bytes_done: u64,
    pub current: String,
    pub skipped: Vec<String>,
    pub failed: Vec<String>,
    pub cancelled: bool,
}

static STATUS: Mutex<Option<DownloadStatus>> = Mutex::new(None);
static CANCEL: AtomicBool = AtomicBool::new(false);

fn update(f: impl FnOnce(&mut DownloadStatus)) {
    if let Ok(mut g) = STATUS.lock() {
        if let Some(s) = g.as_mut() {
            f(s);
        }
    }
}

/// A file name that stays inside the folder: the last path part, and no `..`.
pub fn safe_file_name(name: &str) -> Option<String> {
    let base = name.rsplit(['/', '\\']).next()?.trim();
    if base.is_empty() || base == "." || base == ".." || base.starts_with('.') {
        return None;
    }
    Some(base.to_string())
}

/// Only https downloads from the public archives (the page sends ENA URLs).
pub fn allowed_url(url: &str) -> bool {
    url.starts_with("https://ftp.sra.ebi.ac.uk/") || url.starts_with("https://ftp.ebi.ac.uk/")
        || url.starts_with("https://ftp.ncbi.nlm.nih.gov/") || url.starts_with("https://sra-pub-run-odp.s3.amazonaws.com/")
}

/// The MD5 of a file, as lower-case hex.
pub fn file_md5(path: &Path) -> std::io::Result<String> {
    let mut f = fs::File::open(path)?;
    let mut ctx = md5::Context::new();
    let mut buf = vec![0u8; 1 << 20];
    loop {
        let n = f.read(&mut buf)?;
        if n == 0 {
            break;
        }
        ctx.consume(&buf[..n]);
    }
    Ok(format!("{:x}", ctx.compute()))
}

/// Get one file into `dir/name`, resuming `dir/name.part`. Calls `progress(bytes)` with the bytes written so far.
pub fn fetch_one(file: &DownloadFile, dir: &Path, cancel: &AtomicBool, mut progress: impl FnMut(u64)) -> Result<bool, String> {
    let name = safe_file_name(&file.name).ok_or_else(|| format!("{}: not a usable file name", file.name))?;
    if !allowed_url(&file.url) {
        return Err(format!("{name}: {} is not an ENA or NCBI download address", file.url));
    }
    let target = dir.join(&name);
    let want = file.md5.to_ascii_lowercase();
    if target.is_file() && !want.is_empty() && file_md5(&target).map_err(|e| e.to_string())? == want {
        return Ok(false); // there already
    }
    let part: PathBuf = dir.join(format!("{name}.part"));
    let mut have = fs::metadata(&part).map(|m| m.len()).unwrap_or(0);
    if file.bytes > 0 && have > file.bytes {
        fs::remove_file(&part).ok();
        have = 0;
    }
    let mut attempt = 0;
    loop {
        if cancel.load(Ordering::SeqCst) {
            return Err(format!("{name}: cancelled"));
        }
        let mut req = ureq::get(&file.url).timeout(std::time::Duration::from_secs(120));
        if have > 0 {
            req = req.set("Range", &format!("bytes={have}-"));
        }
        let result = req.call();
        let resp = match result {
            Ok(r) => r,
            Err(ureq::Error::Status(416, _)) if have > 0 => {
                // The part file is complete (or not a prefix): check it below, or start over.
                break;
            }
            Err(e) => {
                attempt += 1;
                if attempt >= 6 {
                    return Err(format!("{name}: {e}"));
                }
                std::thread::sleep(std::time::Duration::from_secs(2u64.pow(attempt)));
                continue;
            }
        };
        let append = have > 0 && resp.status() == 206;
        if !append {
            have = 0;
        }
        let mut out = OpenOptions::new().create(true).write(true).append(append).truncate(!append).open(&part)
            .map_err(|e| format!("{name}: {e}"))?;
        let mut reader = resp.into_reader();
        let mut buf = vec![0u8; 1 << 20];
        let mut broken = false;
        loop {
            if cancel.load(Ordering::SeqCst) {
                return Err(format!("{name}: cancelled"));
            }
            match reader.read(&mut buf) {
                Ok(0) => break,
                Ok(n) => {
                    out.write_all(&buf[..n]).map_err(|e| format!("{name}: {e}"))?;
                    have += n as u64;
                    progress(have);
                }
                Err(_) => {
                    broken = true;
                    break;
                }
            }
        }
        out.flush().map_err(|e| format!("{name}: {e}"))?;
        if !broken {
            break;
        }
        attempt += 1;
        if attempt >= 6 {
            return Err(format!("{name}: the connection broke {attempt} times"));
        }
        std::thread::sleep(std::time::Duration::from_secs(2));
    }
    if !want.is_empty() {
        let got = file_md5(&part).map_err(|e| format!("{name}: {e}"))?;
        if got != want {
            fs::remove_file(&part).ok();
            return Err(format!("{name}: MD5 {got} is not the ENA MD5 {want} (the file was removed; start the download again)"));
        }
    }
    fs::rename(&part, &target).map_err(|e| format!("{name}: {e}"))?;
    Ok(true)
}

pub mod commands {
    use super::*;

    /// Start downloading `files` into `dir` (a folder the user picked). Fails when a download is running already.
    #[tauri::command]
    pub fn start_download(dir: String, files: Vec<DownloadFile>) -> Result<DownloadStatus, String> {
        let folder = PathBuf::from(&dir);
        if !folder.is_absolute() {
            return Err(format!("{dir} is not an absolute folder path"));
        }
        fs::create_dir_all(&folder).map_err(|e| format!("{dir}: {e}"))?;
        {
            let mut g = STATUS.lock().map_err(|e| e.to_string())?;
            if g.as_ref().is_some_and(|s| s.running) {
                return Err("A download is running already.".into());
            }
            *g = Some(DownloadStatus {
                running: true,
                dir: dir.clone(),
                files_total: files.len(),
                bytes_total: files.iter().map(|f| f.bytes).sum(),
                ..Default::default()
            });
        }
        CANCEL.store(false, Ordering::SeqCst);
        std::thread::spawn(move || {
            let mut done_before = 0u64;
            for f in &files {
                update(|s| s.current = f.name.clone());
                let r = fetch_one(f, &folder, &CANCEL, |have| update(|s| s.bytes_done = done_before + have));
                done_before += f.bytes;
                update(|s| {
                    s.bytes_done = done_before;
                    s.files_done += 1;
                    match &r {
                        Ok(false) => s.skipped.push(f.name.clone()),
                        Ok(true) => {}
                        Err(e) => s.failed.push(e.clone()),
                    }
                });
                if CANCEL.load(Ordering::SeqCst) {
                    update(|s| s.cancelled = true);
                    break;
                }
            }
            update(|s| {
                s.running = false;
                s.current.clear();
            });
        });
        download_status()
    }

    /// The state of the current (or last) download.
    #[tauri::command]
    pub fn download_status() -> Result<DownloadStatus, String> {
        Ok(STATUS.lock().map_err(|e| e.to_string())?.clone().unwrap_or_default())
    }

    /// Stop the running download after the current block; the `.part` file stays and is resumed next time.
    #[tauri::command]
    pub fn cancel_download() -> bool {
        CANCEL.store(true, Ordering::SeqCst);
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn file_names_stay_in_the_folder() {
        assert_eq!(safe_file_name("SRR1_1.fastq.gz").as_deref(), Some("SRR1_1.fastq.gz"));
        assert_eq!(safe_file_name("../../etc/passwd").as_deref(), Some("passwd"));
        assert_eq!(safe_file_name("a/b\\SRR2.fastq.gz").as_deref(), Some("SRR2.fastq.gz"));
        assert_eq!(safe_file_name(".."), None);
        assert_eq!(safe_file_name(".hidden"), None);
        assert_eq!(safe_file_name(""), None);
    }

    #[test]
    fn only_archive_https_addresses_are_downloaded() {
        assert!(allowed_url("https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR116/003/SRR11625203/SRR11625203_1.fastq.gz"));
        assert!(!allowed_url("http://ftp.sra.ebi.ac.uk/vol1/x.fastq.gz"));
        assert!(!allowed_url("https://example.org/x.fastq.gz"));
        assert!(!allowed_url("file:///etc/passwd"));
    }

    #[test]
    fn md5_of_a_file() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("x");
        fs::write(&p, b"abc").unwrap();
        assert_eq!(file_md5(&p).unwrap(), "900150983cd24fb0d6963f7d28e17f72");
    }

    #[test]
    fn a_file_with_the_right_md5_is_not_downloaded_again() {
        let dir = tempfile::tempdir().unwrap();
        fs::write(dir.path().join("SRR1_1.fastq.gz"), b"abc").unwrap();
        let f = DownloadFile {
            url: "https://ftp.sra.ebi.ac.uk/vol1/none".into(),
            name: "SRR1_1.fastq.gz".into(),
            md5: "900150983CD24FB0D6963F7D28E17F72".into(),
            bytes: 3,
        };
        assert_eq!(fetch_one(&f, dir.path(), &AtomicBool::new(false), |_| {}), Ok(false));
    }

    #[test]
    fn a_url_outside_the_archives_is_refused_before_any_request() {
        let dir = tempfile::tempdir().unwrap();
        let f = DownloadFile { url: "https://example.org/a.fastq.gz".into(), name: "a.fastq.gz".into(), md5: String::new(), bytes: 0 };
        assert!(fetch_one(&f, dir.path(), &AtomicBool::new(false), |_| {}).unwrap_err().contains("not an ENA or NCBI"));
    }
}
