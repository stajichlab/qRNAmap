//! FASTA parsing over a byte reader. No file access and no threads.

use std::io::{self, BufRead};

/// Read all FASTA records. The name is the first word of the header. Lines of a record are joined.
/// Bases keep their case (differs from qmutfind, which uppercased them: qRNAmap keeps soft-masked bases as given).
pub fn read_fasta<R: BufRead>(mut reader: R) -> io::Result<Vec<(String, Vec<u8>)>> {
    let mut contigs: Vec<(String, Vec<u8>)> = Vec::new();
    let mut line = String::new();
    loop {
        line.clear();
        let bytes_read = reader.read_line(&mut line)?;
        if bytes_read == 0 {
            break;
        }
        let trimmed = line.trim();
        if let Some(header) = trimmed.strip_prefix('>') {
            let name = header.split_whitespace().next().unwrap_or("").to_string();
            contigs.push((name, Vec::new()));
        } else if let Some((_, seq)) = contigs.last_mut() {
            seq.extend(line.bytes().filter(|b| !b.is_ascii_whitespace()));
        } else if !trimmed.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "FASTA sequence before first header",
            ));
        }
    }
    Ok(contigs)
}
