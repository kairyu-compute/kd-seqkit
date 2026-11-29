use std::io::Write;
use memchr::memchr;

use crate::io::{FastInput, FastpathError};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Alphabet {
    Dna,
    Rna,
    Protein,
    Unlimit,
}

impl Alphabet {
    pub fn as_str(&self) -> &'static str {
        match self {
            Alphabet::Dna => "DNA",
            Alphabet::Rna => "RNA",
            Alphabet::Protein => "Protein",
            Alphabet::Unlimit => "Unlimit",
        }
    }

    #[inline]
    pub fn is_nucleotide(&self) -> bool {
        matches!(self, Alphabet::Dna | Alphabet::Rna)
    }

    pub fn complement_lut(&self) -> &'static [u8; 256] {
        match self {
            Alphabet::Dna => &DNA_COMP_LUT,
            Alphabet::Rna => &RNA_COMP_LUT,
            Alphabet::Protein | Alphabet::Unlimit => &IDENTITY_LUT,
        }
    }
}

const fn build_set(bytes: &[u8]) -> [bool; 256] {
    let mut t = [false; 256];
    let mut i = 0;
    while i < bytes.len() {
        t[bytes[i] as usize] = true;
        i += 1;
    }
    t
}

const AB_DNA: [bool; 256] = build_set(b"acgtACGT -.nN");
const AB_RNA: [bool; 256] = build_set(b"acguACGU -.nN");
const AB_DNA_REDUNDANT: [bool; 256] = build_set(b"acgtryswkmbdhvACGTRYSWKMBDHV -.nN");
const AB_RNA_REDUNDANT: [bool; 256] = build_set(b"acguryswkmbdhvACGURYSWKMBDHV -.nN");
const AB_PROTEIN: [bool; 256] =
    build_set(b"abcdefghijklmnopqrstuvwyzABCDEFGHIJKLMNOPQRSTUVWYZ -xX*_.");

const fn build_comp_lut(from: &[u8], to: &[u8]) -> [u8; 256] {
    let mut lut = [0u8; 256];
    let mut i = 0;
    while i < 256 {
        lut[i] = i as u8;
        i += 1;
    }
    let mut j = 0;
    while j < from.len() {
        lut[from[j] as usize] = to[j];
        j += 1;
    }
    lut
}

pub const DNA_COMP_LUT: [u8; 256] = build_comp_lut(
    b"acgtryswkmbdhvACGTRYSWKMBDHV",
    b"tgcayrswmkvhdbTGCAYRSWMKVHDB",
);

pub const RNA_COMP_LUT: [u8; 256] = build_comp_lut(
    b"acguryswkmbdhvACGURYSWKMBDHV",
    b"ugcayrswmkvhdbUGCAYRSWMKVHDB",
);

pub const IDENTITY_LUT: [u8; 256] = build_comp_lut(b"", b"");

/// Exact match for `bio/seq.GuessAlphabetLessConservatively`.
pub fn guess_alphabet(seq: &[u8], threshold: usize) -> Alphabet {
    if seq.is_empty() {
        return Alphabet::Unlimit;
    }
    let slice = if threshold == 0 || seq.len() <= threshold {
        seq
    } else {
        &seq[..threshold]
    };
    let mut seen = [false; 256];
    for &b in slice {
        seen[b as usize] = true;
    }
    let is_subset = |table: &[bool; 256]| -> bool {
        for i in 0..256 {
            if seen[i] && !table[i] {
                return false;
            }
        }
        true
    };
    if is_subset(&AB_DNA) {
        return Alphabet::Dna;
    }
    if is_subset(&AB_RNA) {
        return Alphabet::Rna;
    }
    if is_subset(&AB_DNA_REDUNDANT) {
        return Alphabet::Dna;
    }
    if is_subset(&AB_RNA_REDUNDANT) {
        return Alphabet::Rna;
    }
    if is_subset(&AB_PROTEIN) {
        return Alphabet::Protein;
    }
    Alphabet::Unlimit
}

/// Exact match for `fastx.parseHeadIDAndDesc` with default ID regexp `^(\S+)\s?`.
#[inline]
pub fn parse_id(head: &[u8]) -> &[u8] {
    if head.is_empty() {
        return head;
    }
    let i_space = memchr(b' ', head);
    let i_tab = memchr(b'\t', head);
    match (i_space, i_tab) {
        (Some(s), Some(t)) => &head[..s.min(t)],
        (Some(s), None) => &head[..s],
        (None, Some(t)) => &head[..t],
        (None, None) => head,
    }
}

#[inline]
pub fn drop_cr(line: &[u8]) -> &[u8] {
    if let Some(&b'\r') = line.last() {
        &line[..line.len() - 1]
    } else {
        line
    }
}

/// Write `bytes` wrapped at `width` bytes per line (does NOT write trailing newline).
#[inline]
pub fn write_wrapped<W: Write>(out: &mut W, bytes: &[u8], width: usize) -> std::io::Result<()> {
    if width == 0 || bytes.len() <= width {
        return out.write_all(bytes);
    }
    let mut start = 0;
    while start + width < bytes.len() {
        out.write_all(&bytes[start..start + width])?;
        out.write_all(b"\n")?;
        start += width;
    }
    out.write_all(&bytes[start..])
}

pub struct FastxRecord<'a> {
    pub name: &'a [u8],
    pub seq: &'a [u8],
    pub qual: &'a [u8],
    pub is_fastq: bool,
}

impl<'a> FastxRecord<'a> {
    #[inline]
    pub fn id(&self) -> &'a [u8] {
        parse_id(self.name)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SeqFormat {
    Fasta,
    Fastq,
}

/// Zero-copy-friendly streaming scanner over plain/gzip/BGZF FASTA or FASTQ files.
/// Calls `on_record` with each parsed record.
/// Returns `Ok((Option<SeqFormat>, Alphabet))` where Alphabet is detected on the first sequence
/// (or overridden if `forced_alphabet` is `Some(...)`).
pub fn scan_fastx<F>(
    input: &mut FastInput,
    forced_alphabet: Option<Alphabet>,
    alphabet_guess_len: usize,
    mut on_record: F,
) -> Result<(Option<SeqFormat>, Alphabet), FastpathError>
where
    F: FnMut(&FastxRecord<'_>, Alphabet) -> Result<(), FastpathError>,
{
    let mut buf: Vec<u8> = Vec::with_capacity(512 * 1024);
    let mut pos: usize = 0;
    let mut eof = false;

    // Helper to refill `buf` keeping `buf[pos..]`
    let refill = |input: &mut FastInput,
                  buf: &mut Vec<u8>,
                  pos: &mut usize,
                  eof: &mut bool|
     -> Result<bool, FastpathError> {
        if *pos > 0 {
            let rem = buf.len() - *pos;
            if rem > 0 {
                buf.copy_within(*pos.., 0);
            }
            buf.truncate(rem);
            *pos = 0;
        }
        if *eof {
            return Ok(false);
        }
        match input.next_chunk()? {
            Some(chunk) => {
                buf.extend_from_slice(chunk);
                Ok(true)
            }
            None => {
                *eof = true;
                Ok(false)
            }
        }
    };

    // 1. Detect format from first non-'\n' byte
    let fmt = loop {
        while pos < buf.len() && buf[pos] == b'\n' {
            pos += 1;
        }
        if pos < buf.len() {
            match buf[pos] {
                b'>' => break SeqFormat::Fasta,
                b'@' => break SeqFormat::Fastq,
                _ => return Err(FastpathError::Fallback),
            }
        }
        if !refill(input, &mut buf, &mut pos, &mut eof)? {
            return Ok((None, forced_alphabet.unwrap_or(Alphabet::Unlimit)));
        }
    };

    let mut detected_alphabet = forced_alphabet;
    let mut first_record = true;

    match fmt {
        SeqFormat::Fastq => {
            let mut slow_name: Vec<u8> = Vec::new();
            let mut slow_seq: Vec<u8> = Vec::new();
            let mut slow_qual: Vec<u8> = Vec::new();

            loop {
                // Skip leading blank lines if at end
                if pos >= buf.len() {
                    if !refill(input, &mut buf, &mut pos, &mut eof)? {
                        break;
                    }
                    continue;
                }

                // Fast path: standard 4-line FASTQ record directly inside `buf[pos..]`
                if buf[pos] == b'@' {
                    let slice = &buf[pos..];
                    if let Some(nl1) = memchr(b'\n', slice) {
                        let s_start = nl1 + 1;
                        if let Some(rel_nl2) = memchr(b'\n', &slice[s_start..]) {
                            let p_start = s_start + rel_nl2 + 1;
                            if p_start < slice.len() && slice[p_start] == b'+' {
                                if let Some(rel_nl3) = memchr(b'\n', &slice[p_start..]) {
                                    let q_start = p_start + rel_nl3 + 1;
                                    let q_end_opt = match memchr(b'\n', &slice[q_start..]) {
                                        Some(rel_nl4) => Some((q_start + rel_nl4, q_start + rel_nl4 + 1)),
                                        None if eof => Some((slice.len(), slice.len())),
                                        None => None,
                                    };
                                    if let Some((q_end, next_rel)) = q_end_opt {
                                        let name = drop_cr(&slice[1..nl1]);
                                        let seq = drop_cr(&slice[s_start..s_start + rel_nl2]);
                                        let qual = drop_cr(&slice[q_start..q_end]);
                                        if seq.len() == qual.len() {
                                            let ab = if first_record {
                                                first_record = false;
                                                let a = detected_alphabet
                                                    .unwrap_or_else(|| guess_alphabet(seq, alphabet_guess_len));
                                                detected_alphabet = Some(a);
                                                a
                                            } else {
                                                detected_alphabet.unwrap()
                                            };
                                            let rec = FastxRecord {
                                                name,
                                                seq,
                                                qual,
                                                is_fastq: true,
                                            };
                                            on_record(&rec, ab)?;
                                            pos += next_rel;
                                            continue;
                                        }
                                        // Could be wrapped FASTQ or quality line starting with '@' -> fall to multi-line parser
                                    } else {
                                        // Need more bytes for this 4-line record
                                        if refill(input, &mut buf, &mut pos, &mut eof)? {
                                            continue;
                                        }
                                    }
                                } else if !eof {
                                    refill(input, &mut buf, &mut pos, &mut eof)?;
                                    continue;
                                }
                            } else if p_start >= slice.len() && !eof {
                                refill(input, &mut buf, &mut pos, &mut eof)?;
                                continue;
                            }
                        } else if !eof {
                            refill(input, &mut buf, &mut pos, &mut eof)?;
                            continue;
                        }
                    } else if !eof {
                        refill(input, &mut buf, &mut pos, &mut eof)?;
                        continue;
                    }
                }

                // Multi-line FASTQ or trailing blank lines
                if buf[pos] == b'\n' || buf[pos] == b'\r' {
                    // Check if only newlines left before EOF
                    let mut k = pos;
                    while k < buf.len() && (buf[k] == b'\n' || buf[k] == b'\r') {
                        k += 1;
                    }
                    if k == buf.len() && eof {
                        break;
                    }
                    // Trailing blank lines in middle of FASTQ: fallback to upstream Go for exact quirk matching
                    return Err(FastpathError::Fallback);
                }

                if buf[pos] != b'@' {
                    return Err(FastpathError::Fallback);
                }

                // Parse multi-line FASTQ record cleanly
                slow_name.clear();
                slow_seq.clear();
                slow_qual.clear();

                // Read header line
                loop {
                    if let Some(nl) = memchr(b'\n', &buf[pos..]) {
                        let line = drop_cr(&buf[pos + 1..pos + nl]);
                        slow_name.extend_from_slice(line);
                        pos += nl + 1;
                        break;
                    }
                    if !refill(input, &mut buf, &mut pos, &mut eof)? {
                        // Header-only record at EOF
                        slow_name.extend_from_slice(drop_cr(&buf[pos + 1..]));
                        pos = buf.len();
                        break;
                    }
                }

                // Read sequence lines until '+' line
                let mut found_plus = false;
                loop {
                    if pos >= buf.len() {
                        if !refill(input, &mut buf, &mut pos, &mut eof)? {
                            break;
                        }
                        continue;
                    }
                    if let Some(nl) = memchr(b'\n', &buf[pos..]) {
                        let line = drop_cr(&buf[pos..pos + nl]);
                        pos += nl + 1;
                        if !line.is_empty() && line[0] == b'+' {
                            found_plus = true;
                            break;
                        }
                        slow_seq.extend_from_slice(line);
                    } else if !refill(input, &mut buf, &mut pos, &mut eof)? {
                        let line = drop_cr(&buf[pos..]);
                        pos = buf.len();
                        if !line.is_empty() && line[0] == b'+' {
                            found_plus = true;
                        } else {
                            slow_seq.extend_from_slice(line);
                        }
                        break;
                    }
                }

                if !found_plus {
                    return Err(FastpathError::Fallback);
                }

                // Read quality lines until slow_qual.len() >= slow_seq.len()
                while slow_qual.len() < slow_seq.len() {
                    if pos >= buf.len() {
                        if !refill(input, &mut buf, &mut pos, &mut eof)? {
                            break;
                        }
                        continue;
                    }
                    if let Some(nl) = memchr(b'\n', &buf[pos..]) {
                        let line = drop_cr(&buf[pos..pos + nl]);
                        slow_qual.extend_from_slice(line);
                        pos += nl + 1;
                    } else if !refill(input, &mut buf, &mut pos, &mut eof)? {
                        let line = drop_cr(&buf[pos..]);
                        slow_qual.extend_from_slice(line);
                        pos = buf.len();
                        break;
                    }
                }

                if slow_seq.len() != slow_qual.len() {
                    return Err(FastpathError::Fallback);
                }

                let ab = if first_record {
                    first_record = false;
                    let a = detected_alphabet
                        .unwrap_or_else(|| guess_alphabet(&slow_seq, alphabet_guess_len));
                    detected_alphabet = Some(a);
                    a
                } else {
                    detected_alphabet.unwrap()
                };
                let rec = FastxRecord {
                    name: &slow_name,
                    seq: &slow_seq,
                    qual: &slow_qual,
                    is_fastq: true,
                };
                on_record(&rec, ab)?;
            }
        }
        SeqFormat::Fasta => {
            let mut name_buf: Vec<u8> = Vec::with_capacity(256);
            let mut seq_buf: Vec<u8> = Vec::with_capacity(64 * 1024);

            loop {
                if pos >= buf.len() {
                    if !refill(input, &mut buf, &mut pos, &mut eof)? {
                        break;
                    }
                    continue;
                }
                if buf[pos] != b'>' {
                    return Err(FastpathError::Fallback);
                }

                // Read header line (after '>')
                name_buf.clear();
                pos += 1;
                loop {
                    if let Some(nl) = memchr(b'\n', &buf[pos..]) {
                        name_buf.extend_from_slice(&buf[pos..pos + nl]);
                        if let Some(&b'\r') = name_buf.last() {
                            name_buf.pop();
                        }
                        pos += nl + 1;
                        break;
                    }
                    name_buf.extend_from_slice(&buf[pos..]);
                    pos = buf.len();
                    if !refill(input, &mut buf, &mut pos, &mut eof)? {
                        if let Some(&b'\r') = name_buf.last() {
                            name_buf.pop();
                        }
                        break;
                    }
                }

                // Read sequence lines until a line starting with '>' (or EOF)
                seq_buf.clear();
                loop {
                    if pos >= buf.len() {
                        if !refill(input, &mut buf, &mut pos, &mut eof)? {
                            break;
                        }
                        continue;
                    }
                    if buf[pos] == b'>' {
                        break;
                    }
                    // Fast inner loop: consume all complete lines in `buf[pos..]` until next '>' at start of line
                    while pos < buf.len() {
                        if buf[pos] == b'>' {
                            break;
                        }
                        if let Some(nl) = memchr(b'\n', &buf[pos..]) {
                            let line = drop_cr(&buf[pos..pos + nl]);
                            seq_buf.extend_from_slice(line);
                            pos += nl + 1;
                        } else {
                            // Partial line at end of buffer; keep from `pos` if not EOF
                            if eof {
                                let line = drop_cr(&buf[pos..]);
                                seq_buf.extend_from_slice(line);
                                pos = buf.len();
                            }
                            break;
                        }
                    }
                    if pos < buf.len() && buf[pos] == b'>' {
                        break;
                    }
                    if !refill(input, &mut buf, &mut pos, &mut eof)? {
                        if pos < buf.len() && buf[pos] != b'>' {
                            let line = drop_cr(&buf[pos..]);
                            seq_buf.extend_from_slice(line);
                            pos = buf.len();
                        }
                        break;
                    }
                }

                let ab = if first_record {
                    first_record = false;
                    let a = detected_alphabet
                        .unwrap_or_else(|| guess_alphabet(&seq_buf, alphabet_guess_len));
                    detected_alphabet = Some(a);
                    a
                } else {
                    detected_alphabet.unwrap()
                };
                let rec = FastxRecord {
                    name: &name_buf,
                    seq: &seq_buf,
                    qual: &[],
                    is_fastq: false,
                };
                on_record(&rec, ab)?;
            }
        }
    }

    Ok((Some(fmt), detected_alphabet.unwrap_or(Alphabet::Unlimit)))
}
