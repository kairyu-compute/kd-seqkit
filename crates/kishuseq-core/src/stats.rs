use std::collections::BTreeMap;
use std::io::Write;
use std::path::Path;

use memchr::memchr;
use rayon::prelude::*;

use crate::cli::{
    parse_bool_str, try_parse_global_long, try_parse_global_short, validate_files_and_output,
    ArgCursor, GlobalConfig,
};
use crate::fastx::{drop_cr, guess_alphabet, Alphabet, SeqFormat};
use crate::io::{FastInput, FastpathError, OutputWriter};

pub fn build_qual_map() -> [f64; 256] {
    let mut map = [0.0f64; 256];
    for i in 0..255 {
        map[i] = 10.0f64.powf(-(i as f64) / 10.0);
    }
    map[255] = 1.0;
    map
}

#[inline]
pub fn mathutil_round(f: f64, n: i32) -> f64 {
    let pow10 = 10.0f64.powi(n);
    ((f + 0.5 / pow10) * pow10).trunc() / pow10
}

/// Register-only 4-lane SWAR counter for seq bytes in `stats -a` (chunked at 60,000 bytes so no lane overflows):
///   bits  0..16: GC (`g,c,G,C`)
///   bits 16..32: N (`n,N`)
///   bits 32..48: X (`x,X`)
///   bits 48..64: gap (user-configured gap_letters)
fn build_seq_stats_pack_lut(gap_letters: &[u8]) -> [u64; 256] {
    let mut lut = [0u64; 256];
    lut[b'g' as usize] |= 1u64 << 0;
    lut[b'G' as usize] |= 1u64 << 0;
    lut[b'c' as usize] |= 1u64 << 0;
    lut[b'C' as usize] |= 1u64 << 0;
    lut[b'n' as usize] |= 1u64 << 16;
    lut[b'N' as usize] |= 1u64 << 16;
    lut[b'x' as usize] |= 1u64 << 32;
    lut[b'X' as usize] |= 1u64 << 32;
    let mut seen = [false; 256];
    for &g in gap_letters {
        if !seen[g as usize] {
            seen[g as usize] = true;
            lut[g as usize] |= 1u64 << 48;
        }
    }
    lut
}

#[derive(Default)]
struct SeqStatsAccum {
    gc: u64,
    n_nucl: u64,
    x_prot: u64,
    gap: u64,
}

impl SeqStatsAccum {
    #[inline]
    fn add_slice(&mut self, data: &[u8], lut: &[u64; 256]) {
        for block in data.chunks(60000) {
            let mut s0 = 0u64;
            let mut s1 = 0u64;
            let mut s2 = 0u64;
            let mut s3 = 0u64;
            let quads = block.chunks_exact(4);
            let rem = quads.remainder();
            for q in quads {
                s0 += lut[q[0] as usize];
                s1 += lut[q[1] as usize];
                s2 += lut[q[2] as usize];
                s3 += lut[q[3] as usize];
            }
            for &b in rem {
                s0 += lut[b as usize];
            }
            let s = s0 + s1 + s2 + s3;
            self.gc += s & 0xffff;
            self.n_nucl += (s >> 16) & 0xffff;
            self.x_prot += (s >> 32) & 0xffff;
            self.gap += (s >> 48) & 0xffff;
        }
    }
}

/// Padded 4-way quality histogram (stride 264 = 2112 bytes prevents 4K-alias STL stalls on ARM64/x86)
/// with 8-byte uniform run fast path for binned/constant quality blocks.
#[inline]
pub fn count_qual_hist_fast(data: &[u8], h: &mut [[u64; 264]; 4]) {
    let mut i = 0usize;
    let n = data.len();
    while i + 8 <= n {
        let b0 = data[i];
        let w = u64::from_ne_bytes(data[i..i + 8].try_into().unwrap());
        let rep = (b0 as u64).wrapping_mul(0x0101_0101_0101_0101u64);
        if w == rep {
            h[0][b0 as usize] += 8;
        } else {
            h[0][data[i] as usize] += 1;
            h[1][data[i + 1] as usize] += 1;
            h[2][data[i + 2] as usize] += 1;
            h[3][data[i + 3] as usize] += 1;
            h[0][data[i + 4] as usize] += 1;
            h[1][data[i + 5] as usize] += 1;
            h[2][data[i + 6] as usize] += 1;
            h[3][data[i + 7] as usize] += 1;
        }
        i += 8;
    }
    while i < n {
        h[0][data[i] as usize] += 1;
        i += 1;
    }
}

#[inline]
pub fn merge_qual_hist(h: &[[u64; 264]; 4]) -> [u64; 256] {
    let mut out = [0u64; 256];
    for i in 0..256 {
        out[i] = h[0][i] + h[1][i] + h[2][i] + h[3][i];
    }
    out
}

#[inline]
pub fn count_bytes_hist(data: &[u8], hist: &mut [u64; 256]) {
    let mut h = [[0u64; 264]; 4];
    count_qual_hist_fast(data, &mut h);
    for i in 0..256 {
        hist[i] += h[0][i] + h[1][i] + h[2][i] + h[3][i];
    }
}

const DENSE_LEN_LIMIT: usize = 65536;

pub struct LengthStats {
    count: u64,
    sum: u64,
    min: u64,
    max: u64,
    track_dist: bool,
    dense: Vec<u64>,
    sparse: BTreeMap<u64, u64>,
}

impl LengthStats {
    pub fn new(track_dist: bool) -> Self {
        Self {
            count: 0,
            sum: 0,
            min: u64::MAX,
            max: 0,
            track_dist,
            dense: if track_dist {
                vec![0u64; DENSE_LEN_LIMIT]
            } else {
                Vec::new()
            },
            sparse: BTreeMap::new(),
        }
    }

    #[inline]
    pub fn add(&mut self, len: u64) {
        self.count += 1;
        self.sum += len;
        if len < self.min {
            self.min = len;
        }
        if len > self.max {
            self.max = len;
        }
        if self.track_dist {
            if (len as usize) < DENSE_LEN_LIMIT {
                self.dense[len as usize] += 1;
            } else {
                *self.sparse.entry(len).or_insert(0) += 1;
            }
        }
    }

    fn sorted_counts(&self) -> Vec<(u64, u64)> {
        let mut counts = Vec::new();
        for (len, &cnt) in self.dense.iter().enumerate() {
            if cnt > 0 {
                counts.push((len as u64, cnt));
            }
        }
        for (&len, &cnt) in &self.sparse {
            if cnt > 0 {
                counts.push((len, cnt));
            }
        }
        counts
    }

    fn compute_dist_metrics(&self, nx_vals: &[f64]) -> (f64, f64, f64, u64, usize, Vec<f64>) {
        let counts = self.sorted_counts();
        if counts.is_empty() {
            return (0.0, 0.0, 0.0, 0, 0, vec![0.0; nx_vals.len()]);
        }
        let mut acc_counts: Vec<(u64, u64)> = Vec::with_capacity(counts.len());
        let mut running = 0u64;
        for &(len, cnt) in &counts {
            running += cnt;
            acc_counts.push((len, running));
        }

        let get_val = |even: bool, i_l: u64, i_r: u64| -> f64 {
            let mut flag = false;
            let mut prev = 0u64;
            for &(len, acc) in &acc_counts {
                if flag {
                    return (len + prev) as f64 / 2.0;
                }
                if acc >= i_l + 1 {
                    if even {
                        if acc >= i_r + 1 {
                            return len as f64;
                        }
                        flag = true;
                        prev = len;
                    } else {
                        return len as f64;
                    }
                }
            }
            0.0
        };

        let (q1, q2, q3) = if counts.len() == 1 {
            let v = counts[0].0 as f64;
            (v, v, v)
        } else {
            let even = (self.count & 1) == 0;
            // Q2 (median)
            let q2 = if even {
                get_val(true, self.count / 2 - 1, self.count / 2)
            } else {
                get_val(false, self.count / 2, 0)
            };
            // Q1
            let n1 = if even {
                self.count / 2
            } else {
                (self.count + 1) / 2
            };
            let q1 = if n1 % 2 == 0 {
                get_val(true, n1 / 2 - 1, n1 / 2)
            } else {
                get_val(false, n1 / 2, 0)
            };
            // Q3
            let (n3, mean) = if even {
                let h = self.count / 2;
                (h, h)
            } else {
                ((self.count + 1) / 2, self.count / 2)
            };
            let q3 = if n3 % 2 == 0 {
                get_val(true, n3 / 2 - 1 + mean, n3 / 2 + mean)
            } else {
                get_val(false, n3 / 2 + mean, 0)
            };
            (q1, q2, q3)
        };

        let compute_nx = |pct: f64| -> (u64, usize) {
            let boundary = self.sum as f64 * pct / 100.0;
            if counts.len() == 1 {
                let l = (boundary / counts[0].0 as f64).ceil() as usize;
                return (counts[0].0, l);
            }
            let mut sum_len = 0.0f64;
            let mut seq_count = 0usize;
            for &(length, count) in counts.iter().rev() {
                let block = (length as f64) * (count as f64);
                if sum_len + block >= boundary {
                    let needed = ((boundary - sum_len) / length as f64).ceil() as usize;
                    return (length, seq_count + needed);
                }
                sum_len += block;
                seq_count += count as usize;
            }
            (0, 0)
        };

        let (n50, l50) = compute_nx(50.0);
        let nx: Vec<f64> = nx_vals.iter().map(|&p| compute_nx(p).0 as f64).collect();
        (q1, q2, q3, n50, l50, nx)
    }
}

#[derive(Debug, Clone)]
struct StatRow {
    file: String,
    format: &'static str,
    seq_type: &'static str,
    num: u64,
    len_sum: u64,
    len_min: u64,
    len_avg: f64,
    len_max: u64,
    q1: f64,
    q2: f64,
    q3: f64,
    gap_sum: u64,
    n50: u64,
    l50: usize,
    q20: f64,
    q30: f64,
    avg_qual: f64,
    gc: f64,
    n_sum: u64,
    nx: Vec<f64>,
}

struct StatsOpts {
    global: GlobalConfig,
    tabular: bool,
    all: bool,
    basename: bool,
    gap_letters: Vec<u8>,
    qual_offset: i32,
    nx_labels: Vec<String>,
    nx_values: Vec<f64>,
    files: Vec<String>,
}

fn parse_fq_encoding_offset(s: &str) -> Result<i32, FastpathError> {
    match s.to_ascii_lowercase().as_str() {
        "sanger" | "illumina-1.8+" => Ok(33),
        "solexa" | "illumina-1.3+" | "illumina-1.5+" => Ok(64),
        _ => Err(FastpathError::Fallback),
    }
}

fn parse_stats_args(args: &[String]) -> Result<StatsOpts, FastpathError> {
    let mut global = GlobalConfig::default();
    let mut tabular = false;
    let mut all = false;
    let mut basename = false;
    let mut gap_letters = b"- .".to_vec();
    let mut qual_offset = 33i32;
    let mut nx_labels: Vec<String> = Vec::new();
    let mut nx_values: Vec<f64> = Vec::new();
    let mut files: Vec<String> = Vec::new();

    let mut cur = ArgCursor::new(args);
    while let Some(tok) = cur.next_token() {
        if cur.is_after_double_dash() || tok == "-" || !tok.starts_with('-') {
            files.push(tok.to_string());
            continue;
        }
        if tok == "--" {
            cur.set_after_double_dash();
            continue;
        }
        if let Some(long_part) = tok.strip_prefix("--") {
            let (name, inline) = match long_part.split_once('=') {
                Some((k, v)) => (k, Some(v)),
                None => (long_part, None),
            };
            if try_parse_global_long(name, inline, &mut cur, &mut global)? {
                continue;
            }
            match name {
                "tabular" => {
                    tabular = inline.map(parse_bool_str).transpose()?.unwrap_or(true);
                }
                "all" => {
                    all = inline.map(parse_bool_str).transpose()?.unwrap_or(true);
                }
                "basename" => {
                    basename = inline.map(parse_bool_str).transpose()?.unwrap_or(true);
                }
                "skip-file-check" => {
                    global.skip_file_check = inline.map(parse_bool_str).transpose()?.unwrap_or(true);
                }
                "gap-letters" => {
                    let v = match inline {
                        Some(x) => x,
                        None => cur.next_value()?,
                    };
                    if v.is_empty() || !v.is_ascii() {
                        return Err(FastpathError::Fallback);
                    }
                    gap_letters = v.as_bytes().to_vec();
                }
                "fq-encoding" => {
                    let v = match inline {
                        Some(x) => x,
                        None => cur.next_value()?,
                    };
                    qual_offset = parse_fq_encoding_offset(v)?;
                }
                "N" => {
                    let v = match inline {
                        Some(x) => x,
                        None => cur.next_value()?,
                    };
                    for item in v.split(',') {
                        let f: f64 = item.parse().map_err(|_| FastpathError::Fallback)?;
                        if !(0.0..=100.0).contains(&f) {
                            return Err(FastpathError::Fallback);
                        }
                        nx_labels.push(item.to_string());
                        nx_values.push(f);
                    }
                }
                "stdin-label" => {
                    let _ = match inline {
                        Some(x) => x,
                        None => cur.next_value()?,
                    };
                }
                _ => return Err(FastpathError::Fallback),
            }
        } else {
            let short_part = &tok[1..];
            let mut chars = short_part.char_indices().peekable();
            while let Some((idx, ch)) = chars.next() {
                let rest = &short_part[idx + ch.len_utf8()..];
                let (matched, consumed_rest) = try_parse_global_short(ch, rest, &mut cur, &mut global)?;
                if matched {
                    if consumed_rest {
                        break;
                    }
                    continue;
                }
                match ch {
                    'T' => tabular = true,
                    'a' => all = true,
                    'b' => basename = true,
                    'S' => global.skip_file_check = true,
                    'G' => {
                        let v = if !rest.is_empty() {
                            rest
                        } else {
                            cur.next_value()?
                        };
                        if v.is_empty() || !v.is_ascii() {
                            return Err(FastpathError::Fallback);
                        }
                        gap_letters = v.as_bytes().to_vec();
                        if !rest.is_empty() {
                            break;
                        }
                    }
                    'E' => {
                        let v = if !rest.is_empty() {
                            rest
                        } else {
                            cur.next_value()?
                        };
                        qual_offset = parse_fq_encoding_offset(v)?;
                        if !rest.is_empty() {
                            break;
                        }
                    }
                    'N' => {
                        let v = if !rest.is_empty() {
                            rest
                        } else {
                            cur.next_value()?
                        };
                        for item in v.split(',') {
                            let f: f64 = item.parse().map_err(|_| FastpathError::Fallback)?;
                            if !(0.0..=100.0).contains(&f) {
                                return Err(FastpathError::Fallback);
                            }
                            nx_labels.push(item.to_string());
                            nx_values.push(f);
                        }
                        if !rest.is_empty() {
                            break;
                        }
                    }
                    'i' => {
                        let _ = if !rest.is_empty() {
                            rest
                        } else {
                            cur.next_value()?
                        };
                        if !rest.is_empty() {
                            break;
                        }
                    }
                    _ => return Err(FastpathError::Fallback),
                }
            }
        }
    }

    validate_files_and_output(&files, &global.out_file, global.skip_file_check)?;
    // If any path has non-ASCII characters in aligned mode, let upstream Go runewidth handle it
    if !tabular && files.iter().any(|f| !f.is_ascii()) {
        return Err(FastpathError::Fallback);
    }

    Ok(StatsOpts {
        global,
        tabular,
        all,
        basename,
        gap_letters,
        qual_offset,
        nx_labels,
        nx_values,
        files,
    })
}

/// Zero-copy streaming stats computation for a single file (FASTA or FASTQ).
fn compute_file_stats(
    path: &str,
    opts: &StatsOpts,
    allow_pipeline: bool,
) -> Result<StatRow, FastpathError> {
    let mut input = FastInput::open(path, allow_pipeline)?;
    let track_dist = opts.all || !opts.nx_values.is_empty();
    let mut lens = LengthStats::new(track_dist);
    let seq_pack_lut = build_seq_stats_pack_lut(&opts.gap_letters);
    let mut seq_acc = SeqStatsAccum::default();
    let mut qual_h = [[0u64; 264]; 4];

    let mut buf: Vec<u8> = Vec::with_capacity(512 * 1024);
    let mut pos: usize = 0;
    let mut eof = false;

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

    // Detect FASTA vs FASTQ
    let fmt = loop {
        while pos < buf.len() && buf[pos] == b'\n' {
            pos += 1;
        }
        if pos < buf.len() {
            match buf[pos] {
                b'>' => break Some(SeqFormat::Fasta),
                b'@' => break Some(SeqFormat::Fastq),
                _ => return Err(FastpathError::Fallback),
            }
        }
        if !refill(&mut input, &mut buf, &mut pos, &mut eof)? {
            break None;
        }
    };

    let mut detected_alphabet: Option<Alphabet> = opts.global.alphabet;
    let guess_len = opts.global.alphabet_guess_seq_length;

    match fmt {
        None => {}
        Some(SeqFormat::Fastq) => {
            let mut first = true;
            loop {
                if pos >= buf.len() {
                    if !refill(&mut input, &mut buf, &mut pos, &mut eof)? {
                        break;
                    }
                    continue;
                }

                // Zero-copy 4-line FASTQ fast path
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
                                        let seq = drop_cr(&slice[s_start..s_start + rel_nl2]);
                                        let qual = drop_cr(&slice[q_start..q_end]);
                                        if seq.len() == qual.len() {
                                            if first {
                                                first = false;
                                                if detected_alphabet.is_none() {
                                                    detected_alphabet = Some(guess_alphabet(seq, guess_len));
                                                }
                                            }
                                            lens.add(seq.len() as u64);
                                            if opts.all {
                                                seq_acc.add_slice(seq, &seq_pack_lut);
                                                count_qual_hist_fast(qual, &mut qual_h);
                                            }
                                            pos += next_rel;
                                            continue;
                                        }
                                        // Multi-line FASTQ or quality starting with '@' -> fallback to Go
                                        return Err(FastpathError::Fallback);
                                    }
                                    if refill(&mut input, &mut buf, &mut pos, &mut eof)? {
                                        continue;
                                    }
                                    return Err(FastpathError::Fallback);
                                } else if !eof {
                                    refill(&mut input, &mut buf, &mut pos, &mut eof)?;
                                    continue;
                                } else {
                                    return Err(FastpathError::Fallback);
                                }
                            } else if p_start >= slice.len() && !eof {
                                refill(&mut input, &mut buf, &mut pos, &mut eof)?;
                                continue;
                            } else {
                                // Multi-line FASTQ -> fallback to Go
                                return Err(FastpathError::Fallback);
                            }
                        } else if !eof {
                            refill(&mut input, &mut buf, &mut pos, &mut eof)?;
                            continue;
                        } else {
                            return Err(FastpathError::Fallback);
                        }
                    } else if !eof {
                        refill(&mut input, &mut buf, &mut pos, &mut eof)?;
                        continue;
                    } else {
                        return Err(FastpathError::Fallback);
                    }
                }

                // Only allow trailing blank lines at EOF
                if buf[pos] == b'\n' || buf[pos] == b'\r' {
                    let mut k = pos;
                    while k < buf.len() && (buf[k] == b'\n' || buf[k] == b'\r') {
                        k += 1;
                    }
                    if k == buf.len() && eof {
                        break;
                    }
                }
                return Err(FastpathError::Fallback);
            }
        }
        Some(SeqFormat::Fasta) => {
            // Zero-copy streaming FASTA stats (never copies multi-MB chromosomes!)
            let mut first = true;
            let mut first_prefix: Vec<u8> = Vec::new();
            let prefix_cap = if guess_len == 0 { usize::MAX } else { guess_len };

            loop {
                if pos >= buf.len() {
                    if !refill(&mut input, &mut buf, &mut pos, &mut eof)? {
                        break;
                    }
                    continue;
                }
                if buf[pos] != b'>' {
                    return Err(FastpathError::Fallback);
                }
                // Skip header line
                pos += 1;
                loop {
                    if let Some(nl) = memchr(b'\n', &buf[pos..]) {
                        pos += nl + 1;
                        break;
                    }
                    pos = buf.len();
                    if !refill(&mut input, &mut buf, &mut pos, &mut eof)? {
                        break;
                    }
                }

                let mut rec_len = 0u64;
                loop {
                    if pos >= buf.len() {
                        if !refill(&mut input, &mut buf, &mut pos, &mut eof)? {
                            break;
                        }
                        continue;
                    }
                    if buf[pos] == b'>' {
                        break;
                    }
                    while pos < buf.len() {
                        if buf[pos] == b'>' {
                            break;
                        }
                        if let Some(nl) = memchr(b'\n', &buf[pos..]) {
                            let line = drop_cr(&buf[pos..pos + nl]);
                            rec_len += line.len() as u64;
                            if first && detected_alphabet.is_none() && first_prefix.len() < prefix_cap {
                                let take = (prefix_cap - first_prefix.len()).min(line.len());
                                first_prefix.extend_from_slice(&line[..take]);
                            }
                            if opts.all {
                                seq_acc.add_slice(line, &seq_pack_lut);
                            }
                            pos += nl + 1;
                        } else {
                            if eof {
                                let line = drop_cr(&buf[pos..]);
                                rec_len += line.len() as u64;
                                if first && detected_alphabet.is_none() && first_prefix.len() < prefix_cap {
                                    let take = (prefix_cap - first_prefix.len()).min(line.len());
                                    first_prefix.extend_from_slice(&line[..take]);
                                }
                                if opts.all {
                                    seq_acc.add_slice(line, &seq_pack_lut);
                                }
                                pos = buf.len();
                            }
                            break;
                        }
                    }
                    if pos < buf.len() && buf[pos] == b'>' {
                        break;
                    }
                    if !refill(&mut input, &mut buf, &mut pos, &mut eof)? {
                        break;
                    }
                }

                if first {
                    first = false;
                    if detected_alphabet.is_none() {
                        detected_alphabet = Some(guess_alphabet(&first_prefix, guess_len));
                    }
                    first_prefix.clear();
                    first_prefix.shrink_to_fit();
                }
                lens.add(rec_len);
            }
        }
    }

    let seq_format = match fmt {
        Some(SeqFormat::Fasta) => "FASTA",
        Some(SeqFormat::Fastq) => "FASTQ",
        None => "",
    };
    let ab = detected_alphabet.unwrap_or(Alphabet::Unlimit);
    let seq_type = if seq_format.is_empty() && ab == Alphabet::Unlimit {
        ""
    } else {
        ab.as_str()
    };

    let display_file = if opts.basename {
        Path::new(path)
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or(path)
            .to_string()
    } else {
        path.to_string()
    };

    if lens.count == 0 {
        return Ok(StatRow {
            file: display_file,
            format: seq_format,
            seq_type,
            num: 0,
            len_sum: 0,
            len_min: 0,
            len_avg: 0.0,
            len_max: 0,
            q1: 0.0,
            q2: 0.0,
            q3: 0.0,
            gap_sum: 0,
            n50: 0,
            l50: 0,
            q20: 0.0,
            q30: 0.0,
            avg_qual: 0.0,
            gc: 0.0,
            n_sum: 0,
            nx: vec![0.0; opts.nx_values.len()],
        });
    }

    let (q1, q2, q3, n50, l50, nx) = if track_dist {
        lens.compute_dist_metrics(&opts.nx_values)
    } else {
        (0.0, 0.0, 0.0, 0, 0, Vec::new())
    };

    let mut gap_sum = 0u64;
    let mut gc_sum = 0u64;
    let mut n_sum = 0u64;
    let mut q20_cnt = 0u64;
    let mut q30_cnt = 0u64;
    let mut err_sum = 0.0f64;

    if opts.all {
        gap_sum = seq_acc.gap;
        if ab.is_nucleotide() {
            gc_sum = seq_acc.gc;
            n_sum = seq_acc.n_nucl;
        } else {
            n_sum = seq_acc.x_prot;
        }
        if fmt == Some(SeqFormat::Fastq) {
            let qual_hist = merge_qual_hist(&qual_h);
            let qual_map = build_qual_map();
            let offset = opts.qual_offset;
            for b in 0..256usize {
                let cnt = qual_hist[b];
                if cnt == 0 {
                    continue;
                }
                let q = (b as i32) - offset;
                if !(0..256).contains(&q) {
                    return Err(FastpathError::Fallback);
                }
                if q >= 20 {
                    q20_cnt += cnt;
                    if q >= 30 {
                        q30_cnt += cnt;
                    }
                }
                err_sum += (cnt as f64) * qual_map[q as usize];
            }
        }
    }

    let sum_f = lens.sum as f64;
    let avg_qual_raw = if err_sum == 0.0 || lens.sum == 0 {
        0.0
    } else {
        -10.0 * (err_sum / sum_f).log10()
    };

    let len_avg = mathutil_round(sum_f / (lens.count as f64), 1);
    let q20_pct = if lens.sum == 0 {
        0.0
    } else {
        mathutil_round((q20_cnt as f64) / sum_f * 100.0, 2)
    };
    let q30_pct = if lens.sum == 0 {
        0.0
    } else {
        mathutil_round((q30_cnt as f64) / sum_f * 100.0, 2)
    };
    let avg_qual = mathutil_round(avg_qual_raw, 2);
    let gc_pct = if lens.sum == 0 {
        0.0
    } else {
        mathutil_round((gc_sum as f64) / sum_f * 100.0, 2)
    };

    Ok(StatRow {
        file: display_file,
        format: seq_format,
        seq_type,
        num: lens.count,
        len_sum: lens.sum,
        len_min: lens.min,
        len_avg,
        len_max: lens.max,
        q1,
        q2,
        q3,
        gap_sum,
        n50,
        l50,
        q20: q20_pct,
        q30: q30_pct,
        avg_qual,
        gc: gc_pct,
        n_sum,
        nx,
    })
}

pub fn humanize_u64(v: u64) -> String {
    let s = v.to_string();
    insert_commas(&s)
}

pub fn humanize_f64(v: f64) -> String {
    if v == 0.0 {
        return "0".to_string();
    }
    let neg = v < 0.0;
    let abs = v.abs();
    // Matches Go's strconv.FormatFloat(v, 'f', -1, 64) + humanize.Commaf
    let s = if abs.fract() == 0.0 && abs < 1e18 {
        format!("{}", abs as u64)
    } else {
        // Values in stats are rounded to 1 or 2 decimal places (or .5 for quartiles),
        // so Rust's shortest exact `to_string()` matches Go's `FormatFloat(..., 'f', -1, 64)`.
        format!("{}", abs)
    };
    let formatted = if let Some((int_part, frac_part)) = s.split_once('.') {
        format!("{}.{}", insert_commas(int_part), frac_part)
    } else {
        insert_commas(&s)
    };
    if neg {
        format!("-{}", formatted)
    } else {
        formatted
    }
}

fn insert_commas(digits: &str) -> String {
    let bytes = digits.as_bytes();
    let n = bytes.len();
    if n <= 3 {
        return digits.to_string();
    }
    let mut out = String::with_capacity(n + (n - 1) / 3);
    let first = n % 3;
    let mut pos = 0;
    if first != 0 {
        out.push_str(&digits[..first]);
        pos = first;
        if pos < n {
            out.push(',');
        }
    }
    while pos < n {
        out.push_str(&digits[pos..pos + 3]);
        pos += 3;
        if pos < n {
            out.push(',');
        }
    }
    out
}

pub fn run_stats(args: &[String]) -> Result<(), FastpathError> {
    let opts = parse_stats_args(args)?;

    let rows: Vec<StatRow> = if opts.files.len() > 1 && opts.global.threads > 1 {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(opts.global.threads.min(opts.files.len()))
            .build()
            .map_err(|e| FastpathError::Runtime(e.to_string()))?;
        pool.install(|| {
            opts.files
                .par_iter()
                .map(|f| compute_file_stats(f, &opts, false))
                .collect::<Result<Vec<_>, _>>()
        })?
    } else {
        let mut out = Vec::with_capacity(opts.files.len());
        let allow_pipe = opts.files.len() == 1;
        for f in &opts.files {
            out.push(compute_file_stats(f, &opts, allow_pipe)?);
        }
        out
    };

    let mut out = OutputWriter::open(&opts.global.out_file, opts.global.compress_level)?;

    if opts.tabular {
        out.write_all(b"file\tformat\ttype\tnum_seqs\tsum_len\tmin_len\tavg_len\tmax_len")?;
        if opts.all {
            out.write_all(
                b"\tQ1\tQ2\tQ3\tsum_gap\tN50\tN50_num\tQ20(%)\tQ30(%)\tAvgQual\tGC(%)\tsum_n",
            )?;
        }
        for label in &opts.nx_labels {
            write!(out, "\tN{}", label)?;
        }
        out.write_all(b"\n")?;

        for r in &rows {
            write!(
                out,
                "{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{}",
                r.file,
                r.format,
                r.seq_type,
                r.num,
                r.len_sum,
                r.len_min,
                r.len_avg,
                r.len_max
            )?;
            if opts.all {
                write!(
                    out,
                    "\t{:.0}\t{:.0}\t{:.0}\t{}\t{}\t{}\t{:.0}\t{:.0}\t{:.2}\t{:.2}\t{}",
                    r.q1,
                    r.q2,
                    r.q3,
                    r.gap_sum,
                    r.n50,
                    r.l50,
                    r.q20,
                    r.q30,
                    r.avg_qual,
                    r.gc,
                    r.n_sum
                )?;
            }
            for &x in &r.nx {
                write!(out, "\t{:.0}", x)?;
            }
            out.write_all(b"\n")?;
        }
    } else {
        // Aligned plain table matching shenwei356/stable exactly
        let mut headers: Vec<String> = vec![
            "file".into(),
            "format".into(),
            "type".into(),
            "num_seqs".into(),
            "sum_len".into(),
            "min_len".into(),
            "avg_len".into(),
            "max_len".into(),
        ];
        if opts.all {
            headers.extend(
                [
                    "Q1", "Q2", "Q3", "sum_gap", "N50", "N50_num", "Q20(%)", "Q30(%)", "AvgQual",
                    "GC(%)", "sum_n",
                ]
                .into_iter()
                .map(String::from),
            );
        }
        for label in &opts.nx_labels {
            headers.push(format!("N{}", label));
        }

        let ncols = headers.len();
        let mut widths: Vec<usize> = headers.iter().map(|h| h.len()).collect();
        let mut table_rows: Vec<Vec<String>> = Vec::with_capacity(rows.len());

        for r in &rows {
            let mut cells: Vec<String> = Vec::with_capacity(ncols);
            cells.push(r.file.clone());
            cells.push(r.format.to_string());
            cells.push(r.seq_type.to_string());
            cells.push(humanize_u64(r.num));
            cells.push(humanize_u64(r.len_sum));
            cells.push(humanize_u64(r.len_min));
            cells.push(humanize_f64(r.len_avg));
            cells.push(humanize_u64(r.len_max));
            if opts.all {
                cells.push(humanize_f64(r.q1));
                cells.push(humanize_f64(r.q2));
                cells.push(humanize_f64(r.q3));
                cells.push(humanize_u64(r.gap_sum));
                cells.push(humanize_u64(r.n50));
                cells.push(humanize_u64(r.l50 as u64));
                cells.push(humanize_f64(r.q20));
                cells.push(humanize_f64(r.q30));
                cells.push(humanize_f64(r.avg_qual));
                cells.push(humanize_f64(r.gc));
                cells.push(humanize_u64(r.n_sum));
            }
            for &x in &r.nx {
                cells.push(humanize_f64(x));
            }
            for (i, c) in cells.iter().enumerate() {
                if c.len() > widths[i] {
                    widths[i] = c.len();
                }
            }
            table_rows.push(cells);
        }

        let write_aligned_row = |out: &mut OutputWriter, cells: &[String]| -> std::io::Result<()> {
            for (i, cell) in cells.iter().enumerate() {
                if i > 0 {
                    out.write_all(b"  ")?;
                }
                let pad = widths[i] - cell.len();
                if i < 3 {
                    // Left-aligned
                    out.write_all(cell.as_bytes())?;
                    for _ in 0..pad {
                        out.write_all(b" ")?;
                    }
                } else {
                    // Right-aligned
                    for _ in 0..pad {
                        out.write_all(b" ")?;
                    }
                    out.write_all(cell.as_bytes())?;
                }
            }
            out.write_all(b"\n")
        };

        write_aligned_row(&mut out, &headers)?;
        for tr in &table_rows {
            write_aligned_row(&mut out, tr)?;
        }
    }

    out.finish()
}
