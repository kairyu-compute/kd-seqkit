use std::cmp::Ordering;
use std::collections::BinaryHeap;
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::PathBuf;

use hashbrown::HashSet;
use rayon::prelude::*;
use twox_hash::XxHash3_128;

use crate::cli::{
    parse_bool_str, parse_byte_size, try_parse_global_long, try_parse_global_short,
    validate_files_and_output, ArgCursor, GlobalConfig,
};
use crate::fastx::{drop_cr, parse_id, scan_fastx, write_wrapped, FastxRecord};
use crate::io::{
    detect_input_format, DetectedFormat, FastInput, FastpathError, IdentityBuildHasher,
    OutputWriter,
};

const SLAB_SIZE: usize = 4 * 1024 * 1024;

/// Append-only chunked slab arena: zero reallocations and zero multi-hundred-MB `memcpy` copies!
struct SlabArena {
    slabs: Vec<Vec<u8>>,
    total_bytes: usize,
}

impl SlabArena {
    fn new() -> Self {
        Self {
            slabs: Vec::with_capacity(64),
            total_bytes: 0,
        }
    }

    #[inline]
    fn ensure_slab(&mut self, needed: usize) -> usize {
        if let Some(last) = self.slabs.last() {
            if last.capacity() - last.len() >= needed {
                return self.slabs.len() - 1;
            }
        }
        let cap = needed.max(SLAB_SIZE);
        self.slabs.push(Vec::with_capacity(cap));
        self.slabs.len() - 1
    }

    #[inline]
    fn append_bytes(&mut self, data: &[u8]) -> (u32, u32) {
        let slab_idx = self.ensure_slab(data.len());
        let slab = &mut self.slabs[slab_idx];
        let off = slab.len() as u32;
        slab.extend_from_slice(data);
        self.total_bytes += data.len();
        (slab_idx as u32, off)
    }

    #[inline]
    fn append_lowercase(&mut self, data: &[u8]) -> (u32, u32) {
        let slab_idx = self.ensure_slab(data.len());
        let slab = &mut self.slabs[slab_idx];
        let off = slab.len() as u32;
        slab.extend(data.iter().map(|b| b.to_ascii_lowercase()));
        self.total_bytes += data.len();
        (slab_idx as u32, off)
    }

    #[inline]
    fn slice(&self, slab_idx: u32, off: u32, len: u32) -> &[u8] {
        let s = off as usize;
        &self.slabs[slab_idx as usize][s..s + len as usize]
    }

    fn clear_keep_one(&mut self) {
        self.slabs.truncate(1);
        if let Some(first) = self.slabs.first_mut() {
            first.clear();
        }
        self.total_bytes = 0;
    }

    fn free_all(&mut self) {
        self.slabs.clear();
        self.slabs.shrink_to_fit();
        self.total_bytes = 0;
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SortMode {
    ById,
    ByName,
    ByLength,
    BySeq,
}

struct SortOpts {
    global: GlobalConfig,
    mode: SortMode,
    by_bases: bool,
    gap_letters: Vec<u8>,
    reverse: bool,
    ignore_case: bool,
    two_pass: bool,
    memory_budget: Option<usize>,
    files: Vec<String>,
}

fn parse_sort_args(args: &[String]) -> Result<SortOpts, FastpathError> {
    let mut global = GlobalConfig::default();
    let mut by_seq = false;
    let mut by_name = false;
    let mut by_length = false;
    let mut by_bases = false;
    let mut gap_letters = b"- \t.".to_vec();
    let mut reverse = false;
    let mut ignore_case = false;
    let mut two_pass = false;
    let mut memory_budget: Option<usize> = None;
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
                "by-name" => by_name = inline.map(parse_bool_str).transpose()?.unwrap_or(true),
                "by-seq" => by_seq = inline.map(parse_bool_str).transpose()?.unwrap_or(true),
                "by-length" => by_length = inline.map(parse_bool_str).transpose()?.unwrap_or(true),
                "by-bases" => by_bases = inline.map(parse_bool_str).transpose()?.unwrap_or(true),
                "reverse" => reverse = inline.map(parse_bool_str).transpose()?.unwrap_or(true),
                "ignore-case" => {
                    ignore_case = inline.map(parse_bool_str).transpose()?.unwrap_or(true)
                }
                "two-pass" => two_pass = inline.map(parse_bool_str).transpose()?.unwrap_or(true),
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
                "memory-budget" => {
                    let v = match inline {
                        Some(x) => x,
                        None => cur.next_value()?,
                    };
                    memory_budget = Some(parse_byte_size(v)?);
                }
                _ => return Err(FastpathError::Fallback),
            }
        } else {
            let short_part = &tok[1..];
            let mut chars = short_part.char_indices().peekable();
            while let Some((idx, ch)) = chars.next() {
                let rest = &short_part[idx + ch.len_utf8()..];
                let (matched, consumed_rest) =
                    try_parse_global_short(ch, rest, &mut cur, &mut global)?;
                if matched {
                    if consumed_rest {
                        break;
                    }
                    continue;
                }
                match ch {
                    'n' => by_name = true,
                    's' => by_seq = true,
                    'l' => by_length = true,
                    'b' => by_bases = true,
                    'r' => reverse = true,
                    'i' => ignore_case = true,
                    '2' => two_pass = true,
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
                    _ => return Err(FastpathError::Fallback),
                }
            }
        }
    }

    if by_bases {
        by_length = true;
        if two_pass {
            return Err(FastpathError::Fallback);
        }
    }
    let count = (by_seq as u8) + (by_name as u8) + (by_length as u8);
    if count > 1 {
        return Err(FastpathError::Fallback);
    }
    let mode = if by_seq {
        SortMode::BySeq
    } else if by_length {
        SortMode::ByLength
    } else if by_name {
        SortMode::ByName
    } else {
        SortMode::ById
    };

    if two_pass && files.len() > 1 {
        return Err(FastpathError::Fallback);
    }

    validate_files_and_output(&files, &global.out_file, global.skip_file_check)?;
    Ok(SortOpts {
        global,
        mode,
        by_bases,
        gap_letters,
        reverse,
        ignore_case,
        two_pass,
        memory_budget,
        files,
    })
}

/// Compact index entry pointing directly into `SlabArena` (and optional `extra` SlabArena).
#[derive(Clone, Copy)]
struct ArenaEntry {
    rec_slab: u32,
    rec_off: u32,
    rec_len: u32,
    key_slab: u32,
    key_off: u32,
    key_len: u32,
    key_in_extra: bool,
    seq_slab: u32,
    seq_off: u32,
    seq_len: u32,
    seq_in_extra: bool,
    sort_len: u64,
}

#[inline]
fn compare_keys(
    mode: SortMode,
    reverse: bool,
    len_a: u64,
    key_a: &[u8],
    seq_a: &[u8],
    len_b: u64,
    key_b: &[u8],
    seq_b: &[u8],
) -> Ordering {
    match mode {
        SortMode::ByLength => {
            let ord = if reverse {
                len_b.cmp(&len_a)
            } else {
                len_a.cmp(&len_b)
            };
            // Exact match to shenwei356/util/stringutil ReversedStringCountList:
            // ties in length are ALWAYS broken by key ASCENDING!
            ord.then_with(|| key_a.cmp(key_b))
        }
        SortMode::ById | SortMode::ByName => {
            if reverse {
                key_b.cmp(key_a)
            } else {
                key_a.cmp(key_b)
            }
        }
        SortMode::BySeq => {
            let ord = if reverse {
                seq_b.cmp(seq_a)
            } else {
                seq_a.cmp(seq_b)
            };
            ord.then_with(|| key_a.cmp(key_b))
        }
    }
}

#[inline]
fn entry_key<'a>(e: &ArenaEntry, arena: &'a SlabArena, extra: &'a SlabArena) -> &'a [u8] {
    if e.key_in_extra {
        extra.slice(e.key_slab, e.key_off, e.key_len)
    } else {
        arena.slice(e.key_slab, e.key_off, e.key_len)
    }
}

#[inline]
fn entry_seq_key<'a>(e: &ArenaEntry, arena: &'a SlabArena, extra: &'a SlabArena) -> &'a [u8] {
    if e.seq_in_extra {
        extra.slice(e.seq_slab, e.seq_off, e.seq_len)
    } else {
        arena.slice(e.seq_slab, e.seq_off, e.seq_len)
    }
}

fn format_record_into_slab(
    arena: &mut SlabArena,
    rec: &FastxRecord<'_>,
    line_width: usize,
) -> (u32, u32, u32, u32, u32, bool) {
    let wrapped_extra = if line_width == 0 || rec.seq.len() <= line_width {
        0
    } else {
        (rec.seq.len() - 1) / line_width
    };
    let est_len = if rec.is_fastq {
        let q_extra = if line_width == 0 || rec.qual.len() <= line_width {
            0
        } else {
            (rec.qual.len() - 1) / line_width
        };
        1 + rec.name.len() + 1 + rec.seq.len() + wrapped_extra + 3 + rec.qual.len() + q_extra + 1
    } else {
        1 + rec.name.len() + 1 + rec.seq.len() + wrapped_extra + 1
    };

    let slab_idx = arena.ensure_slab(est_len);
    let slab = &mut arena.slabs[slab_idx];
    let rec_off = slab.len() as u32;
    let mut seq_off = 0u32;
    let mut seq_contiguous = false;

    if rec.is_fastq {
        slab.push(b'@');
        slab.extend_from_slice(rec.name);
        slab.push(b'\n');
        if line_width == 0 || rec.seq.len() <= line_width {
            seq_off = slab.len() as u32;
            slab.extend_from_slice(rec.seq);
            seq_contiguous = true;
        } else {
            let _ = write_wrapped(slab, rec.seq, line_width);
        }
        slab.extend_from_slice(b"\n+\n");
        if line_width == 0 || rec.qual.len() <= line_width {
            slab.extend_from_slice(rec.qual);
        } else {
            let _ = write_wrapped(slab, rec.qual, line_width);
        }
        slab.push(b'\n');
    } else {
        slab.push(b'>');
        slab.extend_from_slice(rec.name);
        slab.push(b'\n');
        if line_width == 0 || rec.seq.len() <= line_width {
            seq_off = slab.len() as u32;
            slab.extend_from_slice(rec.seq);
            seq_contiguous = true;
        } else {
            let _ = write_wrapped(slab, rec.seq, line_width);
        }
        slab.push(b'\n');
    }

    let rec_len = (slab.len() as u32) - rec_off;
    arena.total_bytes += rec_len as usize;
    (
        slab_idx as u32,
        rec_off,
        rec_len,
        seq_off,
        rec.seq.len() as u32,
        seq_contiguous,
    )
}

struct SpillGuard(Vec<PathBuf>);
impl Drop for SpillGuard {
    fn drop(&mut self) {
        for p in &self.0 {
            let _ = std::fs::remove_file(p);
        }
    }
}

fn write_spill_run(
    path: &PathBuf,
    entries: &[ArenaEntry],
    arena: &SlabArena,
    extra: &SlabArena,
    mode: SortMode,
) -> Result<(), FastpathError> {
    let f = File::create(path)?;
    let mut w = BufWriter::with_capacity(256 * 1024, f);
    for e in entries {
        let key = entry_key(e, arena, extra);
        let seq_k = if mode == SortMode::BySeq {
            entry_seq_key(e, arena, extra)
        } else {
            &[]
        };
        let rec = arena.slice(e.rec_slab, e.rec_off, e.rec_len);
        w.write_all(&(key.len() as u32).to_le_bytes())?;
        w.write_all(key)?;
        w.write_all(&(seq_k.len() as u32).to_le_bytes())?;
        if !seq_k.is_empty() {
            w.write_all(seq_k)?;
        }
        w.write_all(&e.sort_len.to_le_bytes())?;
        w.write_all(&(rec.len() as u32).to_le_bytes())?;
        w.write_all(rec)?;
    }
    w.flush()?;
    Ok(())
}

struct SpillItem {
    run_idx: usize,
    key: Vec<u8>,
    seq_key: Vec<u8>,
    sort_len: u64,
    rec: Vec<u8>,
    mode: SortMode,
    reverse: bool,
}

impl PartialEq for SpillItem {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for SpillItem {}
impl PartialOrd for SpillItem {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for SpillItem {
    fn cmp(&self, other: &Self) -> Ordering {
        compare_keys(
            self.mode,
            self.reverse,
            other.sort_len,
            &other.key,
            &other.seq_key,
            self.sort_len,
            &self.key,
            &self.seq_key,
        )
    }
}

fn read_spill_item(
    reader: &mut BufReader<File>,
    run_idx: usize,
    mode: SortMode,
    reverse: bool,
) -> Result<Option<SpillItem>, FastpathError> {
    let mut u32_buf = [0u8; 4];
    match reader.read_exact(&mut u32_buf) {
        Ok(()) => {}
        Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => return Ok(None),
        Err(e) => return Err(FastpathError::Runtime(e.to_string())),
    }
    let key_len = u32::from_le_bytes(u32_buf) as usize;
    let mut key = vec![0u8; key_len];
    reader.read_exact(&mut key)?;

    reader.read_exact(&mut u32_buf)?;
    let seq_key_len = u32::from_le_bytes(u32_buf) as usize;
    let mut seq_key = vec![0u8; seq_key_len];
    if seq_key_len > 0 {
        reader.read_exact(&mut seq_key)?;
    }

    let mut u64_buf = [0u8; 8];
    reader.read_exact(&mut u64_buf)?;
    let sort_len = u64::from_le_bytes(u64_buf);

    reader.read_exact(&mut u32_buf)?;
    let rec_len = u32::from_le_bytes(u32_buf) as usize;
    let mut rec = vec![0u8; rec_len];
    reader.read_exact(&mut rec)?;

    Ok(Some(SpillItem {
        run_idx,
        key,
        seq_key,
        sort_len,
        rec,
        mode,
        reverse,
    }))
}

/// True two-pass plain FASTA sorter (zero sequence bytes held in RAM!).
fn run_sort_two_pass_plain_fasta(opts: &SortOpts, path: &str) -> Result<(), FastpathError> {
    if opts.mode == SortMode::BySeq {
        return Err(FastpathError::Fallback);
    }
    let mut file = File::open(path).map_err(|_| FastpathError::Fallback)?;
    let mut hdr_probe = [0u8; 64];
    let n = file.read(&mut hdr_probe)?;
    if n == 0 {
        return Err(FastpathError::Fallback);
    }
    let mut p = 0;
    while p < n && hdr_probe[p] == b'\n' {
        p += 1;
    }
    if p >= n || hdr_probe[p] != b'>' {
        return Err(FastpathError::Fallback);
    }
    file.seek(SeekFrom::Start(0))?;

    struct FastaIndexEntry {
        head: Vec<u8>,
        sort_key: Vec<u8>,
        seq_file_off: u64,
        seq_file_len: u64,
        base_len: u64,
    }

    let mut reader = BufReader::with_capacity(512 * 1024, file);
    let mut line_buf: Vec<u8> = Vec::with_capacity(4096);
    let mut file_pos: u64 = 0;
    let mut entries: Vec<FastaIndexEntry> = Vec::new();
    let mut seen_raw: HashSet<u128, IdentityBuildHasher> =
        HashSet::with_hasher(IdentityBuildHasher);

    let read_line_bytes = |r: &mut BufReader<File>, buf: &mut Vec<u8>| -> std::io::Result<usize> {
        buf.clear();
        std::io::BufRead::read_until(r, b'\n', buf)
    };

    let mut cur_head: Option<Vec<u8>> = None;
    let mut cur_seq_off: u64 = 0;
    let mut cur_seq_end: u64 = 0;
    let mut cur_base_len: u64 = 0;

    let flush_entry = |head: Vec<u8>,
                       seq_off: u64,
                       seq_end: u64,
                       base_len: u64,
                       entries: &mut Vec<FastaIndexEntry>,
                       seen_raw: &mut HashSet<u128, IdentityBuildHasher>|
     -> Result<(), FastpathError> {
        let raw_key: &[u8] = if opts.mode == SortMode::ByName {
            &head
        } else {
            parse_id(&head)
        };
        if !seen_raw.insert(XxHash3_128::oneshot(raw_key)) {
            return Err(FastpathError::Fallback);
        }
        let sort_key = if opts.ignore_case {
            raw_key.iter().map(|b| b.to_ascii_lowercase()).collect()
        } else {
            raw_key.to_vec()
        };
        entries.push(FastaIndexEntry {
            head,
            sort_key,
            seq_file_off: seq_off,
            seq_file_len: seq_end - seq_off,
            base_len,
        });
        Ok(())
    };

    loop {
        let read_n = read_line_bytes(&mut reader, &mut line_buf)?;
        if read_n == 0 {
            break;
        }
        let line_start = file_pos;
        file_pos += read_n as u64;

        let trimmed = {
            let mut s = &line_buf[..read_n];
            if s.last() == Some(&b'\n') {
                s = &s[..s.len() - 1];
            }
            drop_cr(s)
        };

        if !trimmed.is_empty() && trimmed[0] == b'>' {
            if let Some(h) = cur_head.take() {
                flush_entry(
                    h,
                    cur_seq_off,
                    cur_seq_end,
                    cur_base_len,
                    &mut entries,
                    &mut seen_raw,
                )?;
            }
            cur_head = Some(trimmed[1..].to_vec());
            cur_seq_off = file_pos;
            cur_seq_end = file_pos;
            cur_base_len = 0;
        } else if cur_head.is_some() {
            if !trimmed.is_empty() {
                cur_base_len += trimmed.len() as u64;
                cur_seq_end = file_pos;
            } else if cur_seq_off == line_start {
                cur_seq_off = file_pos;
                cur_seq_end = file_pos;
            }
        }
    }
    if let Some(h) = cur_head.take() {
        flush_entry(
            h,
            cur_seq_off,
            cur_seq_end,
            cur_base_len,
            &mut entries,
            &mut seen_raw,
        )?;
    }

    entries.sort_by(|a, b| {
        compare_keys(
            opts.mode,
            opts.reverse,
            a.base_len,
            &a.sort_key,
            &[],
            b.base_len,
            &b.sort_key,
            &[],
        )
    });

    let mut raw_file = File::open(path)?;
    let mut out = OutputWriter::open(&opts.global.out_file, opts.global.compress_level)?;
    let mut copy_buf = vec![0u8; 256 * 1024];

    for e in &entries {
        out.write_all(b">")?;
        out.write_all(&e.head)?;
        out.write_all(b"\n")?;
        raw_file.seek(SeekFrom::Start(e.seq_file_off))?;
        let mut remaining = e.seq_file_len as usize;
        let mut last_byte = b'\n';
        while remaining > 0 {
            let chunk = remaining.min(copy_buf.len());
            raw_file.read_exact(&mut copy_buf[..chunk])?;
            out.write_all(&copy_buf[..chunk])?;
            last_byte = copy_buf[chunk - 1];
            remaining -= chunk;
        }
        if e.seq_file_len > 0 && last_byte != b'\n' {
            out.write_all(b"\n")?;
        }
    }

    out.finish()
}

pub fn run_sort(args: &[String]) -> Result<(), FastpathError> {
    let opts = parse_sort_args(args)?;

    if opts.two_pass {
        let path = &opts.files[0];
        if detect_input_format(path)? == DetectedFormat::Plain {
            return run_sort_two_pass_plain_fasta(&opts, path);
        }
        return Err(FastpathError::Fallback);
    }

    let mut gap_lut = [false; 256];
    if opts.by_bases {
        for &g in &opts.gap_letters {
            gap_lut[g as usize] = true;
        }
    }

    let mut arena = SlabArena::new();
    let mut extra_arena = SlabArena::new();
    let mut entries: Vec<ArenaEntry> = Vec::with_capacity(16384);
    let mut seen_raw_keys: HashSet<u128, IdentityBuildHasher> =
        HashSet::with_capacity_and_hasher(16384, IdentityBuildHasher);

    let mut spill_paths: Vec<PathBuf> = Vec::new();
    let pid = std::process::id();
    let ts = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_nanos())
        .unwrap_or(0);
    let tmp_dir = std::env::temp_dir();

    let spill_budget = opts.memory_budget;
    let allow_pipeline = opts.files.len() == 1;
    let mode = opts.mode;
    let reverse = opts.reverse;
    let threads = opts.global.threads;

    let sort_current = |entries: &mut Vec<ArenaEntry>, arena: &SlabArena, extra: &SlabArena| {
        let cmp = |a: &ArenaEntry, b: &ArenaEntry| {
            let ka = entry_key(a, arena, extra);
            let kb = entry_key(b, arena, extra);
            let (sa, sb) = if mode == SortMode::BySeq {
                (
                    entry_seq_key(a, arena, extra),
                    entry_seq_key(b, arena, extra),
                )
            } else {
                (&[][..], &[][..])
            };
            compare_keys(mode, reverse, a.sort_len, ka, sa, b.sort_len, kb, sb)
        };
        if entries.len() >= 32768 && threads > 1 {
            entries.par_sort_unstable_by(cmp);
        } else {
            entries.sort_unstable_by(cmp);
        }
    };

    for path in &opts.files {
        let mut input = FastInput::open(path, allow_pipeline)?;
        scan_fastx(
            &mut input,
            opts.global.alphabet,
            opts.global.alphabet_guess_seq_length,
            |rec, _| {
                let line_width = if rec.is_fastq && !opts.global.line_width_changed {
                    0
                } else {
                    opts.global.line_width
                };

                let raw_key = if opts.mode == SortMode::ByName {
                    rec.name
                } else {
                    rec.id()
                };
                if !seen_raw_keys.insert(XxHash3_128::oneshot(raw_key)) {
                    return Err(FastpathError::Fallback);
                }

                let (rec_slab, rec_off, rec_len, seq_off_in_slab, seq_len_u32, seq_contiguous) =
                    format_record_into_slab(&mut arena, rec, line_width);

                let (key_slab, key_off, key_len, key_in_extra) = if !opts.ignore_case {
                    (rec_slab, rec_off + 1, raw_key.len() as u32, false)
                } else {
                    let (s, o) = extra_arena.append_lowercase(raw_key);
                    (s, o, raw_key.len() as u32, true)
                };

                let (seq_slab, seq_off, seq_len, seq_in_extra) = if opts.mode == SortMode::BySeq {
                    if !opts.ignore_case && seq_contiguous {
                        (rec_slab, seq_off_in_slab, seq_len_u32, false)
                    } else if !opts.ignore_case {
                        let (s, o) = extra_arena.append_bytes(rec.seq);
                        (s, o, seq_len_u32, true)
                    } else {
                        let (s, o) = extra_arena.append_lowercase(rec.seq);
                        (s, o, seq_len_u32, true)
                    }
                } else {
                    (0, 0, 0, false)
                };

                let sort_len = if opts.by_bases {
                    let mut n = 0u64;
                    for &b in rec.seq {
                        if !gap_lut[b as usize] {
                            n += 1;
                        }
                    }
                    n
                } else {
                    rec.seq.len() as u64
                };

                entries.push(ArenaEntry {
                    rec_slab,
                    rec_off,
                    rec_len,
                    key_slab,
                    key_off,
                    key_len,
                    key_in_extra,
                    seq_slab,
                    seq_off,
                    seq_len,
                    seq_in_extra,
                    sort_len,
                });

                if let Some(budget) = spill_budget {
                    let used = arena.total_bytes
                        + extra_arena.total_bytes
                        + entries.len() * std::mem::size_of::<ArenaEntry>();
                    if used >= budget && !entries.is_empty() {
                        sort_current(&mut entries, &arena, &extra_arena);
                        let run_path = tmp_dir.join(format!(
                            "kishuseq_sort_{}_{}_{}.run",
                            pid,
                            ts,
                            spill_paths.len()
                        ));
                        write_spill_run(&run_path, &entries, &arena, &extra_arena, mode)?;
                        spill_paths.push(run_path);
                        entries.clear();
                        arena.clear_keep_one();
                        extra_arena.clear_keep_one();
                    }
                }

                Ok(())
            },
        )?;
    }

    let _guard = SpillGuard(spill_paths.clone());

    let total_loaded = seen_raw_keys.len();
    drop(seen_raw_keys);

    if !opts.global.quiet {
        eprintln!("[INFO] {} sequences loaded", total_loaded);
        eprintln!("[INFO] sorting ...");
    }

    if spill_paths.is_empty() {
        sort_current(&mut entries, &arena, &extra_arena);

        if !opts.global.quiet {
            eprintln!("[INFO] output ...");
        }
        let mut out = OutputWriter::open(&opts.global.out_file, opts.global.compress_level)?;
        for e in &entries {
            out.write_all(arena.slice(e.rec_slab, e.rec_off, e.rec_len))?;
        }
        return out.finish();
    }

    if !entries.is_empty() {
        sort_current(&mut entries, &arena, &extra_arena);
        let run_path = tmp_dir.join(format!(
            "kishuseq_sort_{}_{}_{}.run",
            pid,
            ts,
            spill_paths.len()
        ));
        write_spill_run(&run_path, &entries, &arena, &extra_arena, mode)?;
        spill_paths.push(run_path);
        entries.clear();
        entries.shrink_to_fit();
        arena.free_all();
        extra_arena.free_all();
    }

    if !opts.global.quiet {
        eprintln!("[INFO] output ...");
    }
    let mut readers: Vec<BufReader<File>> = Vec::with_capacity(spill_paths.len());
    let mut heap: BinaryHeap<SpillItem> = BinaryHeap::with_capacity(spill_paths.len());
    for (idx, p) in spill_paths.iter().enumerate() {
        let mut br = BufReader::with_capacity(64 * 1024, File::open(p)?);
        if let Some(item) = read_spill_item(&mut br, idx, mode, reverse)? {
            heap.push(item);
        }
        readers.push(br);
    }

    let mut out = OutputWriter::open(&opts.global.out_file, opts.global.compress_level)?;
    while let Some(item) = heap.pop() {
        out.write_all(&item.rec)?;
        if let Some(next) = read_spill_item(&mut readers[item.run_idx], item.run_idx, mode, reverse)?
        {
            heap.push(next);
        }
    }

    let res = out.finish();
    for p in &spill_paths {
        let _ = std::fs::remove_file(p);
    }
    res
}
