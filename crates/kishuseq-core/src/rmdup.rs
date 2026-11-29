use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::PathBuf;

use hashbrown::{HashMap, HashSet};
use twox_hash::XxHash3_128;

use crate::cli::{
    parse_bool_str, parse_byte_size, try_parse_global_long, try_parse_global_short,
    validate_files_and_output, ArgCursor, GlobalConfig,
};
use crate::fastx::{scan_fastx, write_wrapped, Alphabet, FastxRecord};
use crate::io::{FastInput, FastpathError, IdentityBuildHasher, OutputWriter};

struct RmdupOpts {
    global: GlobalConfig,
    by_name: bool,
    by_seq: bool,
    ignore_case: bool,
    revcom: bool,
    dup_seqs_file: Option<String>,
    dup_num_file: Option<String>,
    memory_budget: Option<usize>,
    files: Vec<String>,
}

fn parse_rmdup_args(args: &[String]) -> Result<RmdupOpts, FastpathError> {
    let mut global = GlobalConfig::default();
    let mut by_name = false;
    let mut by_seq = false;
    let mut ignore_case = false;
    let mut only_positive_strand = false;
    let mut dup_seqs_file: Option<String> = None;
    let mut dup_num_file: Option<String> = None;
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
                "ignore-case" => {
                    ignore_case = inline.map(parse_bool_str).transpose()?.unwrap_or(true)
                }
                "only-positive-strand" => {
                    only_positive_strand = inline.map(parse_bool_str).transpose()?.unwrap_or(true)
                }
                "dup-seqs-file" => {
                    let v = match inline {
                        Some(x) => x,
                        None => cur.next_value()?,
                    };
                    if !v.is_empty() {
                        dup_seqs_file = Some(v.to_string());
                    }
                }
                "dup-num-file" => {
                    let v = match inline {
                        Some(x) => x,
                        None => cur.next_value()?,
                    };
                    if !v.is_empty() {
                        dup_num_file = Some(v.to_string());
                    }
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
                    'i' => ignore_case = true,
                    'P' => only_positive_strand = true,
                    'd' => {
                        let v = if !rest.is_empty() {
                            rest
                        } else {
                            cur.next_value()?
                        };
                        if !v.is_empty() {
                            dup_seqs_file = Some(v.to_string());
                        }
                        if !rest.is_empty() {
                            break;
                        }
                    }
                    'D' => {
                        let v = if !rest.is_empty() {
                            rest
                        } else {
                            cur.next_value()?
                        };
                        if !v.is_empty() {
                            dup_num_file = Some(v.to_string());
                        }
                        if !rest.is_empty() {
                            break;
                        }
                    }
                    _ => return Err(FastpathError::Fallback),
                }
            }
        }
    }

    if by_seq && by_name {
        return Err(FastpathError::Fallback);
    }
    if only_positive_strand && !by_seq {
        return Err(FastpathError::Fallback);
    }

    validate_files_and_output(&files, &global.out_file, global.skip_file_check)?;
    Ok(RmdupOpts {
        global,
        by_name,
        by_seq,
        ignore_case,
        revcom: !only_positive_strand,
        dup_seqs_file,
        dup_num_file,
        memory_budget,
        files,
    })
}

#[inline]
fn write_record_out<W: Write>(
    out: &mut W,
    rec: &FastxRecord<'_>,
    line_width: usize,
) -> std::io::Result<()> {
    if rec.is_fastq {
        out.write_all(b"@")?;
        out.write_all(rec.name)?;
        out.write_all(b"\n")?;
        write_wrapped(out, rec.seq, line_width)?;
        out.write_all(b"\n+\n")?;
        write_wrapped(out, rec.qual, line_width)?;
        out.write_all(b"\n")
    } else {
        out.write_all(b">")?;
        out.write_all(rec.name)?;
        out.write_all(b"\n")?;
        write_wrapped(out, rec.seq, line_width)?;
        out.write_all(b"\n")
    }
}

#[inline]
fn write_record_dup<W: Write>(
    out: &mut W,
    rec: &FastxRecord<'_>,
    line_width: usize,
) -> std::io::Result<()> {
    if rec.is_fastq {
        // Matches fastx.Record.Format(lineWidth) for FASTQ (never wrapped)
        out.write_all(b"@")?;
        out.write_all(rec.name)?;
        out.write_all(b"\n")?;
        out.write_all(rec.seq)?;
        out.write_all(b"\n+\n")?;
        out.write_all(rec.qual)?;
        out.write_all(b"\n")
    } else {
        out.write_all(b">")?;
        out.write_all(rec.name)?;
        out.write_all(b"\n")?;
        write_wrapped(out, rec.seq, line_width)?;
        out.write_all(b"\n")
    }
}

fn build_revcom_lut(ab: Alphabet, ignore_case: bool) -> [u8; 256] {
    let comp = ab.complement_lut();
    let mut lut = [0u8; 256];
    for i in 0..256 {
        let mut b = comp[i];
        if ignore_case {
            b = b.to_ascii_lowercase();
        }
        lut[i] = b;
    }
    lut
}

#[inline]
fn compute_dedup_key(
    rec: &FastxRecord<'_>,
    opts: &RmdupOpts,
    rc_lut: &[u8; 256],
    lower_buf: &mut Vec<u8>,
    rc_buf: &mut Vec<u8>,
) -> u128 {
    if opts.by_seq {
        let fwd_hash = if opts.ignore_case {
            lower_buf.clear();
            lower_buf.extend(rec.seq.iter().map(|b| b.to_ascii_lowercase()));
            XxHash3_128::oneshot(lower_buf)
        } else {
            XxHash3_128::oneshot(rec.seq)
        };
        if opts.revcom {
            rc_buf.clear();
            rc_buf.reserve(rec.seq.len());
            rc_buf.extend(rec.seq.iter().rev().map(|&b| rc_lut[b as usize]));
            let rc_hash = XxHash3_128::oneshot(rc_buf);
            fwd_hash.min(rc_hash)
        } else {
            fwd_hash
        }
    } else {
        let raw = if opts.by_name { rec.name } else { rec.id() };
        if opts.ignore_case {
            lower_buf.clear();
            lower_buf.extend(raw.iter().map(|b| b.to_ascii_lowercase()));
            XxHash3_128::oneshot(lower_buf)
        } else {
            XxHash3_128::oneshot(raw)
        }
    }
}

struct TempPartitionGuard(Vec<PathBuf>);
impl Drop for TempPartitionGuard {
    fn drop(&mut self) {
        for p in &self.0 {
            let _ = std::fs::remove_file(p);
        }
    }
}

/// Partitioned external-spill deduplication when an explicit `--memory-budget` is configured.
/// Preserves exact first-occurrence ordering with bounded RAM using a compact bitset.
fn run_rmdup_partitioned(opts: &RmdupOpts, budget: usize) -> Result<(), FastpathError> {
    const NUM_PARTS: usize = 64;
    let pid = std::process::id();
    let ts = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_nanos())
        .unwrap_or(0);
    let tmp_dir = std::env::temp_dir();

    let mut part_paths = Vec::with_capacity(NUM_PARTS);
    let mut part_writers = Vec::with_capacity(NUM_PARTS);
    for p in 0..NUM_PARTS {
        let path = tmp_dir.join(format!("kishuseq_rmdup_{}_{}_{}.bin", pid, ts, p));
        let f = File::create(&path)?;
        part_paths.push(path);
        part_writers.push(BufWriter::with_capacity(16 * 1024, f));
    }
    let _guard = TempPartitionGuard(part_paths.clone());

    let mut lower_buf: Vec<u8> = Vec::with_capacity(16 * 1024);
    let mut rc_buf: Vec<u8> = Vec::with_capacity(16 * 1024);
    let mut total_records: u64 = 0;

    // Pass 1: hash all records into NUM_PARTS disk partitions as (key: u128, idx: u64) = 24 bytes each
    let allow_pipeline = opts.files.len() == 1;
    for path in &opts.files {
        let mut input = FastInput::open(path, allow_pipeline)?;
        let mut cached_lut: Option<[u8; 256]> = None;
        scan_fastx(
            &mut input,
            opts.global.alphabet,
            opts.global.alphabet_guess_seq_length,
            |rec, ab| {
                let lut = *cached_lut.get_or_insert_with(|| build_revcom_lut(ab, opts.ignore_case));
                let key = compute_dedup_key(rec, opts, &lut, &mut lower_buf, &mut rc_buf);
                let bucket = (key as usize) & (NUM_PARTS - 1);
                let mut entry = [0u8; 24];
                entry[0..16].copy_from_slice(&key.to_le_bytes());
                entry[16..24].copy_from_slice(&total_records.to_le_bytes());
                part_writers[bucket].write_all(&entry)?;
                total_records += 1;
                Ok(())
            },
        )?;
    }
    for w in &mut part_writers {
        w.flush()?;
    }
    drop(part_writers);

    // Build compact 1-bit-per-record keep bitset (10M records = 1.25 MiB!)
    let mut is_dup = vec![0u64; ((total_records as usize) + 63) / 64];
    let mut seen: HashSet<u128, IdentityBuildHasher> =
        HashSet::with_capacity_and_hasher((budget / 32).max(1024), IdentityBuildHasher);
    let mut entry = [0u8; 24];

    for p in 0..NUM_PARTS {
        seen.clear();
        let f = File::open(&part_paths[p])?;
        let mut br = BufReader::with_capacity(64 * 1024, f);
        loop {
            match br.read_exact(&mut entry) {
                Ok(()) => {
                    let key = u128::from_le_bytes(entry[0..16].try_into().unwrap());
                    let idx = u64::from_le_bytes(entry[16..24].try_into().unwrap()) as usize;
                    if !seen.insert(key) {
                        is_dup[idx >> 6] |= 1u64 << (idx & 63);
                    }
                }
                Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => break,
                Err(e) => return Err(FastpathError::Runtime(e.to_string())),
            }
        }
    }
    drop(seen);

    // Pass 2: stream records out according to the exact bitset
    let mut out = OutputWriter::open(&opts.global.out_file, opts.global.compress_level)?;
    let mut dup_out = match &opts.dup_seqs_file {
        Some(p) => Some(OutputWriter::open(p, opts.global.compress_level)?),
        None => None,
    };
    let mut idx = 0usize;
    let mut removed = 0u64;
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
                let dup = (is_dup[idx >> 6] & (1u64 << (idx & 63))) != 0;
                idx += 1;
                if dup {
                    removed += 1;
                    if let Some(dw) = dup_out.as_mut() {
                        write_record_dup(dw, rec, line_width)?;
                    }
                } else {
                    write_record_out(&mut out, rec, line_width)?;
                }
                Ok(())
            },
        )?;
    }

    out.finish()?;
    if let Some(dw) = dup_out {
        dw.finish()?;
    }
    if !opts.global.quiet {
        eprintln!("[INFO] {} duplicated records removed", removed);
    }
    Ok(())
}

pub fn run_rmdup(args: &[String]) -> Result<(), FastpathError> {
    let opts = parse_rmdup_args(args)?;

    // If user explicitly requests bounded-memory spill mode without -D, use partitioned mode
    if let Some(budget) = opts.memory_budget {
        if opts.dup_num_file.is_none() {
            return run_rmdup_partitioned(&opts, budget);
        }
    }

    let mut out = OutputWriter::open(&opts.global.out_file, opts.global.compress_level)?;
    let mut dup_out = match &opts.dup_seqs_file {
        Some(p) => Some(OutputWriter::open(p, opts.global.compress_level)?),
        None => None,
    };

    let save_num = opts.dup_num_file.is_some();
    let mut seen: HashSet<u128, IdentityBuildHasher> =
        HashSet::with_capacity_and_hasher(16384, IdentityBuildHasher);
    let mut groups: HashMap<u128, Vec<Box<[u8]>>, IdentityBuildHasher> = if save_num {
        HashMap::with_capacity_and_hasher(4096, IdentityBuildHasher)
    } else {
        HashMap::with_hasher(IdentityBuildHasher)
    };

    let mut lower_buf: Vec<u8> = Vec::with_capacity(16 * 1024);
    let mut rc_buf: Vec<u8> = Vec::with_capacity(16 * 1024);
    let mut removed: u64 = 0;

    let allow_pipeline = opts.files.len() == 1;
    for path in &opts.files {
        let mut input = FastInput::open(path, allow_pipeline)?;
        let mut cached_lut: Option<[u8; 256]> = None;

        scan_fastx(
            &mut input,
            opts.global.alphabet,
            opts.global.alphabet_guess_seq_length,
            |rec, ab| {
                let line_width = if rec.is_fastq && !opts.global.line_width_changed {
                    0
                } else {
                    opts.global.line_width
                };
                let lut = *cached_lut.get_or_insert_with(|| build_revcom_lut(ab, opts.ignore_case));
                let key = compute_dedup_key(rec, &opts, &lut, &mut lower_buf, &mut rc_buf);

                if !seen.insert(key) {
                    removed += 1;
                    if let Some(dw) = dup_out.as_mut() {
                        write_record_dup(dw, rec, line_width)?;
                    }
                    if save_num {
                        if let Some(v) = groups.get_mut(&key) {
                            v.push(rec.id().to_vec().into_boxed_slice());
                        }
                    }
                    return Ok(());
                }

                write_record_out(&mut out, rec, line_width)?;
                if save_num {
                    groups.insert(key, vec![rec.id().to_vec().into_boxed_slice()]);
                }
                Ok(())
            },
        )?;
    }

    out.finish()?;
    if let Some(dw) = dup_out {
        dw.finish()?;
    }

    if let Some(num_path) = &opts.dup_num_file {
        let mut num_out = OutputWriter::open(num_path, opts.global.compress_level)?;
        if removed > 0 {
            let mut list: Vec<Vec<Box<[u8]>>> = groups
                .into_values()
                .filter(|v| v.len() > 1)
                .collect();
            list.sort_by(|a, b| b.len().cmp(&a.len()).then_with(|| a[0].cmp(&b[0])));
            let mut ibuf = itoa::Buffer::new();
            for ids in list {
                num_out.write_all(ibuf.format(ids.len()).as_bytes())?;
                num_out.write_all(b"\t")?;
                for (i, id) in ids.iter().enumerate() {
                    if i > 0 {
                        num_out.write_all(b", ")?;
                    }
                    num_out.write_all(id)?;
                }
                num_out.write_all(b"\n")?;
            }
        }
        num_out.finish()?;
    }

    if !opts.global.quiet {
        eprintln!("[INFO] {} duplicated records removed", removed);
    }

    Ok(())
}
