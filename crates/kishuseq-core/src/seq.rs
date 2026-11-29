use std::io::Write;

use crate::cli::{
    parse_bool_str, try_parse_global_long, try_parse_global_short, validate_files_and_output,
    ArgCursor, GlobalConfig,
};
use crate::fastx::{scan_fastx, write_wrapped, Alphabet};
use crate::io::{FastInput, FastpathError, OutputWriter};
use crate::stats::{build_qual_map, count_bytes_hist};

struct SeqOpts {
    global: GlobalConfig,
    reverse: bool,
    complement: bool,
    only_name: bool,
    only_seq: bool,
    only_qual: bool,
    only_id: bool,
    remove_gaps: bool,
    gap_letters: Vec<u8>,
    lower_case: bool,
    upper_case: bool,
    dna2rna: bool,
    rna2dna: bool,
    min_len: i64,
    max_len: i64,
    q_base: i32,
    min_qual: f64,
    max_qual: f64,
    files: Vec<String>,
}

fn parse_seq_args(args: &[String]) -> Result<SeqOpts, FastpathError> {
    let mut global = GlobalConfig::default();
    let mut reverse = false;
    let mut complement = false;
    let mut only_name = false;
    let mut only_seq = false;
    let mut only_qual = false;
    let mut only_id = false;
    let mut remove_gaps = false;
    let mut gap_letters = b"- \t.".to_vec();
    let mut lower_case = false;
    let mut upper_case = false;
    let mut dna2rna = false;
    let mut rna2dna = false;
    let mut min_len = -1i64;
    let mut max_len = -1i64;
    let mut q_base = 33i32;
    let mut min_qual = -1.0f64;
    let mut max_qual = -1.0f64;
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
                "reverse" => reverse = inline.map(parse_bool_str).transpose()?.unwrap_or(true),
                "complement" => {
                    complement = inline.map(parse_bool_str).transpose()?.unwrap_or(true)
                }
                "name" => only_name = inline.map(parse_bool_str).transpose()?.unwrap_or(true),
                "seq" => only_seq = inline.map(parse_bool_str).transpose()?.unwrap_or(true),
                "qual" => only_qual = inline.map(parse_bool_str).transpose()?.unwrap_or(true),
                "only-id" => only_id = inline.map(parse_bool_str).transpose()?.unwrap_or(true),
                "remove-gaps" => {
                    remove_gaps = inline.map(parse_bool_str).transpose()?.unwrap_or(true)
                }
                "lower-case" => {
                    lower_case = inline.map(parse_bool_str).transpose()?.unwrap_or(true)
                }
                "upper-case" => {
                    upper_case = inline.map(parse_bool_str).transpose()?.unwrap_or(true)
                }
                "dna2rna" => dna2rna = inline.map(parse_bool_str).transpose()?.unwrap_or(true),
                "rna2dna" => rna2dna = inline.map(parse_bool_str).transpose()?.unwrap_or(true),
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
                "min-len" => {
                    let v = match inline {
                        Some(x) => x,
                        None => cur.next_value()?,
                    };
                    min_len = v.parse().map_err(|_| FastpathError::Fallback)?;
                }
                "max-len" => {
                    let v = match inline {
                        Some(x) => x,
                        None => cur.next_value()?,
                    };
                    max_len = v.parse().map_err(|_| FastpathError::Fallback)?;
                }
                "qual-ascii-base" => {
                    let v = match inline {
                        Some(x) => x,
                        None => cur.next_value()?,
                    };
                    let b: i32 = v.parse().map_err(|_| FastpathError::Fallback)?;
                    if b <= 0 {
                        return Err(FastpathError::Fallback);
                    }
                    q_base = b;
                }
                "min-qual" => {
                    let v = match inline {
                        Some(x) => x,
                        None => cur.next_value()?,
                    };
                    min_qual = v.parse().map_err(|_| FastpathError::Fallback)?;
                }
                "max-qual" => {
                    let v = match inline {
                        Some(x) => x,
                        None => cur.next_value()?,
                    };
                    max_qual = v.parse().map_err(|_| FastpathError::Fallback)?;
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
                    'r' => reverse = true,
                    'p' => complement = true,
                    'n' => only_name = true,
                    's' => only_seq = true,
                    'q' => only_qual = true,
                    'i' => only_id = true,
                    'g' => remove_gaps = true,
                    'l' => lower_case = true,
                    'u' => upper_case = true,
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
                    'm' => {
                        let v = if !rest.is_empty() {
                            rest
                        } else {
                            cur.next_value()?
                        };
                        min_len = v.parse().map_err(|_| FastpathError::Fallback)?;
                        if !rest.is_empty() {
                            break;
                        }
                    }
                    'M' => {
                        let v = if !rest.is_empty() {
                            rest
                        } else {
                            cur.next_value()?
                        };
                        max_len = v.parse().map_err(|_| FastpathError::Fallback)?;
                        if !rest.is_empty() {
                            break;
                        }
                    }
                    'b' => {
                        let v = if !rest.is_empty() {
                            rest
                        } else {
                            cur.next_value()?
                        };
                        let b: i32 = v.parse().map_err(|_| FastpathError::Fallback)?;
                        if b <= 0 {
                            return Err(FastpathError::Fallback);
                        }
                        q_base = b;
                        if !rest.is_empty() {
                            break;
                        }
                    }
                    'Q' => {
                        let v = if !rest.is_empty() {
                            rest
                        } else {
                            cur.next_value()?
                        };
                        min_qual = v.parse().map_err(|_| FastpathError::Fallback)?;
                        if !rest.is_empty() {
                            break;
                        }
                    }
                    'R' => {
                        let v = if !rest.is_empty() {
                            rest
                        } else {
                            cur.next_value()?
                        };
                        max_qual = v.parse().map_err(|_| FastpathError::Fallback)?;
                        if !rest.is_empty() {
                            break;
                        }
                    }
                    _ => return Err(FastpathError::Fallback),
                }
            }
        }
    }

    // Upstream seq.go automatically turns on -v/--validate-seq when explicit -t is non-auto/non-unlimit
    if global.seq_type_explicit && !matches!(global.alphabet, None | Some(Alphabet::Unlimit)) {
        return Err(FastpathError::Fallback);
    }
    if lower_case && upper_case {
        return Err(FastpathError::Fallback);
    }
    if min_len >= 0 && max_len >= 0 && min_len > max_len {
        return Err(FastpathError::Fallback);
    }
    if min_qual >= 0.0 && max_qual >= 0.0 && min_qual > max_qual {
        return Err(FastpathError::Fallback);
    }

    validate_files_and_output(&files, &global.out_file, global.skip_file_check)?;
    Ok(SeqOpts {
        global,
        reverse,
        complement,
        only_name,
        only_seq,
        only_qual,
        only_id,
        remove_gaps,
        gap_letters,
        lower_case,
        upper_case,
        dna2rna,
        rna2dna,
        min_len,
        max_len,
        q_base,
        min_qual,
        max_qual,
        files,
    })
}

fn build_fused_seq_lut(opts: &SeqOpts, ab: Alphabet) -> ([u8; 256], bool) {
    let comp = if opts.complement {
        ab.complement_lut()
    } else {
        &crate::fastx::IDENTITY_LUT
    };
    let do_dna2rna = opts.dna2rna && ab != Alphabet::Rna;
    let do_rna2dna = opts.rna2dna && ab != Alphabet::Dna;

    let mut lut = [0u8; 256];
    let mut is_identity = true;
    for i in 0..256usize {
        let mut b = comp[i];
        if do_dna2rna {
            if b == b't' {
                b = b'u';
            } else if b == b'T' {
                b = b'U';
            }
        }
        if do_rna2dna {
            if b == b'u' {
                b = b't';
            } else if b == b'U' {
                b = b'T';
            }
        }
        if opts.lower_case {
            b = b.to_ascii_lowercase();
        } else if opts.upper_case {
            b = b.to_ascii_uppercase();
        }
        lut[i] = b;
        if b != i as u8 {
            is_identity = false;
        }
    }
    (lut, is_identity)
}

pub fn run_seq(args: &[String]) -> Result<(), FastpathError> {
    let opts = parse_seq_args(args)?;
    let filter_min_len = opts.min_len >= 0;
    let filter_max_len = opts.max_len >= 0;
    let filter_min_qual = opts.min_qual > 0.0;
    let filter_max_qual = opts.max_qual > 0.0;
    let qual_map = build_qual_map();

    let mut gap_lut = [false; 256];
    if opts.remove_gaps {
        for &g in &opts.gap_letters {
            gap_lut[g as usize] = true;
        }
    }

    let mut out = OutputWriter::open(&opts.global.out_file, opts.global.compress_level)?;
    let mut work_seq: Vec<u8> = Vec::with_capacity(64 * 1024);
    let mut work_qual: Vec<u8> = Vec::with_capacity(64 * 1024);
    let mut xform_seq: Vec<u8> = Vec::with_capacity(64 * 1024);
    let mut xform_qual: Vec<u8> = Vec::with_capacity(64 * 1024);

    let allow_pipeline = opts.files.len() == 1;
    for path in &opts.files {
        let mut input = FastInput::open(path, allow_pipeline)?;
        let mut cached_lut: Option<([u8; 256], bool)> = None;

        scan_fastx(
            &mut input,
            opts.global.alphabet,
            opts.global.alphabet_guess_seq_length,
            |rec, ab| {
                let is_fastq = rec.is_fastq;
                let line_width = if opts.only_seq || opts.only_qual {
                    0
                } else if is_fastq && !opts.global.line_width_changed {
                    0
                } else {
                    opts.global.line_width
                };

                // Step 1: gap removal (or zero-copy slice borrow)
                let (seq_slice, qual_slice): (&[u8], &[u8]) = if opts.remove_gaps {
                    work_seq.clear();
                    work_qual.clear();
                    if !rec.qual.is_empty() {
                        for (&sb, &qb) in rec.seq.iter().zip(rec.qual.iter()) {
                            if !gap_lut[sb as usize] {
                                work_seq.push(sb);
                                work_qual.push(qb);
                            }
                        }
                    } else {
                        for &sb in rec.seq {
                            if !gap_lut[sb as usize] {
                                work_seq.push(sb);
                            }
                        }
                    }
                    (&work_seq, &work_qual)
                } else {
                    (rec.seq, rec.qual)
                };

                // Step 2: length filter
                let slen = seq_slice.len() as i64;
                if filter_min_len && slen < opts.min_len {
                    return Ok(());
                }
                if filter_max_len && slen > opts.max_len {
                    return Ok(());
                }

                // Step 3: quality filter
                if filter_min_qual || filter_max_qual {
                    let avg_q = if qual_slice.is_empty() {
                        0.0
                    } else {
                        let mut qhist = [0u64; 256];
                        count_bytes_hist(qual_slice, &mut qhist);
                        let mut sum = 0.0f64;
                        for b in 0..256usize {
                            let cnt = qhist[b];
                            if cnt == 0 {
                                continue;
                            }
                            let q = (b as i32) - opts.q_base;
                            if !(0..256).contains(&q) {
                                return Err(FastpathError::Fallback);
                            }
                            sum += (cnt as f64) * qual_map[q as usize];
                        }
                        -10.0 * (sum / (qual_slice.len() as f64)).log10()
                    };
                    if filter_min_qual && avg_q < opts.min_qual {
                        return Ok(());
                    }
                    if filter_max_qual && avg_q >= opts.max_qual {
                        return Ok(());
                    }
                }

                // Step 4: determine output fields (exact match to seq.go lines 578-590)
                let (print_name, print_seq, print_qual) = if opts.only_name && opts.only_seq {
                    (true, true, is_fastq)
                } else if opts.only_name {
                    (true, false, false)
                } else if opts.only_seq {
                    (false, true, false)
                } else if opts.only_qual {
                    if !is_fastq {
                        return Err(FastpathError::Fallback);
                    }
                    (false, false, true)
                } else {
                    (true, true, is_fastq)
                };

                if print_name {
                    let head = if opts.only_id { rec.id() } else { rec.name };
                    if print_seq {
                        out.write_all(if is_fastq { b"@" } else { b">" })?;
                    }
                    out.write_all(head)?;
                    out.write_all(b"\n")?;
                }

                if print_seq {
                    let (lut, is_id) =
                        *cached_lut.get_or_insert_with(|| build_fused_seq_lut(&opts, ab));
                    if !opts.reverse && is_id {
                        write_wrapped(&mut out, seq_slice, line_width)?;
                    } else {
                        xform_seq.clear();
                        xform_seq.reserve(seq_slice.len());
                        if opts.reverse {
                            if is_id {
                                xform_seq.extend(seq_slice.iter().rev().copied());
                            } else {
                                xform_seq.extend(seq_slice.iter().rev().map(|&b| lut[b as usize]));
                            }
                        } else {
                            xform_seq.extend(seq_slice.iter().map(|&b| lut[b as usize]));
                        }
                        write_wrapped(&mut out, &xform_seq, line_width)?;
                    }
                    out.write_all(b"\n")?;
                }

                if print_qual {
                    if !opts.only_qual {
                        out.write_all(b"+\n")?;
                    }
                    if opts.reverse {
                        xform_qual.clear();
                        xform_qual.reserve(qual_slice.len());
                        xform_qual.extend(qual_slice.iter().rev().copied());
                        write_wrapped(&mut out, &xform_qual, line_width)?;
                    } else {
                        write_wrapped(&mut out, qual_slice, line_width)?;
                    }
                    out.write_all(b"\n")?;
                }

                Ok(())
            },
        )?;
    }

    out.finish()
}
