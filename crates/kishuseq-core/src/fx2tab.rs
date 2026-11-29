use std::io::Write;
use std::path::Path;

use crate::cli::{
    parse_bool_str, try_parse_global_long, try_parse_global_short, validate_files_and_output,
    ArgCursor, GlobalConfig,
};
use crate::fastx::scan_fastx;
use crate::io::{FastInput, FastpathError, OutputWriter};
use crate::stats::{build_qual_map, count_bytes_hist};

struct Fx2TabOpts {
    global: GlobalConfig,
    only_id: bool,
    only_name: bool,
    print_length: bool,
    print_gc: bool,
    print_gc_skew: bool,
    print_header: bool,
    print_avg_qual: bool,
    q_base: i32,
    no_qual: bool,
    print_file: bool,
    basename: bool,
    files: Vec<String>,
}

fn parse_fx2tab_args(args: &[String]) -> Result<Fx2TabOpts, FastpathError> {
    let mut global = GlobalConfig::default();
    let mut only_id = false;
    let mut only_name = false;
    let mut print_length = false;
    let mut print_gc = false;
    let mut print_gc_skew = false;
    let mut print_header = false;
    let mut print_avg_qual = false;
    let mut q_base = 33i32;
    let mut no_qual = false;
    let mut print_file = false;
    let mut basename = false;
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
                "only-id" => only_id = inline.map(parse_bool_str).transpose()?.unwrap_or(true),
                "name" => only_name = inline.map(parse_bool_str).transpose()?.unwrap_or(true),
                "length" => print_length = inline.map(parse_bool_str).transpose()?.unwrap_or(true),
                "gc" => print_gc = inline.map(parse_bool_str).transpose()?.unwrap_or(true),
                "gc-skew" => print_gc_skew = inline.map(parse_bool_str).transpose()?.unwrap_or(true),
                "header-line" => {
                    print_header = inline.map(parse_bool_str).transpose()?.unwrap_or(true)
                }
                "avg-qual" => {
                    print_avg_qual = inline.map(parse_bool_str).transpose()?.unwrap_or(true)
                }
                "no-qual" => no_qual = inline.map(parse_bool_str).transpose()?.unwrap_or(true),
                "file-name" => print_file = inline.map(parse_bool_str).transpose()?.unwrap_or(true),
                "basename" => basename = inline.map(parse_bool_str).transpose()?.unwrap_or(true),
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
                let (matched, consumed_rest) =
                    try_parse_global_short(ch, rest, &mut cur, &mut global)?;
                if matched {
                    if consumed_rest {
                        break;
                    }
                    continue;
                }
                match ch {
                    'i' => only_id = true,
                    'n' => only_name = true,
                    'l' => print_length = true,
                    'g' => print_gc = true,
                    'G' => print_gc_skew = true,
                    'H' => print_header = true,
                    'q' => print_avg_qual = true,
                    'Q' => no_qual = true,
                    'f' => print_file = true,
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
                    _ => return Err(FastpathError::Fallback),
                }
            }
        }
    }

    validate_files_and_output(&files, &global.out_file, global.skip_file_check)?;
    Ok(Fx2TabOpts {
        global,
        only_id,
        only_name,
        print_length,
        print_gc,
        print_gc_skew,
        print_header,
        print_avg_qual,
        q_base,
        no_qual,
        print_file,
        basename,
        files,
    })
}

const fn build_base_pack_lut() -> [u64; 256] {
    let mut lut = [0u64; 256];
    lut[b'a' as usize] = 1u64 << 0;
    lut[b'A' as usize] = 1u64 << 0;
    lut[b't' as usize] = 1u64 << 16;
    lut[b'T' as usize] = 1u64 << 16;
    lut[b'u' as usize] = 1u64 << 16;
    lut[b'U' as usize] = 1u64 << 16;
    lut[b'c' as usize] = 1u64 << 32;
    lut[b'C' as usize] = 1u64 << 32;
    lut[b'g' as usize] = 1u64 << 48;
    lut[b'G' as usize] = 1u64 << 48;
    lut
}

const BASE_PACK_LUT: [u64; 256] = build_base_pack_lut();

#[inline]
fn count_acgt_swar(seq: &[u8]) -> (u64, u64, u64, u64) {
    let mut g = 0u64;
    let mut c = 0u64;
    let mut a = 0u64;
    let mut t = 0u64;
    // Process in chunks of <= 60,000 bytes so 16-bit packed lanes never overflow
    for block in seq.chunks(60000) {
        let mut s0 = 0u64;
        let mut s1 = 0u64;
        let mut s2 = 0u64;
        let mut s3 = 0u64;
        let quads = block.chunks_exact(4);
        let rem = quads.remainder();
        for q in quads {
            s0 += BASE_PACK_LUT[q[0] as usize];
            s1 += BASE_PACK_LUT[q[1] as usize];
            s2 += BASE_PACK_LUT[q[2] as usize];
            s3 += BASE_PACK_LUT[q[3] as usize];
        }
        for &b in rem {
            s0 += BASE_PACK_LUT[b as usize];
        }
        let s = s0 + s1 + s2 + s3;
        a += s & 0xffff;
        t += (s >> 16) & 0xffff;
        c += (s >> 32) & 0xffff;
        g += (s >> 48) & 0xffff;
    }
    (g, c, a, t)
}

#[inline]
fn write_tab_f64_2<W: Write>(out: &mut W, val: f64, ibuf: &mut itoa::Buffer) -> std::io::Result<()> {
    if val.is_finite() && (0.0..=100.0).contains(&val) {
        let scaled = val * 100.0;
        let nearest = scaled.round();
        // Proven identical to IEEE round-half-to-even decimal formatting whenever away from midpoint .xx5
        if (scaled - nearest).abs() < 0.4999 {
            let v = nearest as u32;
            let whole = v / 100;
            let frac = v % 100;
            out.write_all(b"\t")?;
            out.write_all(ibuf.format(whole).as_bytes())?;
            let frac_bytes = [b'.', b'0' + (frac / 10) as u8, b'0' + (frac % 10) as u8];
            return out.write_all(&frac_bytes);
        }
    }
    write!(out, "\t{:.2}", val)
}

pub fn run_fx2tab(args: &[String]) -> Result<(), FastpathError> {
    let opts = parse_fx2tab_args(args)?;
    let mut out = OutputWriter::open(&opts.global.out_file, opts.global.compress_level)?;
    let qual_map = build_qual_map();

    if opts.print_header {
        if opts.only_name {
            if opts.only_id {
                out.write_all(b"#id")?;
            } else {
                out.write_all(b"#name")?;
            }
        } else if opts.only_id {
            if opts.no_qual {
                out.write_all(b"#id\tseq")?;
            } else {
                out.write_all(b"#id\tseq\tqual")?;
            }
        } else if opts.no_qual {
            out.write_all(b"#name\tseq")?;
        } else {
            out.write_all(b"#name\tseq\tqual")?;
        }
        if opts.print_length {
            out.write_all(b"\tlength")?;
        }
        if opts.print_gc {
            out.write_all(b"\tGC")?;
        }
        if opts.print_gc_skew {
            out.write_all(b"\tGC-Skew")?;
        }
        if opts.print_avg_qual {
            out.write_all(b"\tavg.qual")?;
        }
        out.write_all(b"\n")?;
    }

    let mut itoa_buf = itoa::Buffer::new();
    let allow_pipeline = opts.files.len() == 1;
    for path in &opts.files {
        let display_file = if opts.print_file {
            if opts.basename {
                Path::new(path)
                    .file_name()
                    .and_then(|s| s.to_str())
                    .unwrap_or(path)
                    .to_string()
            } else {
                path.clone()
            }
        } else {
            String::new()
        };

        let mut input = FastInput::open(path, allow_pipeline)?;
        scan_fastx(
            &mut input,
            opts.global.alphabet,
            opts.global.alphabet_guess_seq_length,
            |rec, _| {
                let name = if opts.only_id { rec.id() } else { rec.name };
                out.write_all(name)?;
                if !opts.only_name {
                    out.write_all(b"\t")?;
                    out.write_all(rec.seq)?;
                    if !opts.no_qual {
                        out.write_all(b"\t")?;
                        out.write_all(rec.qual)?;
                    }
                }
                if opts.print_length {
                    out.write_all(b"\t")?;
                    out.write_all(itoa_buf.format(rec.seq.len()).as_bytes())?;
                }
                if opts.print_gc || opts.print_gc_skew {
                    let (g, c, a, t) = count_acgt_swar(rec.seq);
                    if opts.print_gc {
                        let gc = ((g + c) as f64) / ((g + c + a + t) as f64) * 100.0;
                        write_tab_f64_2(&mut out, gc, &mut itoa_buf)?;
                    }
                    if opts.print_gc_skew {
                        let skew = ((g as i64 - c as i64) as f64) / ((g + c) as f64) * 100.0;
                        write!(out, "\t{:.2}", skew)?;
                    }
                }
                if opts.print_avg_qual {
                    let avg = if rec.qual.is_empty() {
                        0.0
                    } else if rec.qual.len() < 1024 {
                        let mut sum = 0.0f64;
                        for &b in rec.qual {
                            let q = (b as i32) - opts.q_base;
                            if !(0..256).contains(&q) {
                                return Err(FastpathError::Fallback);
                            }
                            sum += qual_map[q as usize];
                        }
                        -10.0 * (sum / (rec.qual.len() as f64)).log10()
                    } else {
                        let mut qhist = [0u64; 256];
                        count_bytes_hist(rec.qual, &mut qhist);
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
                        -10.0 * (sum / (rec.qual.len() as f64)).log10()
                    };
                    write!(out, "\t{:.2}", avg)?;
                }
                if opts.print_file {
                    out.write_all(b"\t")?;
                    out.write_all(display_file.as_bytes())?;
                }
                out.write_all(b"\n")?;
                Ok(())
            },
        )?;
    }

    out.finish()
}
