use std::env;
use std::num::NonZeroUsize;
use std::thread;

use crate::fastx::Alphabet;
use crate::io::FastpathError;

#[derive(Debug, Clone)]
pub struct GlobalConfig {
    pub alphabet: Option<Alphabet>,
    pub seq_type_explicit: bool,
    pub threads: usize,
    pub line_width: usize,
    pub line_width_changed: bool,
    pub out_file: String,
    pub quiet: bool,
    pub alphabet_guess_seq_length: usize,
    pub skip_file_check: bool,
    pub compress_level: i32,
}

impl Default for GlobalConfig {
    fn default() -> Self {
        let mut threads = thread::available_parallelism()
            .map(NonZeroUsize::get)
            .unwrap_or(4);
        if threads > 4 {
            threads = 4;
        }
        if let Ok(env_t) = env::var("SEQKIT_THREADS") {
            if let Ok(t) = env_t.parse::<usize>() {
                if t >= 1 {
                    threads = t;
                }
            }
        }
        Self {
            alphabet: None,
            seq_type_explicit: false,
            threads,
            line_width: 60,
            line_width_changed: false,
            out_file: "-".to_string(),
            quiet: false,
            alphabet_guess_seq_length: 10000,
            skip_file_check: false,
            compress_level: -1,
        }
    }
}

pub fn parse_byte_size(val: &str) -> Result<usize, FastpathError> {
    let s = val.trim();
    if s.is_empty() {
        return Err(FastpathError::Fallback);
    }
    let last = s.as_bytes()[s.len() - 1];
    let (num_str, mult): (&str, u64) = match last {
        b'b' | b'B' => (&s[..s.len() - 1], 1),
        b'k' | b'K' => (&s[..s.len() - 1], 1u64 << 10),
        b'm' | b'M' => (&s[..s.len() - 1], 1u64 << 20),
        b'g' | b'G' => (&s[..s.len() - 1], 1u64 << 30),
        b't' | b'T' => (&s[..s.len() - 1], 1u64 << 40),
        _ => (s, 1),
    };
    let n: f64 = num_str.trim().parse().map_err(|_| FastpathError::Fallback)?;
    if !n.is_finite() || n <= 0.0 {
        return Err(FastpathError::Fallback);
    }
    Ok((n * mult as f64) as usize)
}

fn parse_seq_type(val: &str) -> Result<(Option<Alphabet>, bool), FastpathError> {
    match val.to_ascii_lowercase().as_str() {
        "auto" => Ok((None, false)),
        "dna" => Ok((Some(Alphabet::Dna), true)),
        "rna" => Ok((Some(Alphabet::Rna), true)),
        "protein" => Ok((Some(Alphabet::Protein), true)),
        "unlimit" => Ok((Some(Alphabet::Unlimit), true)),
        _ => Err(FastpathError::Fallback),
    }
}

/// Helper to consume a flag's value from either `--flag=val`, `-fval`, or next argv element.
pub struct ArgCursor<'a> {
    args: &'a [String],
    idx: usize,
    after_double_dash: bool,
}

impl<'a> ArgCursor<'a> {
    pub fn new(args: &'a [String]) -> Self {
        Self {
            args,
            idx: 0,
            after_double_dash: false,
        }
    }

    pub fn next_token(&mut self) -> Option<&'a str> {
        if self.idx >= self.args.len() {
            return None;
        }
        let s = self.args[self.idx].as_str();
        self.idx += 1;
        Some(s)
    }

    pub fn is_after_double_dash(&self) -> bool {
        self.after_double_dash
    }

    pub fn set_after_double_dash(&mut self) {
        self.after_double_dash = true;
    }

    pub fn next_value(&mut self) -> Result<&'a str, FastpathError> {
        self.next_token().ok_or(FastpathError::Fallback)
    }
}

/// Try to parse a shared global flag (`--threads`, `-j`, `-w`, `-o`, `-t`, `--quiet`, etc.).
/// Returns `Ok(true)` if consumed as a global flag, `Ok(false)` if not a global flag.
pub fn try_parse_global_long(
    name: &str,
    inline_val: Option<&str>,
    cursor: &mut ArgCursor<'_>,
    cfg: &mut GlobalConfig,
) -> Result<bool, FastpathError> {
    let mut take_val = || -> Result<&str, FastpathError> {
        if let Some(v) = inline_val {
            Ok(v)
        } else {
            cursor.next_value()
        }
    };
    match name {
        "seq-type" => {
            let v = take_val()?;
            let (ab, explicit) = parse_seq_type(v)?;
            cfg.alphabet = ab;
            cfg.seq_type_explicit = explicit;
            Ok(true)
        }
        "threads" => {
            let v: usize = take_val()?.parse().map_err(|_| FastpathError::Fallback)?;
            if v == 0 || v >= 1000 {
                return Err(FastpathError::Fallback);
            }
            cfg.threads = v;
            Ok(true)
        }
        "line-width" => {
            let v: i64 = take_val()?.parse().map_err(|_| FastpathError::Fallback)?;
            if v < 0 {
                return Err(FastpathError::Fallback);
            }
            cfg.line_width = v as usize;
            cfg.line_width_changed = true;
            Ok(true)
        }
        "out-file" => {
            cfg.out_file = take_val()?.to_string();
            Ok(true)
        }
        "quiet" => {
            if let Some(v) = inline_val {
                cfg.quiet = parse_bool_str(v)?;
            } else {
                cfg.quiet = true;
            }
            Ok(true)
        }
        "alphabet-guess-seq-length" => {
            let v: i64 = take_val()?.parse().map_err(|_| FastpathError::Fallback)?;
            if v < 0 || (v > 0 && v < 1000) {
                return Err(FastpathError::Fallback);
            }
            cfg.alphabet_guess_seq_length = v as usize;
            Ok(true)
        }
        "skip-file-check" => {
            if let Some(v) = inline_val {
                cfg.skip_file_check = parse_bool_str(v)?;
            } else {
                cfg.skip_file_check = true;
            }
            Ok(true)
        }
        "compress-level" => {
            let v: i32 = take_val()?.parse().map_err(|_| FastpathError::Fallback)?;
            cfg.compress_level = v;
            Ok(true)
        }
        // Explicitly unsupported global flags -> fallback to Go
        "id-regexp" | "id-ncbi" | "infile-list" | "help" => Err(FastpathError::Fallback),
        _ => Ok(false),
    }
}

pub fn try_parse_global_short(
    ch: char,
    rest: &str,
    cursor: &mut ArgCursor<'_>,
    cfg: &mut GlobalConfig,
) -> Result<(bool, bool), FastpathError> {
    // Returns (matched, consumed_rest)
    let mut take_val = || -> Result<(&str, bool), FastpathError> {
        if !rest.is_empty() {
            Ok((rest, true))
        } else {
            Ok((cursor.next_value()?, false))
        }
    };
    match ch {
        't' => {
            let (v, used) = take_val()?;
            let (ab, explicit) = parse_seq_type(v)?;
            cfg.alphabet = ab;
            cfg.seq_type_explicit = explicit;
            Ok((true, used))
        }
        'j' => {
            let (v, used) = take_val()?;
            let t: usize = v.parse().map_err(|_| FastpathError::Fallback)?;
            if t == 0 || t >= 1000 {
                return Err(FastpathError::Fallback);
            }
            cfg.threads = t;
            Ok((true, used))
        }
        'w' => {
            let (v, used) = take_val()?;
            let w: i64 = v.parse().map_err(|_| FastpathError::Fallback)?;
            if w < 0 {
                return Err(FastpathError::Fallback);
            }
            cfg.line_width = w as usize;
            cfg.line_width_changed = true;
            Ok((true, used))
        }
        'o' => {
            let (v, used) = take_val()?;
            cfg.out_file = v.to_string();
            Ok((true, used))
        }
        'X' | 'h' => Err(FastpathError::Fallback),
        _ => Ok((false, false)),
    }
}

pub fn parse_bool_str(s: &str) -> Result<bool, FastpathError> {
    match s.to_ascii_lowercase().as_str() {
        "true" | "1" | "t" => Ok(true),
        "false" | "0" | "f" => Ok(false),
        _ => Err(FastpathError::Fallback),
    }
}

pub fn validate_files_and_output(
    files: &[String],
    out_file: &str,
    skip_file_check: bool,
) -> Result<(), FastpathError> {
    if files.is_empty() {
        // Stdin "-" -> fallback to upstream Go
        return Err(FastpathError::Fallback);
    }
    for f in files {
        if f == "-" {
            return Err(FastpathError::Fallback);
        }
        if !std::path::Path::new(f).exists() {
            return Err(FastpathError::Fallback);
        }
        if !skip_file_check && crate::io::check_same_file(f, out_file)? {
            return Err(FastpathError::Fallback);
        }
    }
    // Check output compression suffix
    let lower = out_file.to_ascii_lowercase();
    if lower.ends_with(".xz")
        || lower.ends_with(".zst")
        || lower.ends_with(".bz2")
        || lower.ends_with(".lz4")
    {
        return Err(FastpathError::Fallback);
    }
    Ok(())
}
