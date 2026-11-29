use std::io::Write;

use crate::cli::{
    try_parse_global_long, try_parse_global_short, validate_files_and_output, ArgCursor,
    GlobalConfig,
};
use crate::fastx::{scan_fastx, write_wrapped};
use crate::io::{FastInput, FastpathError, OutputWriter};

pub fn run_fq2fa(args: &[String]) -> Result<(), FastpathError> {
    let mut global = GlobalConfig::default();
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
            return Err(FastpathError::Fallback);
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
                return Err(FastpathError::Fallback);
            }
        }
    }

    validate_files_and_output(&files, &global.out_file, global.skip_file_check)?;
    // Upstream fq2fa.go: if !config.LineWidthChanged { lineWidth = 0 }
    let line_width = if global.line_width_changed {
        global.line_width
    } else {
        0
    };

    let mut out = OutputWriter::open(&global.out_file, global.compress_level)?;
    let allow_pipeline = files.len() == 1;
    for path in &files {
        let mut input = FastInput::open(path, allow_pipeline)?;
        scan_fastx(
            &mut input,
            global.alphabet,
            global.alphabet_guess_seq_length,
            |rec, _| {
                out.write_all(b">")?;
                out.write_all(rec.name)?;
                out.write_all(b"\n")?;
                write_wrapped(&mut out, rec.seq, line_width)?;
                out.write_all(b"\n")?;
                Ok(())
            },
        )?;
    }

    out.finish()
}
