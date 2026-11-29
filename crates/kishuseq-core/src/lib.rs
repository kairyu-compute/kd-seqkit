pub mod cli;
pub mod fastx;
pub mod fq2fa;
pub mod fx2tab;
pub mod io;
pub mod rmdup;
pub mod seq;
pub mod sort;
pub mod stats;

use std::ffi::CStr;
use std::os::raw::{c_char, c_int};

use crate::io::FastpathError;

pub const FALLBACK_CODE: i32 = -2;

pub fn dispatch_args(args: &[String]) -> i32 {
    if args.len() < 2 {
        return FALLBACK_CODE;
    }
    let subcmd = args[1].as_str();
    let rest = &args[2..];

    let result = match subcmd {
        "stats" | "stat" => stats::run_stats(rest),
        "fq2fa" => fq2fa::run_fq2fa(rest),
        "seq" => seq::run_seq(rest),
        "fx2tab" => fx2tab::run_fx2tab(rest),
        "rmdup" => rmdup::run_rmdup(rest),
        "sort" => sort::run_sort(rest),
        _ => Err(FastpathError::Fallback),
    };

    match result {
        Ok(()) => 0,
        Err(FastpathError::Fallback) => FALLBACK_CODE,
        Err(FastpathError::Runtime(msg)) => {
            eprintln!("[ERRO] {}", msg);
            1
        }
    }
}

/// C ABI entrypoint invoked by `seqkit/fastpath_cgo.go` before upstream `cmd.Execute()`.
/// Returns:
///   -2 : command or flags not handled by Rust fast path (fall back to upstream Go SeqKit)
///    0 : completed successfully in Rust fast path
///   >0 : runtime error occurred in Rust fast path
#[no_mangle]
pub unsafe extern "C" fn kishuseq_try_fastpath(
    argc: c_int,
    argv: *const *const c_char,
) -> c_int {
    if argc <= 1 || argv.is_null() {
        return FALLBACK_CODE;
    }
    let res = std::panic::catch_unwind(|| {
        let mut args = Vec::with_capacity(argc as usize);
        for i in 0..(argc as usize) {
            let ptr = *argv.add(i);
            if ptr.is_null() {
                return FALLBACK_CODE;
            }
            match CStr::from_ptr(ptr).to_str() {
                Ok(s) => args.push(s.to_string()),
                Err(_) => return FALLBACK_CODE,
            }
        }
        dispatch_args(&args)
    });

    match res {
        Ok(code) => code as c_int,
        Err(_) => FALLBACK_CODE,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fastx::{guess_alphabet, parse_id, Alphabet};
    use crate::stats::{humanize_f64, humanize_u64, mathutil_round};
    use std::fs;
    use std::path::PathBuf;

    fn temp_path(name: &str) -> PathBuf {
        let pid = std::process::id();
        let ts = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        std::env::temp_dir().join(format!("kishuseq_test_{}_{}_{}", pid, ts, name))
    }

    #[test]
    fn test_guess_alphabet_and_id() {
        assert_eq!(guess_alphabet(b"ACGTNacgt", 10000), Alphabet::Dna);
        assert_eq!(guess_alphabet(b"ACGUNacgu", 10000), Alphabet::Rna);
        assert_eq!(guess_alphabet(b"ACDEFGHIKLMNPQRSTVWY", 10000), Alphabet::Protein);
        assert_eq!(guess_alphabet(b"", 10000), Alphabet::Unlimit);
        assert_eq!(parse_id(b"read1 desc text"), b"read1");
        assert_eq!(parse_id(b"read2\tmore"), b"read2");
        assert_eq!(parse_id(b"read3"), b"read3");
    }

    #[test]
    fn test_rounding_and_humanize() {
        assert_eq!(mathutil_round(150.04, 1), 150.0);
        assert_eq!(mathutil_round(150.05, 1), 150.1);
        assert_eq!(mathutil_round(49.984, 2), 49.98);
        assert_eq!(mathutil_round(49.985, 2), 49.99);
        assert_eq!(humanize_u64(125000), "125,000");
        assert_eq!(humanize_u64(4), "4");
        assert_eq!(humanize_f64(5000000.0), "5,000,000");
        assert_eq!(humanize_f64(5494.2), "5,494.2");
        assert_eq!(humanize_f64(49.98), "49.98");
        // Verify Rust {:.0} uses IEEE round-half-to-even matching Go fmt.Fprintf("%.0f")
        assert_eq!(format!("{:.0}", 1.5f64), "2");
        assert_eq!(format!("{:.0}", 2.5f64), "2");
        assert_eq!(format!("{:.0}", 3.5f64), "4");
    }

    #[test]
    fn test_dispatch_fallback_on_unknown_command_or_flag() {
        assert_eq!(
            dispatch_args(&["kishuseq".into(), "grep".into(), "-p".into(), "AAA".into()]),
            FALLBACK_CODE
        );
        assert_eq!(
            dispatch_args(&["kishuseq".into(), "stats".into(), "--help".into()]),
            FALLBACK_CODE
        );
    }

    #[test]
    fn test_end_to_end_fastq_commands_and_spill_modes() {
        let fq_in = temp_path("in.fq");
        let fq_data = concat!(
            "@r1 first read\n",
            "ACGTACGT\n",
            "+\n",
            "IIIIIIII\n",
            "@r2 duplicate revcom of r1\n",
            "ACGTACGT\n",
            "+\n",
            "FFFFFFFF\n",
            "@r3 longer read\n",
            "AAAACCCCGGGGTTTT\n",
            "+\n",
            "IIIIIIIIIIIIIIII\n",
            "@r4 short\n",
            "ATGC\n",
            "+\n",
            "IIII\n",
        );
        fs::write(&fq_in, fq_data).unwrap();

        // stats -a -T
        let stats_out = temp_path("stats.tsv");
        let rc = dispatch_args(&[
            "kishuseq".into(),
            "stats".into(),
            "-a".into(),
            "-T".into(),
            "-o".into(),
            stats_out.to_str().unwrap().into(),
            fq_in.to_str().unwrap().into(),
        ]);
        assert_eq!(rc, 0);
        let stats_txt = fs::read_to_string(&stats_out).unwrap();
        assert!(stats_txt.contains("\tFASTQ\tDNA\t4\t36\t4\t9.0\t16\t"));

        // fq2fa
        let fa_out = temp_path("out.fa");
        let rc = dispatch_args(&[
            "kishuseq".into(),
            "fq2fa".into(),
            "-o".into(),
            fa_out.to_str().unwrap().into(),
            fq_in.to_str().unwrap().into(),
        ]);
        assert_eq!(rc, 0);
        let fa_txt = fs::read_to_string(&fa_out).unwrap();
        assert!(fa_txt.starts_with(">r1 first read\nACGTACGT\n"));

        // seq -m 8 -r -p
        let seq_out = temp_path("seq.fq");
        let rc = dispatch_args(&[
            "kishuseq".into(),
            "seq".into(),
            "-m".into(),
            "8".into(),
            "-r".into(),
            "-p".into(),
            "-o".into(),
            seq_out.to_str().unwrap().into(),
            fq_in.to_str().unwrap().into(),
        ]);
        assert_eq!(rc, 0);
        let seq_txt = fs::read_to_string(&seq_out).unwrap();
        assert!(!seq_txt.contains("@r4"));
        assert!(seq_txt.contains("AAAACCCCGGGGTTTT")); // palindrome revcom!

        // fx2tab -n -l -g -H
        let tab_out = temp_path("tab.tsv");
        let rc = dispatch_args(&[
            "kishuseq".into(),
            "fx2tab".into(),
            "-n".into(),
            "-l".into(),
            "-g".into(),
            "-H".into(),
            "-o".into(),
            tab_out.to_str().unwrap().into(),
            fq_in.to_str().unwrap().into(),
        ]);
        assert_eq!(rc, 0);
        let tab_txt = fs::read_to_string(&tab_out).unwrap();
        assert!(tab_txt.starts_with("#name\tlength\tGC\n"));
        assert!(tab_txt.contains("r3 longer read\t16\t50.00\n"));

        // rmdup -s (both in-memory and partitioned --memory-budget)
        let rmdup_mem = temp_path("rmdup_mem.fq");
        let rmdup_spill = temp_path("rmdup_spill.fq");
        assert_eq!(
            dispatch_args(&[
                "kishuseq".into(),
                "rmdup".into(),
                "-s".into(),
                "--quiet".into(),
                "-o".into(),
                rmdup_mem.to_str().unwrap().into(),
                fq_in.to_str().unwrap().into(),
            ]),
            0
        );
        assert_eq!(
            dispatch_args(&[
                "kishuseq".into(),
                "rmdup".into(),
                "-s".into(),
                "--quiet".into(),
                "--memory-budget".into(),
                "1K".into(),
                "-o".into(),
                rmdup_spill.to_str().unwrap().into(),
                fq_in.to_str().unwrap().into(),
            ]),
            0
        );
        assert_eq!(fs::read(&rmdup_mem).unwrap(), fs::read(&rmdup_spill).unwrap());
        let rmdup_txt = fs::read_to_string(&rmdup_mem).unwrap();
        assert!(rmdup_txt.contains("@r1"));
        assert!(!rmdup_txt.contains("@r2"));

        // sort -l (both in-memory and external-spill --memory-budget)
        let sort_mem = temp_path("sort_mem.fq");
        let sort_spill = temp_path("sort_spill.fq");
        assert_eq!(
            dispatch_args(&[
                "kishuseq".into(),
                "sort".into(),
                "-l".into(),
                "--quiet".into(),
                "-o".into(),
                sort_mem.to_str().unwrap().into(),
                fq_in.to_str().unwrap().into(),
            ]),
            0
        );
        assert_eq!(
            dispatch_args(&[
                "kishuseq".into(),
                "sort".into(),
                "-l".into(),
                "--quiet".into(),
                "--memory-budget".into(),
                "32B".into(),
                "-o".into(),
                sort_spill.to_str().unwrap().into(),
                fq_in.to_str().unwrap().into(),
            ]),
            0
        );
        assert_eq!(fs::read(&sort_mem).unwrap(), fs::read(&sort_spill).unwrap());
        let sort_txt = fs::read_to_string(&sort_mem).unwrap();
        assert!(sort_txt.starts_with("@r4 short\n"));

        for p in [
            fq_in, stats_out, fa_out, seq_out, tab_out, rmdup_mem, rmdup_spill, sort_mem,
            sort_spill,
        ] {
            let _ = fs::remove_file(p);
        }
    }
}
