#!/usr/bin/env python3
"""Differential byte-for-byte parity suite for KishuSeq vs stock SeqKit v2.14.0."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import os
import subprocess
import sys
import tempfile
from pathlib import Path


def run_cmd(
    binary: str,
    args: list[str],
    env_extra: dict[str, str] | None = None,
) -> tuple[int, bytes, bytes]:
    env = os.environ.copy()
    env.pop("KISHUSEQ_FORCE_UPSTREAM", None)
    if env_extra:
        env.update(env_extra)
    proc = subprocess.run(
        [binary] + args,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        env=env,
    )
    return proc.returncode, proc.stdout, proc.stderr


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()[:16]


def compare_bytes(label: str, stock_bytes: bytes, kishu_bytes: bytes) -> bool:
    if stock_bytes == kishu_bytes:
        return True
    print(
        f"FAIL [{label}]: byte mismatch "
        f"(stock len={len(stock_bytes)} sha={sha256(stock_bytes)}, "
        f"kishu len={len(kishu_bytes)} sha={sha256(kishu_bytes)})",
        file=sys.stderr,
    )
    # Show first differing offset
    n = min(len(stock_bytes), len(kishu_bytes))
    diff_pos = n
    for i in range(n):
        if stock_bytes[i] != kishu_bytes[i]:
            diff_pos = i
            break
    s_ctx = stock_bytes[max(0, diff_pos - 40) : diff_pos + 120]
    k_ctx = kishu_bytes[max(0, diff_pos - 40) : diff_pos + 120]
    print(f"  first diff at byte {diff_pos}:", file=sys.stderr)
    print(f"  stock: {s_ctx!r}", file=sys.stderr)
    print(f"  kishu: {k_ctx!r}", file=sys.stderr)
    return False


def build_synthetic_fixtures(td: Path) -> dict[str, Path]:
    """Create deterministic synthetic FASTA, FASTQ, and gzip fixtures with edge cases."""
    fq_plain = td / "synth.fq"
    fq_lines = [
        "@read_b desc alpha\nACGTACGTACGT\n+\nIIIIIIIIIIII\n",
        "@read_a desc beta\nAAAACCCCGGGGTTTT\n+\nFFFFFFFFFFFFFFFF\n",
        "@read_c dup_revcom_of_b\nACGTACGTACGT\n+\nHHHHHHHHHHHH\n",
        "@read_d mixed_case_and_gaps\nacgt-TGCA.nnACGT\n+\nIIIIIIIIIIIIIIII\n",
        "@read_e same_len_tie_1\nTTTTTTTTGGGG\n+\n555555555555\n",
        "@read_f same_len_tie_2\nCCCCCCCCAAAA\n+\n############\n",
        "@read_g dup_seq_of_e_revcom\nCCCCAAAAAAAA\n+\nIIIIIIIIIIII\n",
    ]
    fq_plain.write_text("".join(fq_lines), encoding="ascii")

    fq_gz = td / "synth.fq.gz"
    with gzip.open(fq_gz, "wb") as gz:
        gz.write(fq_plain.read_bytes())

    fa_plain = td / "synth.fa"
    fa_lines = [
        ">contig_2 second contig\n",
        "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n",
        "TTTTGGGGCCCCAAAA\n",
        ">contig_1 first contig\n",
        "acgtNNacgt--acgt..ACGT\n",
        ">contig_3 same_len_as_1\n",
        "GGGGCCCCAAAATTTTGGCCAA\n",
        ">contig_4 longest\n",
        ("ATGC" * 35) + "\n",
    ]
    fa_plain.write_text("".join(fa_lines), encoding="ascii")

    fa_gz = td / "synth.fa.gz"
    with gzip.open(fa_gz, "wb") as gz:
        gz.write(fa_plain.read_bytes())

    # Multi-member gzip file (2 concatenated gzip streams)
    fq_multi_gz = td / "synth_multi.fq.gz"
    part1 = gzip.compress("".join(fq_lines[:3]).encode("ascii"))
    part2 = gzip.compress("".join(fq_lines[3:]).encode("ascii"))
    fq_multi_gz.write_bytes(part1 + part2)

    return {
        "fq_plain": fq_plain,
        "fq_gz": fq_gz,
        "fa_plain": fa_plain,
        "fa_gz": fa_gz,
        "fq_multi_gz": fq_multi_gz,
    }


def check_stdout_case(
    label: str,
    stock_bin: str,
    kishu_bin: str,
    args: list[str],
    also_check_force_upstream: bool = True,
) -> bool:
    rc_s, out_s, err_s = run_cmd(stock_bin, args)
    rc_k, out_k, err_k = run_cmd(kishu_bin, args)
    if rc_s != rc_k:
        print(
            f"FAIL [{label}]: exit code mismatch (stock={rc_s}, kishu={rc_k})\n"
            f"  stock stderr: {err_s.decode(errors='replace')}\n"
            f"  kishu stderr: {err_k.decode(errors='replace')}",
            file=sys.stderr,
        )
        return False
    if not compare_bytes(label, out_s, out_k):
        return False

    if also_check_force_upstream:
        rc_u, out_u, err_u = run_cmd(
            kishu_bin, args, env_extra={"KISHUSEQ_FORCE_UPSTREAM": "1"}
        )
        if rc_u != rc_s:
            print(
                f"FAIL [{label} FORCE_UPSTREAM]: exit code mismatch "
                f"(stock={rc_s}, upstream={rc_u})\n"
                f"  stderr: {err_u.decode(errors='replace')}",
                file=sys.stderr,
            )
            return False
        if not compare_bytes(f"{label} [FORCE_UPSTREAM]", out_s, out_u):
            return False

    return True


def check_outfile_case(
    label: str,
    stock_bin: str,
    kishu_bin: str,
    base_args: list[str],
    td: Path,
    suffix: str = ".out",
    is_gzip_out: bool = False,
    kishu_extra_args: list[str] | None = None,
    also_check_force_upstream: bool = True,
) -> bool:
    safe = label.replace(" ", "_").replace("/", "_")
    out_s_path = td / f"{safe}_stock{suffix}"
    out_k_path = td / f"{safe}_kishu{suffix}"
    out_u_path = td / f"{safe}_up{suffix}"

    args_s = base_args[:-1] + ["-o", str(out_s_path), base_args[-1]]
    args_k = (
        base_args[:-1]
        + (kishu_extra_args or [])
        + ["-o", str(out_k_path), base_args[-1]]
    )

    rc_s, _, err_s = run_cmd(stock_bin, args_s)
    rc_k, _, err_k = run_cmd(kishu_bin, args_k)
    if rc_s != rc_k:
        print(
            f"FAIL [{label}]: exit code mismatch (stock={rc_s}, kishu={rc_k})\n"
            f"  stock stderr: {err_s.decode(errors='replace')}\n"
            f"  kishu stderr: {err_k.decode(errors='replace')}",
            file=sys.stderr,
        )
        return False

    raw_s = out_s_path.read_bytes()
    raw_k = out_k_path.read_bytes()
    if is_gzip_out:
        raw_s = gzip.decompress(raw_s)
        raw_k = gzip.decompress(raw_k)

    if not compare_bytes(label, raw_s, raw_k):
        return False

    if also_check_force_upstream and not kishu_extra_args:
        args_u = base_args[:-1] + ["-o", str(out_u_path), base_args[-1]]
        rc_u, _, err_u = run_cmd(
            kishu_bin, args_u, env_extra={"KISHUSEQ_FORCE_UPSTREAM": "1"}
        )
        if rc_u != rc_s:
            print(
                f"FAIL [{label} FORCE_UPSTREAM]: exit code mismatch "
                f"(stock={rc_s}, upstream={rc_u})\n"
                f"  stderr: {err_u.decode(errors='replace')}",
                file=sys.stderr,
            )
            return False
        raw_u = out_u_path.read_bytes()
        if is_gzip_out:
            raw_u = gzip.decompress(raw_u)
        if not compare_bytes(f"{label} [FORCE_UPSTREAM]", raw_s, raw_u):
            return False

    return True


def main() -> int:
    parser = argparse.ArgumentParser(description="KishuSeq differential parity suite")
    parser.add_argument("--kishuseq", required=True, help="Path to kishuseq binary")
    parser.add_argument(
        "--stock",
        default="",
        help="Path to pinned stock seqkit v2.14.0 binary (defaults to kishuseq with KISHUSEQ_FORCE_UPSTREAM=1)",
    )
    parser.add_argument(
        "--fixtures-dir",
        default="",
        help="Optional directory with Canidae DNA fixtures (reads_long.fastq.gz, reads_short.fastq.gz, genome_4c.fa, genome_4c.fa.gz)",
    )
    parser.add_argument(
        "--repo-tests-dir",
        default="",
        help="Optional path to repo tests/ directory (hairpin.fa, hairpin.fa.gz, Illimina1.8.fq.gz)",
    )
    args = parser.parse_args()

    kishu_bin = str(Path(args.kishuseq).resolve())
    stock_bin = str(Path(args.stock).resolve()) if args.stock else kishu_bin
    stock_env = None if args.stock else {"KISHUSEQ_FORCE_UPSTREAM": "1"}

    passed = 0
    failed = 0

    def record(ok: bool, name: str) -> None:
        nonlocal passed, failed
        if ok:
            passed += 1
            print(f"PASS: {name}")
        else:
            failed += 1

    with tempfile.TemporaryDirectory(prefix="kishuseq_parity_") as tmp:
        td = Path(tmp)

        # Wrapper when --stock is omitted: create thin shim script setting KISHUSEQ_FORCE_UPSTREAM=1
        if stock_env is not None:
            shim = td / "stock_shim.sh"
            shim.write_text(
                f"#!/bin/sh\nKISHUSEQ_FORCE_UPSTREAM=1 exec \"{kishu_bin}\" \"$@\"\n",
                encoding="ascii",
            )
            shim.chmod(0o755)
            stock_bin = str(shim)

        synth = build_synthetic_fixtures(td)

        # 1. Synthetic fixtures (full edge-case matrix)
        synth_cases: list[tuple[str, list[str]]] = [
            ("synth stats fq", ["stats", str(synth["fq_plain"])]),
            ("synth stats fq.gz", ["stats", str(synth["fq_gz"])]),
            ("synth stats multi.fq.gz", ["stats", str(synth["fq_multi_gz"])]),
            ("synth stats multi-file", ["stats", str(synth["fq_gz"]), str(synth["fa_plain"]), str(synth["fa_gz"])]),
            ("synth stats -T", ["stats", "-T", str(synth["fq_gz"]), str(synth["fa_gz"])]),
            ("synth stats -a", ["stats", "-a", str(synth["fq_gz"]), str(synth["fa_plain"])]),
            ("synth stats -a -T", ["stats", "-a", "-T", str(synth["fq_gz"]), str(synth["fa_gz"])]),
            ("synth stats -a -T -b", ["stats", "-a", "-T", "-b", str(synth["fq_gz"])]),
            ("synth fq2fa default", ["fq2fa", str(synth["fq_gz"])]),
            ("synth fq2fa -w 8", ["fq2fa", "-w", "8", str(synth["fq_gz"])]),
            ("synth seq -m 12", ["seq", "-m", "12", str(synth["fq_gz"])]),
            ("synth seq -M 12", ["seq", "-M", "12", str(synth["fq_gz"])]),
            ("synth seq -m 12 -M 16 -r -p", ["seq", "-m", "12", "-M", "16", "-r", "-p", str(synth["fq_gz"])]),
            ("synth seq -u", ["seq", "-u", str(synth["fq_gz"])]),
            ("synth seq -l", ["seq", "-l", str(synth["fq_gz"])]),
            ("synth seq -g -u -w 0 fa", ["seq", "-g", "-u", "-w", "0", str(synth["fa_plain"])]),
            ("synth seq -n -i", ["seq", "-n", "-i", str(synth["fq_gz"])]),
            ("synth seq -s", ["seq", "-s", str(synth["fa_plain"])]),
            ("synth fx2tab default fq", ["fx2tab", str(synth["fq_gz"])]),
            ("synth fx2tab default fa", ["fx2tab", str(synth["fa_plain"])]),
            ("synth fx2tab -n -l -g -H", ["fx2tab", "-n", "-l", "-g", "-H", str(synth["fq_gz"])]),
            ("synth fx2tab -n -i -l -g -q -H", ["fx2tab", "-n", "-i", "-l", "-g", "-q", "-H", str(synth["fq_gz"])]),
            ("synth rmdup default", ["rmdup", "--quiet", str(synth["fq_gz"])]),
            ("synth rmdup -n", ["rmdup", "--quiet", "-n", str(synth["fq_gz"])]),
            ("synth rmdup -s", ["rmdup", "--quiet", "-s", str(synth["fq_gz"])]),
            ("synth rmdup -s -i", ["rmdup", "--quiet", "-s", "-i", str(synth["fq_gz"])]),
            ("synth rmdup -s -P", ["rmdup", "--quiet", "-s", "-P", str(synth["fq_gz"])]),
            ("synth sort -l fq", ["sort", "--quiet", "-l", str(synth["fq_gz"])]),
            ("synth sort -l -r fq", ["sort", "--quiet", "-l", "-r", str(synth["fq_gz"])]),
            ("synth sort -n fq", ["sort", "--quiet", "-n", str(synth["fq_gz"])]),
            ("synth sort -n -r fq", ["sort", "--quiet", "-n", "-r", str(synth["fq_gz"])]),
            ("synth sort -s fa", ["sort", "--quiet", "-s", str(synth["fa_plain"])]),
            ("synth sort -l fa", ["sort", "--quiet", "-l", str(synth["fa_plain"])]),
            ("synth sort -2 -l plain fa", ["sort", "--quiet", "-2", "-l", str(synth["fa_plain"])]),
            # Upstream passthrough commands (verify 100% fallback compatibility)
            ("passthrough version", ["version"]),
            ("passthrough head -n 2", ["head", "-n", "2", str(synth["fq_gz"])]),
            ("passthrough grep -s -p AAAACCCC", ["grep", "-s", "-p", "AAAACCCC", str(synth["fq_gz"])]),
        ]

        for name, cmd_args in synth_cases:
            record(check_stdout_case(name, stock_bin, kishu_bin, cmd_args), name)

        # Gzip output parity (-o *.gz) + bounded-memory spill parity
        record(
            check_outfile_case(
                "synth fq2fa -o gz",
                stock_bin,
                kishu_bin,
                ["fq2fa", str(synth["fq_gz"])],
                td,
                suffix=".fa.gz",
                is_gzip_out=True,
            ),
            "synth fq2fa -o gz",
        )
        record(
            check_outfile_case(
                "synth rmdup -s --memory-budget 64B",
                stock_bin,
                kishu_bin,
                ["rmdup", "--quiet", "-s", str(synth["fq_gz"])],
                td,
                suffix=".fq",
                kishu_extra_args=["--memory-budget", "64B"],
                also_check_force_upstream=False,
            ),
            "synth rmdup -s --memory-budget 64B",
        )
        record(
            check_outfile_case(
                "synth sort -l --memory-budget 64B",
                stock_bin,
                kishu_bin,
                ["sort", "--quiet", "-l", str(synth["fq_gz"])],
                td,
                suffix=".fq",
                kishu_extra_args=["--memory-budget", "64B"],
                also_check_force_upstream=False,
            ),
            "synth sort -l --memory-budget 64B",
        )
        record(
            check_outfile_case(
                "synth sort -n -r --memory-budget 64B",
                stock_bin,
                kishu_bin,
                ["sort", "--quiet", "-n", "-r", str(synth["fq_gz"])],
                td,
                suffix=".fq",
                kishu_extra_args=["--memory-budget", "64B"],
                also_check_force_upstream=False,
            ),
            "synth sort -n -r --memory-budget 64B",
        )

        # 2. Optional repo tests/ fixtures (available in GitHub Actions CI)
        if args.repo_tests_dir:
            rdir = Path(args.repo_tests_dir)
            hairpin_fa = rdir / "hairpin.fa"
            hairpin_gz = rdir / "hairpin.fa.gz"
            illumina_gz = rdir / "Illimina1.8.fq.gz"
            repo_cases: list[tuple[str, list[str]]] = []
            if hairpin_fa.exists() and hairpin_gz.exists():
                repo_cases.extend([
                    ("repo stats hairpin", ["stats", str(hairpin_fa), str(hairpin_gz)]),
                    ("repo stats -a -T hairpin", ["stats", "-a", "-T", str(hairpin_fa), str(hairpin_gz)]),
                    ("repo seq -m 100 -r -p hairpin", ["seq", "-m", "100", "-r", "-p", str(hairpin_gz)]),
                    ("repo fx2tab -n -l -g -H hairpin", ["fx2tab", "-n", "-l", "-g", "-H", str(hairpin_gz)]),
                    ("repo rmdup -s hairpin", ["rmdup", "--quiet", "-s", str(hairpin_gz)]),
                    ("repo sort -l hairpin", ["sort", "--quiet", "-l", str(hairpin_gz)]),
                ])
            if illumina_gz.exists():
                repo_cases.extend([
                    ("repo stats -a -T illumina", ["stats", "-a", "-T", str(illumina_gz)]),
                    ("repo fq2fa illumina", ["fq2fa", str(illumina_gz)]),
                    ("repo seq -u -l-alt illumina", ["seq", "-u", "-r", "-p", str(illumina_gz)]),
                    ("repo fx2tab -n -l -g -q -H illumina", ["fx2tab", "-n", "-l", "-g", "-q", "-H", str(illumina_gz)]),
                    ("repo rmdup -n illumina", ["rmdup", "--quiet", "-n", str(illumina_gz)]),
                    ("repo sort -n illumina", ["sort", "--quiet", "-n", str(illumina_gz)]),
                ])
            for name, cmd_args in repo_cases:
                record(check_stdout_case(name, stock_bin, kishu_bin, cmd_args), name)

        # 3. Optional Canidae DNA fixtures (reads_long.fastq.gz, reads_short.fastq.gz, genome_4c.fa, genome_4c.fa.gz)
        if args.fixtures_dir:
            fdir = Path(args.fixtures_dir)
            canidae_files = [
                fdir / "reads_long.fastq.gz",
                fdir / "reads_short.fastq.gz",
                fdir / "genome_4c.fa",
                fdir / "genome_4c.fa.gz",
            ]
            missing = [str(p) for p in canidae_files if not p.exists()]
            if missing:
                print(f"ERROR: missing Canidae fixture(s): {missing}", file=sys.stderr)
                return 2

            rl, rs, gfa, ggz = [str(p) for p in canidae_files]

            # stats across all 4 files (aligned, -T, -a -T)
            for name, cmd_args in [
                ("canidae stats 4-file aligned", ["stats", rl, rs, gfa, ggz]),
                ("canidae stats -T 4-file", ["stats", "-T", rl, rs, gfa, ggz]),
                ("canidae stats -a -T 4-file", ["stats", "-a", "-T", rl, rs, gfa, ggz]),
                ("canidae stats -a aligned 4-file", ["stats", "-a", rl, rs, gfa, ggz]),
            ]:
                record(check_stdout_case(name, stock_bin, kishu_bin, cmd_args), name)

            # Per-file checks using -o files (avoids huge stdout buffers in Python)
            file_cases: list[tuple[str, list[str], str, bool, list[str] | None]] = [
                # fq2fa
                ("canidae fq2fa reads_short", ["fq2fa", rs], ".fa", False, None),
                ("canidae fq2fa reads_long", ["fq2fa", rl], ".fa", False, None),
                ("canidae fq2fa reads_short -w 60", ["fq2fa", "-w", "60", rs], ".fa", False, None),
                ("canidae fq2fa reads_short -o gz", ["fq2fa", rs], ".fa.gz", True, None),
                # seq
                ("canidae seq reads_long -m 4000 -r -p", ["seq", "-m", "4000", "-r", "-p", rl], ".fq", False, None),
                ("canidae seq reads_long -M 5000 -u", ["seq", "-M", "5000", "-u", rl], ".fq", False, None),
                ("canidae seq reads_short -l -r -p", ["seq", "-l", "-r", "-p", rs], ".fq", False, None),
                ("canidae seq genome_4c.fa -w 0 -u", ["seq", "-w", "0", "-u", gfa], ".fa", False, None),
                ("canidae seq genome_4c.fa.gz -r -p", ["seq", "-r", "-p", ggz], ".fa", False, None),
                # fx2tab
                ("canidae fx2tab reads_long -n -l -g -H", ["fx2tab", "-n", "-l", "-g", "-H", rl], ".tsv", False, None),
                ("canidae fx2tab reads_short -n -l -g -H", ["fx2tab", "-n", "-l", "-g", "-H", rs], ".tsv", False, None),
                ("canidae fx2tab genome_4c.fa -n -l -g -H", ["fx2tab", "-n", "-l", "-g", "-H", gfa], ".tsv", False, None),
                ("canidae fx2tab genome_4c.fa.gz -n -l -g -H", ["fx2tab", "-n", "-l", "-g", "-H", ggz], ".tsv", False, None),
                # rmdup
                ("canidae rmdup -n reads_short", ["rmdup", "--quiet", "-n", rs], ".fq", False, None),
                ("canidae rmdup -s reads_short", ["rmdup", "--quiet", "-s", rs], ".fq", False, None),
                ("canidae rmdup -n reads_long", ["rmdup", "--quiet", "-n", rl], ".fq", False, None),
                ("canidae rmdup -s reads_long", ["rmdup", "--quiet", "-s", rl], ".fq", False, None),
                ("canidae rmdup -s genome_4c.fa.gz", ["rmdup", "--quiet", "-s", ggz], ".fa", False, None),
                # sort
                ("canidae sort -l reads_short", ["sort", "--quiet", "-l", rs], ".fq", False, None),
                ("canidae sort -n reads_short", ["sort", "--quiet", "-n", rs], ".fq", False, None),
                ("canidae sort -l -r reads_long", ["sort", "--quiet", "-l", "-r", rl], ".fq", False, None),
                ("canidae sort -n -r reads_long", ["sort", "--quiet", "-n", "-r", rl], ".fq", False, None),
                ("canidae sort -l genome_4c.fa", ["sort", "--quiet", "-l", gfa], ".fa", False, None),
                ("canidae sort -l -r genome_4c.fa.gz", ["sort", "--quiet", "-l", "-r", ggz], ".fa", False, None),
                ("canidae sort -l reads_long --memory-budget 32M", ["sort", "--quiet", "-l", rl], ".fq", False, ["--memory-budget", "32M"]),
            ]

            for name, cmd_args, suffix, is_gz, extra in file_cases:
                record(
                    check_outfile_case(
                        name,
                        stock_bin,
                        kishu_bin,
                        cmd_args,
                        td,
                        suffix=suffix,
                        is_gzip_out=is_gz,
                        kishu_extra_args=extra,
                    ),
                    name,
                )

    print(f"\nParity summary: {passed} passed, {failed} failed (0 diffs required).")
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
