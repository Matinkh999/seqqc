"""Run every check and save the evidence in docs/results/.

Tests, command-line checks and a benchmark on two generated files:

    python scripts/run_all_checks.py

With real datasets (each FASTQ file with the *_fastqc.zip that FastQC wrote for THAT file):

    python scripts/run_all_checks.py --fastq data/a.fastq.gz --fastqc data/a_fastqc.zip --bench-files data/small.fastq.gz data/big.fastq.gz

docs/results/ then holds only the current evidence (add it to the repository):
    RESULTS.md                  one page that sums everything up
    pytest_output.txt           the full output of  python -m pytest -v
    cli_checks.txt              every seqqc command that was tried, with its output and exit code
    benchmark.md, benchmark_runs.csv      system, summary and every single run
    <name>_report.md, <name>_checks.csv, <name>_details.csv      the comparison with FastQC, per dataset
    <name>.fastq.gz, <name>_fastqc_output.zip      copies of the compared data (too big FASTQ: SHA-256 only)
Temporary output of the commands goes to a temporary folder, not into the repository.
"""

import argparse
import gzip
import hashlib
import os
import platform
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from seqqc import __version__  # noqa: E402
from seqqc.benchmark import system_info  # noqa: E402

RUN_SEQQC = [sys.executable, str(ROOT / "scripts" / "run_seqqc.py")]
DATA = "tests/data"
SAMPLE = f"{DATA}/sample_dna_reads.fastq"
COMPARISON_FILES = ("*_report.md", "*_checks.csv", "*_details.csv", "*_fastqc_output.*", "*.fastq.gz")
OLD_LEFTOVERS = ("sample_results", "*_results", "sample_per_read.csv", "benchmark_cli_check.md")


def run(command):
    env = dict(os.environ, PYTHONIOENCODING="utf-8")
    return subprocess.run(command, cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace", env=env)


def last_line(text):
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    return lines[-1] if lines else ""


def dataset_name(path):
    name = Path(path).name
    for ending in (".gz", ".fastq", ".fq"):
        if name.endswith(ending):
            name = name[: -len(ending)]
    return name


def clean(out_dir, patterns):
    """Delete results of earlier runs that match the patterns (only inside out_dir)."""
    for pattern in patterns:
        for path in out_dir.glob(pattern):
            if path.is_dir():
                shutil.rmtree(path)
            else:
                path.unlink()


def step_pytest(out_dir):
    done = run([sys.executable, "-m", "pytest", "-v"])
    text = done.stdout + done.stderr
    (out_dir / "pytest_output.txt").write_text(text, encoding="utf-8")
    detail = last_line(done.stdout) or last_line(done.stderr)
    if "No module named pytest" in text:
        detail = "pytest is not installed: run  pip install pytest  and try again"
    return {"step": "pytest (all unit tests)", "ok": done.returncode == 0, "detail": detail, "file": "pytest_output.txt"}


def cli_cases(out_dir, temp, fastq, fasta, fastqc):
    """(arguments, expected exit code). Exit codes of compare: 0 PASSED, 1 FAILED, 3 INCOMPLETE."""
    wrapped = temp / "wrapped.fastq"
    wrapped.write_text("@r1\nACGT\nACGT\n+\nIIII\nIIII\n", newline="\n")
    cases = [
        (["--version"], 0), (["-h"], 0), (["fastq", "-h"], 0), (["fasta", "-h"], 0), (["compare", "-h"], 0), (["benchmark", "-h"], 0),
        (["fastq", SAMPLE], 0),
        (["fastq", SAMPLE, "--out-dir", str(temp / "sample_results")], 0),
        (["fastq", SAMPLE, "--per-read", str(temp / "per_read.csv"), "--show", "3"], 0),
        (["fastq", f"{DATA}/tiny.fastq"], 0),
        (["fasta", f"{DATA}/tiny.fasta"], 0),
        (["fastq", "no_such_file.fastq"], 1),             # error handling: a missing file
        (["fastq", SAMPLE, "--offset", "64"], 1),          # error handling: wrong Phred offset
        (["fastq", str(wrapped)], 1),                      # error handling: wrapped (multi-line) FASTQ
        # compare against real FastQC 0.12.1 output kept in tests/data: all three verdicts
        (["compare", f"{DATA}/real_SRR6357070_2000.fastq.gz", f"{DATA}/real_SRR6357070_2000_fastqc_data.txt"], 0),
        (["compare", f"{DATA}/real_varlen_400.fastq.gz", f"{DATA}/real_SRR6357070_2000_fastqc_data.txt"], 1),
        (["compare", SAMPLE, f"{DATA}/sample_dna_reads_fastqc_data.txt"], 3),   # 10 reads: FastQC gives no quartiles
    ]
    for path, zip_file in zip(fastq, fastqc):
        name = dataset_name(path)
        cases.append((["fastq", path, "--out-dir", str(temp / f"{name}_results"), "--show", "3"], 0))
        cases.append((["compare", path, zip_file, "--out", str(out_dir / f"{name}_checks.csv"),
                       "--details", str(out_dir / f"{name}_details.csv"),
                       "--report", str(out_dir / f"{name}_report.md")], 0))
    if fasta:
        cases.append((["fasta", fasta], 0))
    return cases


def step_cli(out_dir, temp, fastq, fasta, fastqc):
    rows, transcript = [], []
    for arguments, expected in cli_cases(out_dir, temp, fastq, fasta, fastqc):
        done = run(RUN_SEQQC + arguments)
        ok = done.returncode == expected
        shown = "seqqc " + " ".join(arguments)
        output = (done.stdout + done.stderr).rstrip()
        for folder, label in ((str(temp), "<temp>"), (str(ROOT) + os.sep, "")):
            shown, output = shown.replace(folder, label), output.replace(folder, label)
        rows.append((shown, done.returncode, expected, ok))
        lines = output.splitlines()
        transcript += [f"$ {shown}", f"exit code {done.returncode} (expected {expected}): {'OK' if ok else 'NOT OK'}", ""]
        transcript += lines[:120] + (["... (output cut)"] if len(lines) > 120 else []) + ["", "-" * 70, ""]
    (out_dir / "cli_checks.txt").write_text("\n".join(transcript), encoding="utf-8")
    good = sum(1 for r in rows if r[3])
    return {"step": "command-line checks", "ok": good == len(rows), "detail": f"{good} of {len(rows)} commands behaved as expected",
            "file": "cli_checks.txt", "rows": rows}


def step_benchmark(out_dir, files, reads, repeat):
    command = RUN_SEQQC + ["benchmark", "--repeat", str(repeat), "--out", str(out_dir / "benchmark.md"),
                           "--csv", str(out_dir / "benchmark_runs.csv")]
    command += list(files) if files else ["--reads"] + [str(n) for n in reads]
    done = run(command)
    report = done.stdout
    summary = report[report.find("## Summary"): report.find("## Every run")].strip() if done.returncode == 0 else ""
    return {"step": "streaming benchmark (time and peak memory)", "ok": done.returncode == 0,
            "detail": f"{repeat} runs of each file" if done.returncode == 0 else last_line(done.stderr),
            "file": "benchmark.md", "table": summary}


def step_compare(out_dir, fastq, fastqc):
    name = dataset_name(fastq)
    title = f"comparison with FastQC ({name})"
    if not (out_dir / f"{name}_report.md").exists():
        return {"step": title, "ok": False, "detail": "the compare command did not run", "file": "cli_checks.txt"}
    done = run(RUN_SEQQC + ["compare", fastq, fastqc])
    return {"step": title, "ok": done.returncode == 0, "detail": last_line(done.stdout) or last_line(done.stderr),
            "file": f"{name}_report.md", "checks": done.stdout.rstrip()}


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def save_inputs(out_dir, fastq, fastqc, limit=20_000_000):
    """Keep a copy of the compared data next to the results, so that anyone can repeat the comparison.

    Returns Markdown lines describing the two input files (name, size, SHA-256).
    """
    fastq, fastqc = Path(fastq), Path(fastqc)
    lines = [f"- {label}: `{path.name}`, {path.stat().st_size / 1e6:.2f} MB, SHA-256 `{sha256(path)}`"
             for label, path in (("FASTQ file", fastq), ("FastQC output", fastqc))]
    if fastq.suffix == ".gz":
        copy = out_dir / fastq.name
        shutil.copyfile(fastq, copy)
    else:
        copy = out_dir / (fastq.name + ".gz")
        with open(fastq, "rb") as source, gzip.open(copy, "wb") as target:
            shutil.copyfileobj(source, target)
    if copy.stat().st_size > limit:
        copy.unlink()
        lines.append("- The FASTQ file is too big for the repository (over 20 MB even compressed); only its SHA-256 is recorded.")
    else:
        lines.append(f"- A compressed copy of the FASTQ file is saved here: `{copy.name}`.")
    kept = out_dir / f"{dataset_name(fastq)}_fastqc_output{'.zip' if fastqc.suffix == '.zip' else '.txt'}"
    shutil.copyfile(fastqc, kept)
    lines.append(f"- The original FastQC output is saved here: `{kept.name}`.")
    return lines


def write_results(out_dir, steps, args):
    lines = ["# Results of the checks", "",
             f"Made by `scripts/run_all_checks.py` on {datetime.now():%Y-%m-%d %H:%M}, seqqc {__version__}.", ""]
    lines += ["| step | result | detail | file |", "| --- | --- | --- | --- |"]
    for s in steps:
        lines.append(f"| {s['step']} | {'OK' if s['ok'] else 'PROBLEM'} | {s['detail']} | [{s['file']}]({s['file']}) |")
    lines += ["", "## System", "", "| item | value |", "| --- | --- |"]
    lines += [f"| {item} | {value} |" for item, value in system_info().items()]
    for s in steps:
        if "rows" in s:
            lines += ["", "## Command-line checks", "", "Exit codes of `compare`: 0 PASSED, 1 FAILED, 3 INCOMPLETE.", "",
                      "| command | exit code | expected | result |", "| --- | --- | --- | --- |"]
            lines += [f"| `{c}` | {code} | {w} | {'OK' if ok else 'NOT OK'} |" for c, code, w, ok in s["rows"]]
        if s.get("table"):
            lines += ["", "## Streaming benchmark", "", s["table"].replace("## Summary", "Summary"), "",
                      "Every run and the system: [benchmark.md](benchmark.md), [benchmark_runs.csv](benchmark_runs.csv)."]
    lines += ["", "## Comparison with FastQC", ""]
    if not args.fastq:
        earlier = sorted(out_dir.glob("*_report.md"))
        lines += ["Not run this time (give `--fastq` and `--fastqc`)."]
        lines += [f"- report of an earlier run: [{p.name}]({p.name})" for p in earlier]
    for path, zip_file in zip(args.fastq, args.fastqc):
        name = dataset_name(path)
        lines += [f"### {name}", ""] + save_inputs(out_dir, path, zip_file)
        step = next(s for s in steps if s["step"] == f"comparison with FastQC ({name})")
        if "checks" in step:
            lines += ["", "```", step["checks"], "```"]
        lines += ["", f"Full report: [{name}_report.md]({name}_report.md); every compared number: "
                  f"[{name}_details.csv]({name}_details.csv).", ""]
    (out_dir / "RESULTS.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main(argv=None):
    parser = argparse.ArgumentParser(description="Run all checks and save the evidence in docs/results/.")
    parser.add_argument("--fastq", nargs="+", default=[], help="real FASTQ file(s)")
    parser.add_argument("--fastqc", nargs="+", default=[],
                        help="the *_fastqc.zip (or fastqc_data.txt) that FastQC wrote for each FASTQ file, in the same order")
    parser.add_argument("--fasta", help="a real FASTA file to try the fasta command on")
    parser.add_argument("--bench-files", nargs="+", help="FASTQ files of different sizes for the benchmark")
    parser.add_argument("--bench-reads", type=int, nargs="+", default=[100_000, 1_000_000],
                        help="without --bench-files: generated files with these read counts")
    parser.add_argument("--repeat", type=int, default=5, help="benchmark runs of every file (default: 5)")
    parser.add_argument("--skip-pytest", action="store_true")
    parser.add_argument("--out-dir", default=str(ROOT / "docs" / "results"))
    args = parser.parse_args(argv)
    if len(args.fastq) != len(args.fastqc):
        parser.error("--fastq and --fastqc go together: one FastQC output for each FASTQ file, in the same order")

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    clean(out_dir, OLD_LEFTOVERS)
    if args.fastq:                      # new comparisons replace the old ones
        clean(out_dir, COMPARISON_FILES)
    steps = []
    with tempfile.TemporaryDirectory() as folder:
        if not args.skip_pytest:
            print("running the tests ...")
            steps.append(step_pytest(out_dir))
        print("trying the command-line commands ...")
        steps.append(step_cli(out_dir, Path(folder), args.fastq, args.fasta, args.fastqc))
        print(f"running the benchmark, {args.repeat} runs of each file (this can take a few minutes) ...")
        steps.append(step_benchmark(out_dir, args.bench_files, args.bench_reads, args.repeat))
        for path, zip_file in zip(args.fastq, args.fastqc):
            steps.append(step_compare(out_dir, path, zip_file))
        write_results(out_dir, steps, args)
    for s in steps:
        print(f"{'OK     ' if s['ok'] else 'PROBLEM'}  {s['step']}: {s['detail']}")
    print(f"\nthe evidence is in {out_dir}  (start with RESULTS.md)")
    return 0 if all(s["ok"] for s in steps) else 1


if __name__ == "__main__":
    raise SystemExit(main())
