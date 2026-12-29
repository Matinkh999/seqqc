import csv
import gzip
import importlib.util
import json
import tracemalloc
from pathlib import Path

import pytest

from seqqc.benchmark import (
    benchmark_files,
    format_markdown,
    main as benchmark_main,
    peak_memory_mb,
    run_benchmark,
    run_worker,
    summarize,
    system_info,
)
from seqqc.cli import main

ROOT = Path(__file__).resolve().parents[1]
DATA = Path(__file__).parent / "data"
TINY = DATA / "tiny.fastq"


def load_run_all_checks():
    spec = importlib.util.spec_from_file_location("run_all_checks", ROOT / "scripts" / "run_all_checks.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def run_of(seconds, peak, name="a.fastq"):
    return {"file": name, "size_mb": 2.0, "reads": 100, "bases": 5000, "seconds": seconds, "peak_mb": peak, "peak_kind": "process"}


def test_system_info_names_what_the_measurements_depend_on():
    info = system_info()
    assert set(info) == {"operating system", "processor", "logical processors", "memory (RAM)", "Python", "seqqc", "date and time"}
    assert all(value for value in info.values())


def test_peak_memory_is_a_positive_number_or_unknown():
    value = peak_memory_mb()
    assert value is None or value > 1


def test_the_memory_of_the_program_that_starts_a_run_is_not_counted():
    ballast = b"x" * 150_000_000                     # this test process now uses more than 150 MB
    summary = benchmark_files([TINY], repeat=1)[0]
    assert len(ballast) == 150_000_000
    assert summary["peak_median"] < 100              # the worker reads 5 reads: it needs far less


def test_run_worker_measures_one_file():
    result = run_worker(TINY)
    assert (result["reads"], result["bases"], result["file"]) == (5, 60, "tiny.fastq")
    assert result["seconds"] >= 0


def test_run_worker_can_measure_python_allocations():
    result = run_worker(TINY, trace=True)
    assert result["peak_kind"] == "Python" and result["peak_mb"] > 0
    assert not tracemalloc.is_tracing()       # it must not stay on: other measurements would be wrong


def test_worker_prints_one_line_of_json(capsys):
    assert benchmark_main(["--worker", str(TINY)]) == 0
    assert json.loads(capsys.readouterr().out)["reads"] == 5


def test_summary_of_several_runs():
    s = summarize([run_of(3.0, 16.0), run_of(1.0, 15.0), run_of(2.0, 18.0)])
    assert (s["runs"], s["seconds_median"], s["seconds_min"], s["seconds_max"]) == (3, 2.0, 1.0, 3.0)
    assert (s["peak_median"], s["peak_max"]) == (16.0, 18.0)
    assert summarize([run_of(1.0, None)])["peak_median"] is None


def test_the_report_has_the_system_the_summary_and_every_run():
    text = format_markdown([summarize([run_of(0.5, 15.0), run_of(0.7, 17.0), run_of(0.6, 16.0)])], {"processor": "TestCPU"})
    assert "| processor | TestCPU |" in text
    assert "| a.fastq | 2.0 | 100 | 5,000 | 0.60 | 0.50-0.70 | 167 | 16.0 | 17.0 |" in text
    assert "| a.fastq | 2 | 0.70 | 17.0 |" in text
    assert "## Every run" in text and "## Files" in text


def test_benchmark_repeats_every_file_and_writes_both_files(tmp_path):
    report, runs = tmp_path / "benchmark.md", tmp_path / "runs.csv"
    text, summaries = run_benchmark(files=[TINY], reads=[200], out=report, repeat=2, csv_path=runs)
    assert [s["reads"] for s in summaries] == [5, 200]
    assert all(s["runs"] == 2 and len(s["sha256"]) == 64 for s in summaries)
    assert report.read_text(encoding="utf-8").strip() == text.strip()
    with open(runs, newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    assert [(r["file"], r["run"]) for r in rows] == [("tiny.fastq", "1"), ("tiny.fastq", "2"),
                                                     ("synthetic_200_reads.fastq", "1"), ("synthetic_200_reads.fastq", "2")]
    assert rows[0]["processor"] and rows[0]["Python"]


def test_cli_benchmark(capsys):
    assert main(["benchmark", "--reads", "300", "--repeat", "1"]) == 0
    assert "synthetic_300_reads.fastq" in capsys.readouterr().out


@pytest.mark.parametrize("arguments,message", [
    (["benchmark"], "--reads"),
    (["benchmark", "--reads", "10", "--repeat", "0"], "at least 1"),
    (["benchmark", "nothing.fastq"], "nothing.fastq"),
])
def test_cli_benchmark_errors(capsys, arguments, message):
    assert main(arguments) == 1
    assert message in capsys.readouterr().err


# ---- the script that collects the evidence --------------------------------------------------

def test_run_all_checks_writes_the_evidence_and_removes_old_leftovers(tmp_path, capsys):
    out_dir = tmp_path / "results"
    (out_dir / "sample_results").mkdir(parents=True)
    (out_dir / "old_results").mkdir()
    (out_dir / "sample_per_read.csv").write_text("old")
    (out_dir / "DATASETS.md").write_text("mine")
    checks = load_run_all_checks()
    code = checks.main(["--skip-pytest", "--bench-reads", "300", "900", "--repeat", "2", "--out-dir", str(out_dir)])
    assert code == 0
    assert sorted(p.name for p in out_dir.iterdir()) == ["DATASETS.md", "RESULTS.md", "benchmark.md",
                                                         "benchmark_runs.csv", "cli_checks.txt"]
    transcript = (out_dir / "cli_checks.txt").read_text(encoding="utf-8")
    assert "NOT OK" not in transcript and "exit code 3 (expected 3): OK" in transcript
    results = (out_dir / "RESULTS.md").read_text(encoding="utf-8")
    assert "## System" in results and "## Streaming benchmark" in results and "Not run this time" in results


def test_run_all_checks_with_a_real_dataset(tmp_path, capsys):
    fastq = DATA / "real_SRR6357070_2000.fastq.gz"                # FastQC 0.12.1 output is in tests/data
    fastqc = DATA / "real_SRR6357070_2000_fastqc_data.txt"
    out_dir = tmp_path / "results"
    checks = load_run_all_checks()
    code = checks.main(["--skip-pytest", "--fastq", str(fastq), "--fastqc", str(fastqc),
                        "--bench-files", str(TINY), str(fastq), "--repeat", "1", "--out-dir", str(out_dir)])
    assert code == 0
    name = "real_SRR6357070_2000"
    for file in (f"{name}_report.md", f"{name}_checks.csv", f"{name}_details.csv", f"{name}.fastq.gz", f"{name}_fastqc_output.txt"):
        assert (out_dir / file).exists(), file
    with gzip.open(out_dir / f"{name}.fastq.gz", "rb") as copy, gzip.open(fastq, "rb") as original:
        assert copy.read() == original.read()
    results = (out_dir / "RESULTS.md").read_text(encoding="utf-8")
    assert "SHA-256" in results and "RESULT: PASSED (17 of 17 checks exactly equal)" in results


def test_run_all_checks_reports_an_incomplete_comparison_as_a_problem(tmp_path, capsys):
    checks = load_run_all_checks()
    out_dir = tmp_path / "results"
    code = checks.main(["--skip-pytest", "--fastq", str(DATA / "sample_dna_reads.fastq"),
                        "--fastqc", str(DATA / "sample_dna_reads_fastqc_data.txt"),
                        "--bench-reads", "100", "--repeat", "1", "--out-dir", str(out_dir)])
    assert code == 1
    assert "INCOMPLETE" in (out_dir / "RESULTS.md").read_text(encoding="utf-8")


def test_run_all_checks_needs_fastq_and_fastqc_together(tmp_path):
    checks = load_run_all_checks()
    with pytest.raises(SystemExit):
        checks.main(["--skip-pytest", "--fastq", str(TINY), "--out-dir", str(tmp_path)])
