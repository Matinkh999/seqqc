import gzip
import importlib.util
import json
import tracemalloc
from pathlib import Path

import pytest

from seqqc.benchmark import format_markdown, main as benchmark_main, peak_memory_mb, run_benchmark, run_worker
from seqqc.cli import main

ROOT = Path(__file__).resolve().parents[1]
DATA = Path(__file__).parent / "data"
TINY = DATA / "tiny.fastq"


def load_run_all_checks():
    spec = importlib.util.spec_from_file_location("run_all_checks", ROOT / "scripts" / "run_all_checks.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_peak_memory_is_a_positive_number_or_unknown():
    value = peak_memory_mb()
    assert value is None or value > 1


def test_run_worker_measures_one_file():
    result = run_worker(TINY)
    assert (result["reads"], result["bases"]) == (5, 60)
    assert result["seconds"] >= 0
    assert result["file"] == "tiny.fastq"


def test_run_worker_can_measure_python_allocations():
    result = run_worker(TINY, trace=True)
    assert result["peak_kind"] == "Python"
    assert result["peak_mb"] > 0
    assert not tracemalloc.is_tracing()       # it must not stay on: other measurements would be wrong


def test_worker_prints_one_line_of_json(capsys):
    assert benchmark_main(["--worker", str(TINY)]) == 0
    assert json.loads(capsys.readouterr().out)["reads"] == 5


def test_the_table_has_one_row_per_file():
    rows = [{"file": "a.fastq", "size_mb": 2.0, "reads": 100, "bases": 5000, "seconds": 0.5, "peak_mb": 15.0, "peak_kind": "process"},
            {"file": "b.fastq", "size_mb": 4.0, "reads": 200, "bases": 10000, "seconds": 1.0, "peak_mb": None, "peak_kind": None}]
    text = format_markdown(rows)
    assert "| a.fastq | 2.0 | 100 | 5,000 | 0.5 | 200 | 4.0 | 15.0 |" in text
    assert "| b.fastq | 4.0 | 200 | 10,000 | 1.0 | 200 | 4.0 | n/a |" in text


def test_benchmark_of_a_file_and_a_synthetic_file(tmp_path):
    target = tmp_path / "benchmark.md"
    text, results = run_benchmark(files=[TINY], reads=[200], out=target)
    assert [r["reads"] for r in results] == [5, 200]
    assert all(r["seconds"] >= 0 for r in results)
    assert target.read_text(encoding="utf-8").strip() == text.strip()


def test_cli_benchmark(capsys):
    assert main(["benchmark", "--reads", "300"]) == 0
    assert "synthetic_300_reads.fastq" in capsys.readouterr().out


def test_cli_benchmark_needs_a_file_or_reads(capsys):
    assert main(["benchmark"]) == 1
    assert "--reads" in capsys.readouterr().err


def test_cli_benchmark_reports_a_missing_file(tmp_path, capsys):
    assert main(["benchmark", str(tmp_path / "nothing.fastq")]) == 1
    assert "nothing.fastq" in capsys.readouterr().err


def test_run_all_checks_writes_the_evidence(tmp_path, capsys):
    out_dir = tmp_path / "results"
    checks = load_run_all_checks()
    code = checks.main(["--skip-pytest", "--bench-reads", "300", "900", "--out-dir", str(out_dir)])
    assert code == 0
    assert "exit code 0 (expected 0): OK" in (out_dir / "cli_checks.txt").read_text(encoding="utf-8")
    assert "NOT OK" not in (out_dir / "cli_checks.txt").read_text(encoding="utf-8")
    assert "synthetic_900_reads.fastq" in (out_dir / "benchmark.md").read_text(encoding="utf-8")
    results = (out_dir / "RESULTS.md").read_text(encoding="utf-8")
    assert "## Command-line checks" in results and "## Streaming benchmark" in results
    assert "Not run: give `--fastq`" in results


def test_run_all_checks_needs_fastq_and_fastqc_together(tmp_path):
    checks = load_run_all_checks()
    with pytest.raises(SystemExit):
        checks.main(["--skip-pytest", "--fastq", str(TINY), "--out-dir", str(tmp_path)])


def test_run_all_checks_with_two_real_datasets(tmp_path, capsys):
    names = ["real_SRR6357070_2000", "real_varlen_400"]            # FastQC 0.12.1 output is in tests/data
    fastq = [str(DATA / f"{n}.fastq.gz") for n in names]
    fastqc = [str(DATA / f"{n}_fastqc_data.txt") for n in names]
    out_dir = tmp_path / "results"
    checks = load_run_all_checks()
    code = checks.main(["--skip-pytest", "--fastq", *fastq, "--fastqc", *fastqc,
                        "--bench-files", str(TINY), fastq[0], "--out-dir", str(out_dir)])
    assert code == 0
    for n in names:
        for file in (f"{n}_report.md", f"{n}_checks.csv", f"{n}_details.csv", f"{n}.fastq.gz", f"{n}_fastqc_output.txt"):
            assert (out_dir / file).exists(), file
    with gzip.open(out_dir / "real_varlen_400.fastq.gz", "rb") as copy, gzip.open(fastq[1], "rb") as original:
        assert copy.read() == original.read()
    results = (out_dir / "RESULTS.md").read_text(encoding="utf-8")
    assert "SHA-256" in results and results.count("all checks passed (12 of 12 exactly equal)") >= 2
    assert "NOT OK" not in results                                 # includes the wrong-pair sanity check
