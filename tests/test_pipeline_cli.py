import csv
import gzip
from pathlib import Path

import pytest

from seqqc.cli import main
from seqqc.pipeline import DEFAULT_FASTQ_METRICS, default_metrics, make_metrics, run_fastq, summary_rows, write_tables
from seqqc.tools import head_fastq

DATA = Path(__file__).parent / "data"
TINY = DATA / "tiny.fastq"
SAMPLE = DATA / "sample_dna_reads.fastq"


def read_csv(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.reader(handle))


# ---- pipeline ------------------------------------------------------------------------

def test_default_metrics_come_from_the_registry():
    assert [m.name for m in default_metrics()] == list(DEFAULT_FASTQ_METRICS)


def test_the_offset_reaches_every_metric():
    assert {m.offset for m in default_metrics(64)} == {64}


def test_unknown_metric_name_is_reported():
    with pytest.raises(ValueError, match="unknown metric"):
        make_metrics(["no_such_metric"])


def test_run_fastq_feeds_every_metric_once_per_read():
    metrics = default_metrics()
    seen = []
    run_fastq(TINY, metrics, on_read=lambda record: seen.append(record.name))
    by_name = {m.name: m for m in metrics}
    assert len(seen) == 5
    assert by_name["read_quality"].acc.reads == 5
    assert by_name["per_position_quality"].positions == 12
    assert by_name["per_position_bases"].positions == 12
    assert sum(by_name["gc_content"].hist) == 5


def test_summary_rows_do_not_repeat_a_name():
    metrics = default_metrics()
    run_fastq(TINY, metrics)
    names = [name for name, _ in summary_rows(metrics)]
    assert len(names) == len(set(names))


def test_write_tables_creates_the_csv_files(tmp_path):
    metrics = default_metrics()
    run_fastq(TINY, metrics)
    out_dir = tmp_path / "results"
    written = write_tables(metrics, out_dir)
    assert set(written) == {"summary.csv", "read_lengths.csv", "gc_distribution.csv", "per_read_quality.csv",
                            "per_position_quality.csv", "per_position_bases.csv"}
    assert all((out_dir / name).exists() for name in written)

    quality = read_csv(out_dir / "per_position_quality.csv")
    assert quality[0] == ["position", "reads", "mean", "median", "lower_quartile", "upper_quartile", "p10", "p90"]
    assert quality[1] == ["1", "5", "38.2000", "40", "31", "40", "31", "40"]
    assert len(quality) == 13                      # header + 12 positions

    bases = read_csv(out_dir / "per_position_bases.csv")
    assert bases[1] == ["1", "5", "2", "0", "2", "1", "0", "0", "40.0000", "0.0000", "40.0000", "20.0000", "0.0000", "0.0000"]

    gc = read_csv(out_dir / "gc_distribution.csv")
    assert len(gc) == 102
    assert gc[1 + 25] == ["25", "1"]

    summary = dict(read_csv(out_dir / "summary.csv")[1:])
    assert summary["reads"] == "5"
    assert summary["gc_percent"] == "46.5517"
    assert summary["positions"] == "12"


# ---- command line --------------------------------------------------------------------

def test_cli_without_a_command_prints_the_help(capsys):
    assert main([]) == 0
    out = capsys.readouterr().out
    assert "usage: seqqc" in out
    assert "fastq" in out and "fasta" in out and "compare" in out


def test_cli_version(capsys):
    with pytest.raises(SystemExit) as exit_info:
        main(["--version"])
    assert exit_info.value.code == 0
    assert "seqqc 0.1.0" in capsys.readouterr().out


def test_cli_fastq_prints_the_report_and_writes_the_csv_files(tmp_path, capsys):
    out_dir = tmp_path / "results"
    assert main(["fastq", str(SAMPLE), "--out-dir", str(out_dir)]) == 0
    out = capsys.readouterr().out
    assert "reads               : 10" in out
    assert "Q30 (Q >= 30)       : 80.00 %" in out
    assert "GC content (bases)  : 45.64 %" in out
    assert "N bases             : 18 (3.60 %)" in out
    assert "read positions      : 50" in out
    assert "per_position_quality.csv" in out
    assert (out_dir / "per_position_quality.csv").exists()
    assert (out_dir / "summary.csv").exists()


def test_cli_fastq_without_out_dir_writes_nothing(tmp_path, capsys):
    assert main(["fastq", str(SAMPLE)]) == 0
    assert "CSV files" not in capsys.readouterr().out


def test_cli_fastq_per_read_csv_and_show(tmp_path, capsys):
    per_read = tmp_path / "means.csv"
    assert main(["fastq", str(SAMPLE), "--per-read", str(per_read), "--show", "0"]) == 0
    assert "first" not in capsys.readouterr().out
    lines = per_read.read_text().splitlines()
    assert lines[0] == "read_id,length,mean_phred"
    assert len(lines) == 11
    assert lines[3] == "READ_003,50,20.0000"


def test_cli_fastq_offset_64_rejects_the_sample(capsys):
    assert main(["fastq", str(SAMPLE), "--offset", "64"]) == 1
    assert "outside the valid range" in capsys.readouterr().err


def test_cli_fastq_reports_a_missing_file(capsys):
    assert main(["fastq", "no_such_file.fastq"]) == 1
    assert "no_such_file.fastq" in capsys.readouterr().err


def test_cli_fastq_reports_a_malformed_file(tmp_path, capsys):
    path = tmp_path / "bad.fastq"
    path.write_bytes(b"@r1\nACGT\n+\nIII\n")
    assert main(["fastq", str(path)]) == 1
    err = capsys.readouterr().err
    assert "record 1" in err and "is not equal to" in err


def test_cli_fastq_rejects_a_file_without_reads(tmp_path, capsys):
    path = tmp_path / "empty.fastq"
    path.write_bytes(b"")
    assert main(["fastq", str(path)]) == 1
    assert "no reads" in capsys.readouterr().err


def test_cli_fasta(capsys):
    assert main(["fasta", str(DATA / "tiny.fasta")]) == 0
    out = capsys.readouterr().out
    assert "seq1" in out and "35.00" in out and "TOTAL" in out


# ---- head_fastq ------------------------------------------------------------------------

def test_head_fastq_copies_the_first_reads(tmp_path):
    target = tmp_path / "head.fastq"
    assert head_fastq(TINY, target, 3) == 3
    assert target.read_text().count("\n") == 12
    assert target.read_text().startswith("@read1 demo")


def test_head_fastq_with_more_reads_than_the_file_has(tmp_path):
    target = tmp_path / "head.fastq"
    assert head_fastq(TINY, target, 100) == 5


def test_head_fastq_can_write_gzip(tmp_path):
    target = tmp_path / "head.fastq.gz"
    assert head_fastq(TINY, target, 2) == 2
    with gzip.open(target, "rt") as handle:
        assert handle.read().count("\n") == 8


def test_head_fastq_drops_a_record_that_is_cut_off(tmp_path):
    source = tmp_path / "cut.fastq"
    source.write_bytes(b"@r1\nACGT\n+\nIIII\n@r2\nAC\n")
    target = tmp_path / "head.fastq"
    assert head_fastq(source, target, 10) == 1
