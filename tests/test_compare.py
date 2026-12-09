import random
import zipfile
from pathlib import Path

import pytest

from seqqc.cli import main
from seqqc.compare import (
    FastQCFormatError,
    TOLERANCES,
    compare_fastq_with_fastqc,
    compare_modules,
    format_checks,
    parse_fastqc_data,
    pearson,
    read_fastqc_data,
    write_checks_csv,
)
from seqqc.io import read_fastq
from seqqc.pipeline import default_metrics, run_fastq

DATA = Path(__file__).parent / "data"
TINY = DATA / "tiny.fastq"
SAMPLE = DATA / "sample_dna_reads.fastq"


# A model of FastQC's data file, written the plain way (sort the values, count the letters).
# It is NOT produced by FastQC: it only lets us test the reader and the comparison
# without FastQC. The comparison with the real FastQC is done with `seqqc compare`.

def naive_percentile(values, p):
    ordered = sorted(values)
    return ordered[max(1, len(ordered) * p // 100) - 1]


def fastqc_model_text(path, bins=None, offset=33):
    reads = [(r.seq, [ord(c) - offset for c in r.qual]) for r in read_fastq(path, offset)]
    lengths = [len(seq) for seq, _ in reads]
    bins = bins or [(i, i) for i in range(1, max(lengths) + 1)]

    def label(a, b):
        return str(a) if a == b else f"{a}-{b}"

    gc = sum(seq.count("G") + seq.count("C") for seq, _ in reads)
    acgt = sum(seq.count(x) for seq, _ in reads for x in "ACGT")
    length_text = str(min(lengths)) if min(lengths) == max(lengths) else f"{min(lengths)}-{max(lengths)}"
    out = ["##FastQC\t0.12.1", ">>Basic Statistics\tpass", "#Measure\tValue", "Filename\tmodel.fastq",
           f"Total Sequences\t{len(reads)}", f"Sequence length\t{length_text}", f"%GC\t{int(100 * gc / acgt)}",
           ">>END_MODULE"]

    out += [">>Per base sequence quality\tpass",
            "#Base\tMean\tMedian\tLower Quartile\tUpper Quartile\t10th Percentile\t90th Percentile"]
    for a, b in bins:
        values = [q for _, quals in reads for q in quals[a - 1:b]]
        columns = [f"{sum(values) / len(values)}"] + [f"{float(naive_percentile(values, p))}" for p in (50, 25, 75, 10, 90)]
        out.append("\t".join([label(a, b)] + columns))
    out.append(">>END_MODULE")

    out += [">>Per base sequence content\twarn", "#Base\tG\tA\tT\tC"]
    for a, b in bins:
        letters = "".join(seq[a - 1:b] for seq, _ in reads)
        total = sum(letters.count(x) for x in "GATC")
        out.append("\t".join([label(a, b)] + [f"{100 * letters.count(x) / total}" for x in "GATC"]))
    out.append(">>END_MODULE")

    out += [">>Per base N content\tpass", "#Base\tN-Count"]
    for a, b in bins:
        letters = "".join(seq[a - 1:b] for seq, _ in reads)
        out.append(f"{label(a, b)}\t{100 * letters.count('N') / len(letters)}")
    out.append(">>END_MODULE")

    hist = [0] * 101
    for seq, _ in reads:
        hist[(200 * (seq.count("G") + seq.count("C")) + len(seq)) // (2 * len(seq))] += 1
    out += [">>Per sequence GC content\tpass", "#GC Content\tCount"]
    out += [f"{i}\t{float(c)}" for i, c in enumerate(hist)]
    out.append(">>END_MODULE")
    return "\n".join(out) + "\n"


def metrics_by_name(path):
    metrics = default_metrics()
    run_fastq(path, metrics)
    return {m.name: m for m in metrics}


def by_check_name(checks):
    return {c.name: c for c in checks}


def write_fastqc_file(tmp_path, text, name="fastqc_data.txt"):
    path = tmp_path / name
    path.write_bytes(text.encode("utf-8"))
    return path


def variable_length_fastq(path, reads=40, seed=4):
    rng = random.Random(seed)
    with open(path, "w", newline="\n") as handle:
        for i in range(reads):
            n = rng.randint(4, 12)
            seq = "".join(rng.choices("ACGT", k=n))
            qual = "".join(rng.choices("IHG5+#", k=n))
            handle.write(f"@r{i}\n{seq}\n+\n{qual}\n")


# ---- reading FastQC's file -----------------------------------------------------------

def test_parse_fastqc_data_modules():
    modules = parse_fastqc_data(fastqc_model_text(TINY))
    assert set(modules) == {"Basic Statistics", "Per base sequence quality", "Per base sequence content",
                            "Per base N content", "Per sequence GC content"}
    assert modules["Per base sequence quality"]["header"][0] == "Base"
    assert len(modules["Per base sequence quality"]["rows"]) == 12
    assert modules["Basic Statistics"]["rows"][1] == ["Total Sequences", "5"]
    assert modules["Per base sequence content"]["status"] == "warn"


def test_not_a_fastqc_file_is_an_error():
    with pytest.raises(FastQCFormatError):
        parse_fastqc_data("this is not a FastQC file\n")


def test_zip_input(tmp_path):
    archive = tmp_path / "model_fastqc.zip"
    with zipfile.ZipFile(archive, "w") as handle:
        handle.writestr("model_fastqc/fastqc_data.txt", fastqc_model_text(TINY))
        handle.writestr("model_fastqc/summary.txt", "PASS\tBasic Statistics\tmodel.fastq\n")
    assert "Total Sequences" in read_fastqc_data(archive)
    assert all(c.ok for c in compare_fastq_with_fastqc(TINY, archive))


def test_zip_without_the_data_file_is_an_error(tmp_path):
    archive = tmp_path / "other.zip"
    with zipfile.ZipFile(archive, "w") as handle:
        handle.writestr("something.txt", "x")
    with pytest.raises(FastQCFormatError):
        read_fastqc_data(archive)


# ---- the comparison ------------------------------------------------------------------

def test_everything_passes_when_the_numbers_agree(tmp_path):
    path = write_fastqc_file(tmp_path, fastqc_model_text(TINY))
    checks = compare_fastq_with_fastqc(TINY, path)
    assert len(checks) == 12
    assert all(c.ok for c in checks)


def test_fastqc_file_with_windows_line_endings_and_trailing_spaces(tmp_path):
    text = fastqc_model_text(TINY).replace("\n", " \r\n")       # a space and CRLF at the end of every line
    path = write_fastqc_file(tmp_path, text)
    assert all(c.ok for c in compare_fastq_with_fastqc(TINY, path))


def test_the_course_sample_with_n_bases_agrees_too(tmp_path):
    path = write_fastqc_file(tmp_path, fastqc_model_text(SAMPLE))
    assert all(c.ok for c in compare_fastq_with_fastqc(SAMPLE, path))


def test_grouped_positions_are_compared_bin_by_bin(tmp_path):
    text = fastqc_model_text(TINY, bins=[(1, 5), (6, 10), (11, 12)])
    assert "\n1-5\t" in text
    path = write_fastqc_file(tmp_path, text)
    assert all(c.ok for c in compare_fastq_with_fastqc(TINY, path))


def test_reads_of_different_lengths_can_be_compared(tmp_path):
    fastq = tmp_path / "variable.fastq"
    variable_length_fastq(fastq)
    for bins in (None, [(1, 4), (5, 8), (9, 12)]):
        path = write_fastqc_file(tmp_path, fastqc_model_text(fastq, bins=bins))
        checks = compare_fastq_with_fastqc(fastq, path)
        assert all(c.ok for c in checks), format_checks(checks)


def test_a_wrong_mean_is_detected():
    modules = parse_fastqc_data(fastqc_model_text(TINY))
    modules["Per base sequence quality"]["rows"][0][1] = "30.0"     # really 38.2
    checks = by_check_name(compare_modules(metrics_by_name(TINY), modules))
    assert checks["mean quality"].ok is False
    assert checks["mean quality"].value == pytest.approx(8.2)
    assert checks["mean quality"].note == "position 1"
    assert checks["median quality"].ok is True


def test_a_difference_of_one_in_a_quartile_is_still_accepted():
    modules = parse_fastqc_data(fastqc_model_text(TINY))
    row = modules["Per base sequence quality"]["rows"][0]
    row[3] = str(float(row[3]) + 1.0)                                # lower quartile off by exactly 1
    checks = by_check_name(compare_modules(metrics_by_name(TINY), modules))
    assert checks["lower quartile"].ok is True
    row[3] = str(float(row[3]) + 0.5)                                # now off by 1.5
    checks = by_check_name(compare_modules(metrics_by_name(TINY), modules))
    assert checks["lower quartile"].ok is False


def test_a_wrong_base_percentage_is_detected():
    modules = parse_fastqc_data(fastqc_model_text(TINY))
    modules["Per base sequence content"]["rows"][0][1] = "99.0"     # the G column of position 1
    checks = by_check_name(compare_modules(metrics_by_name(TINY), modules))
    assert checks["base content (%)"].ok is False
    assert "base G, position 1" in checks["base content (%)"].note


def test_a_wrong_number_of_sequences_is_detected():
    modules = parse_fastqc_data(fastqc_model_text(TINY))
    modules["Basic Statistics"]["rows"][1][1] = "6"
    checks = by_check_name(compare_modules(metrics_by_name(TINY), modules))
    assert checks["total sequences"].ok is False
    assert "FastQC 6, seqqc 5" in checks["total sequences"].note


def test_a_shifted_gc_distribution_has_a_low_correlation():
    modules = parse_fastqc_data(fastqc_model_text(TINY))
    rows = modules["Per sequence GC content"]["rows"]
    counts = [row[1] for row in rows]
    for row, count in zip(rows, counts[10:] + counts[:10]):          # shift everything by 10 %
        row[1] = count
    checks = by_check_name(compare_modules(metrics_by_name(TINY), modules))
    assert checks["GC distribution (correlation)"].ok is False
    assert checks["GC distribution (correlation)"].value < TOLERANCES["GC distribution (correlation)"]


def test_a_missing_module_is_skipped_not_failed():
    modules = parse_fastqc_data(fastqc_model_text(TINY))
    del modules["Per base N content"]
    checks = by_check_name(compare_modules(metrics_by_name(TINY), modules))
    assert checks["N content (%)"].ok is None
    assert all(c.ok for name, c in checks.items() if name != "N content (%)")


def test_an_unknown_column_is_an_error():
    modules = parse_fastqc_data(fastqc_model_text(TINY))
    modules["Per base sequence quality"]["header"][1] = "Average"
    with pytest.raises(FastQCFormatError, match="not found"):
        compare_modules(metrics_by_name(TINY), modules)


def test_pearson_correlation():
    assert pearson([1, 2, 3], [2, 4, 6]) == pytest.approx(1.0)
    assert pearson([1, 2, 3], [3, 2, 1]) == pytest.approx(-1.0)
    assert pearson([5, 5, 5], [5, 5, 5]) == 1.0
    assert pearson([5, 5, 5], [1, 2, 3]) == 0.0


def test_the_table_of_checks_and_its_csv_file(tmp_path):
    path = write_fastqc_file(tmp_path, fastqc_model_text(TINY))
    checks = compare_fastq_with_fastqc(TINY, path)
    text = format_checks(checks)
    assert "mean quality" in text and "PASS" in text and "all checks passed" in text
    target = tmp_path / "checks.csv"
    write_checks_csv(checks, target)
    lines = target.read_text().splitlines()
    assert lines[0] == "check,result,value,allowed,where"
    assert len(lines) == 13


# ---- the command `seqqc compare` -------------------------------------------------------

def test_cli_compare_passes(tmp_path, capsys):
    path = write_fastqc_file(tmp_path, fastqc_model_text(TINY))
    assert main(["compare", str(TINY), str(path)]) == 0
    assert "all checks passed" in capsys.readouterr().out


def test_cli_compare_fails_and_writes_the_csv(tmp_path, capsys):
    text = fastqc_model_text(TINY).replace("\n1\t38.2\t", "\n1\t30.0\t", 1)
    path = write_fastqc_file(tmp_path, text)
    target = tmp_path / "checks.csv"
    assert main(["compare", str(TINY), str(path), "--out", str(target)]) == 1
    out = capsys.readouterr().out
    assert "FAILED: mean quality" in out
    assert "FAIL" in target.read_text()


def test_cli_compare_reports_a_missing_file(tmp_path, capsys):
    assert main(["compare", str(TINY), str(tmp_path / "nothing.txt")]) == 1
    assert "nothing.txt" in capsys.readouterr().err


def test_cli_compare_reports_a_file_that_is_not_from_fastqc(tmp_path, capsys):
    path = write_fastqc_file(tmp_path, "hello\n")
    assert main(["compare", str(TINY), str(path)]) == 1
    assert "no FastQC modules" in capsys.readouterr().err
