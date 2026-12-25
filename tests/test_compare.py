import csv
import math
import random
import zipfile
from pathlib import Path

import pytest

from seqqc.cli import main
from seqqc.compare import (
    EXACT_LIMIT,
    FastQCFormatError,
    compare_fastq_with_fastqc,
    compare_modules,
    format_checks,
    format_report,
    parse_fastqc_data,
    read_fastqc_data,
    run_comparison,
    write_checks_csv,
    write_details_csv,
    write_report,
)
from seqqc.io import read_fastq
from seqqc.pipeline import default_metrics, run_fastq

DATA = Path(__file__).parent / "data"
TINY = DATA / "tiny.fastq"
SAMPLE = DATA / "sample_dna_reads.fastq"


# A model of FastQC's data file, written the plain way (sort the values, count the letters).
# It follows FastQC's own rules, but it is NOT produced by FastQC: it lets us test the reader and
# the comparison without FastQC. The comparison with the real FastQC is made with `seqqc compare`.

def fmt(x):
    return "NaN" if math.isnan(x) else repr(float(x))


def naive_gc_curve(reads):
    """FastQC's 'Per sequence GC content' written the long way."""
    curve = [0.0] * 101
    for seq, _ in reads:
        n = len(seq)
        if n == 0:
            continue
        cut = n if n <= 100 else (n - n % 100 if n <= 1000 else n - n % 1000)
        gc = seq[:cut].count("G") + seq[:cut].count("C")
        claims = [0] * 101
        spans = []
        for g in range(cut + 1):
            low = max(g - 0.5, 0.0)
            high = min(g + 0.5, float(cut))
            lo, hi = math.floor(low * 100.0 / cut + 0.5), math.floor(high * 100.0 / cut + 0.5)
            spans.append((lo, hi))
            for p in range(lo, hi + 1):
                claims[p] += 1
        lo, hi = spans[gc]
        for p in range(lo, hi + 1):
            curve[p] += 1.0 / claims[p]
    return curve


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
           "Encoding\tSanger / Illumina 1.9", f"Total Sequences\t{len(reads)}", f"Sequence length\t{length_text}",
           f"%GC\t{100 * gc // acgt}", ">>END_MODULE"]

    out += [">>Per base sequence quality\tpass",
            "#Base\tMean\tMedian\tLower Quartile\tUpper Quartile\t10th Percentile\t90th Percentile"]
    for a, b in bins:
        means, pct = [], {p: [] for p in (50, 25, 75, 10, 90)}
        for position in range(a, b + 1):
            values = [q[position - 1] for _, q in reads if len(q) >= position]
            if not values:
                continue
            means.append(sum(values) / len(values))
            if len(values) > 100:                      # FastQC: percentiles only where more than 100 bases
                ordered = sorted(values)
                for p in pct:
                    pct[p].append(ordered[len(values) * p // 100 - 1])
        columns = [fmt(sum(means) / len(means))]
        columns += [fmt(sum(pct[p]) / len(pct[p])) if pct[p] else "NaN" for p in (50, 25, 75, 10, 90)]
        out.append("\t".join([label(a, b)] + columns))
    out.append(">>END_MODULE")

    out += [">>Per base sequence content\twarn", "#Base\tG\tA\tT\tC"]
    for a, b in bins:
        letters = "".join(seq[a - 1:b] for seq, _ in reads)
        total = sum(letters.count(x) for x in "GATC")
        out.append("\t".join([label(a, b)] + [fmt(100 * letters.count(x) / total) for x in "GATC"]))
    out.append(">>END_MODULE")

    out += [">>Per base N content\tpass", "#Base\tN-Count"]
    for a, b in bins:
        letters = "".join(seq[a - 1:b] for seq, _ in reads)
        out.append(f"{label(a, b)}\t{fmt(100 * letters.count('N') / len(letters))}")
    out.append(">>END_MODULE")

    out += [">>Per sequence GC content\tpass", "#GC Content\tCount"]
    out += [f"{i}\t{c!r}" for i, c in enumerate(naive_gc_curve(reads))]
    out.append(">>END_MODULE")
    return "\n".join(out) + "\n"


def make_fastq(path, reads, lengths, seed=4):
    """A random FASTQ file; lengths = (shortest, longest)."""
    rng = random.Random(seed)
    with open(path, "w", newline="\n") as handle:
        for i in range(reads):
            n = rng.randint(*lengths)
            seq = "".join(rng.choices("ACGTN", weights=[30, 20, 20, 29, 1], k=n))
            qual = "".join(rng.choices("IHGF5+#", weights=[40, 20, 15, 10, 8, 4, 3], k=n))
            handle.write(f"@r{i}\n{seq}\n+\n{qual}\n")


@pytest.fixture
def fixed60(tmp_path):
    path = tmp_path / "fixed60.fastq"
    make_fastq(path, 250, (60, 60))
    return path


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


def statuses(checks):
    return {c.name: c.status for c in checks}


# ---- reading FastQC's file -----------------------------------------------------------

def test_parse_fastqc_data_modules():
    modules = parse_fastqc_data(fastqc_model_text(TINY))
    assert set(modules) == {"Basic Statistics", "Per base sequence quality", "Per base sequence content",
                            "Per base N content", "Per sequence GC content"}
    assert modules["Per base sequence quality"]["header"][0] == "Base"
    assert len(modules["Per base sequence quality"]["rows"]) == 12
    assert modules["Basic Statistics"]["rows"][2] == ["Total Sequences", "5"]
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


def test_fastqc_file_with_windows_line_endings_and_trailing_spaces(tmp_path):
    text = fastqc_model_text(TINY).replace("\n", " \r\n")       # a space and CRLF at the end of every line
    path = write_fastqc_file(tmp_path, text)
    assert all(c.ok for c in compare_fastq_with_fastqc(TINY, path))


# ---- the comparison follows FastQC's rules ---------------------------------------------

def test_a_fixed_length_file_is_exactly_equal(tmp_path, fixed60):
    path = write_fastqc_file(tmp_path, fastqc_model_text(fixed60))
    checks = compare_fastq_with_fastqc(fixed60, path)
    assert len(checks) == 12
    assert set(statuses(checks).values()) == {"EXACT"}


def test_grouped_positions_follow_the_fastqc_group_rule(tmp_path, fixed60):
    bins = [(i, i) for i in range(1, 10)] + [(10, 14), (15, 19), (20, 24), (25, 29), (30, 34), (35, 39), (40, 44), (45, 49), (50, 54), (55, 60)]
    text = fastqc_model_text(fixed60, bins=bins)
    assert "\n10-14\t" in text
    path = write_fastqc_file(tmp_path, text)
    assert set(statuses(compare_fastq_with_fastqc(fixed60, path)).values()) == {"EXACT"}


def test_reads_longer_than_100_use_the_cut_length_for_the_gc_curve(tmp_path):
    fastq = tmp_path / "long.fastq"
    make_fastq(fastq, 130, (150, 150))
    path = write_fastqc_file(tmp_path, fastqc_model_text(fastq))
    assert set(statuses(compare_fastq_with_fastqc(fastq, path)).values()) == {"EXACT"}


def test_reads_of_different_lengths_match_ungrouped_and_grouped(tmp_path):
    fastq = tmp_path / "variable.fastq"
    make_fastq(fastq, 320, (20, 40))        # the far positions have fewer than 100 reads
    for bins in (None, [(1, 10), (11, 20), (21, 30), (31, 40)]):
        path = write_fastqc_file(tmp_path, fastqc_model_text(fastq, bins=bins))
        checks = compare_fastq_with_fastqc(fastq, path)
        assert set(statuses(checks).values()) == {"EXACT"}, format_checks(checks)


def test_a_tiny_file_has_nan_percentiles_in_both_tools(tmp_path):
    text = fastqc_model_text(TINY)                       # 5 reads: FastQC writes NaN for the percentiles
    assert "\tNaN\tNaN\tNaN\tNaN\tNaN" in text
    path = write_fastqc_file(tmp_path, text)
    assert set(statuses(compare_fastq_with_fastqc(TINY, path)).values()) == {"EXACT"}


def test_the_course_sample_with_n_bases_agrees_too(tmp_path):
    path = write_fastqc_file(tmp_path, fastqc_model_text(SAMPLE))
    assert all(c.ok for c in compare_fastq_with_fastqc(SAMPLE, path))


# ---- real FastQC 0.12.1 output ------------------------------------------------------------
# tests/data/real_*_fastqc_data.txt were written by FastQC 0.12.1 itself from the FASTQ file of the same name:
# real_SRR6357070_2000: the first 2000 reads of the yeast run SRR6357070 (101 bp);
# real_varlen_400: 400 reads of the same run cut to 20-101 bp (positions with 100 reads or fewer, grouped positions).

@pytest.mark.parametrize("name", ["real_SRR6357070_2000", "real_varlen_400"])
def test_real_fastqc_output_is_reproduced_exactly(name):
    checks = compare_fastq_with_fastqc(DATA / f"{name}.fastq.gz", DATA / f"{name}_fastqc_data.txt")
    assert len(checks) == 12
    assert {c.status for c in checks} == {"EXACT"}, format_checks(checks)


def test_real_fastqc_output_of_another_file_is_rejected():
    checks = by_check_name(compare_fastq_with_fastqc(
        DATA / "real_varlen_400.fastq.gz", DATA / "real_SRR6357070_2000_fastqc_data.txt"))
    assert checks["total sequences"].status == "FAIL"
    assert checks["mean quality"].status == "FAIL"


# ---- wrong numbers are found -----------------------------------------------------------

def test_a_wrong_mean_is_detected(fixed60):
    modules = parse_fastqc_data(fastqc_model_text(fixed60))
    row = modules["Per base sequence quality"]["rows"][0]
    row[1] = str(float(row[1]) + 5.0)
    checks = by_check_name(compare_modules(metrics_by_name(fixed60), modules))
    assert checks["mean quality"].status == "FAIL"
    assert checks["mean quality"].value == pytest.approx(5.0)
    assert checks["mean quality"].note == "position 1"
    assert checks["median quality"].status == "EXACT"


def test_a_difference_of_one_in_a_quartile_is_accepted_but_not_exact(fixed60):
    modules = parse_fastqc_data(fastqc_model_text(fixed60))
    row = modules["Per base sequence quality"]["rows"][0]
    row[3] = str(float(row[3]) + 1.0)                                # lower quartile off by exactly 1
    checks = by_check_name(compare_modules(metrics_by_name(fixed60), modules))
    assert checks["lower quartile"].status == "PASS"
    assert checks["lower quartile"].ok is True
    row[3] = str(float(row[3]) + 0.5)                                # now off by 1.5
    checks = by_check_name(compare_modules(metrics_by_name(fixed60), modules))
    assert checks["lower quartile"].status == "FAIL"


def test_nan_in_only_one_tool_is_a_failure(fixed60):
    modules = parse_fastqc_data(fastqc_model_text(fixed60))
    modules["Per base sequence quality"]["rows"][0][2] = "NaN"        # FastQC says NaN, seqqc has a number
    checks = by_check_name(compare_modules(metrics_by_name(fixed60), modules))
    assert checks["median quality"].status == "FAIL"
    assert math.isinf(checks["median quality"].value)


def test_a_wrong_base_percentage_is_detected(fixed60):
    modules = parse_fastqc_data(fastqc_model_text(fixed60))
    modules["Per base sequence content"]["rows"][0][1] = "99.0"      # the G column of position 1
    checks = by_check_name(compare_modules(metrics_by_name(fixed60), modules))
    assert checks["base content (%)"].status == "FAIL"
    assert "base G, position 1" in checks["base content (%)"].note


def test_a_wrong_n_percentage_is_detected(fixed60):
    modules = parse_fastqc_data(fastqc_model_text(fixed60))
    modules["Per base N content"]["rows"][3][1] = "50.0"
    checks = by_check_name(compare_modules(metrics_by_name(fixed60), modules))
    assert checks["N content (%)"].status == "FAIL"
    assert checks["N content (%)"].note == "position 4"


def test_a_wrong_number_of_sequences_is_detected(fixed60):
    modules = parse_fastqc_data(fastqc_model_text(fixed60))
    modules["Basic Statistics"]["rows"][2][1] = "251"
    checks = by_check_name(compare_modules(metrics_by_name(fixed60), modules))
    assert checks["total sequences"].status == "FAIL"
    assert "FastQC 251, seqqc 250" in checks["total sequences"].note


def test_overall_gc_is_compared_with_the_whole_number_part(fixed60):
    modules = parse_fastqc_data(fastqc_model_text(fixed60))
    gc_row = [r for r in modules["Basic Statistics"]["rows"] if r[0] == "%GC"][0]
    gc_row[1] = str(int(gc_row[1]) + 1)
    assert by_check_name(compare_modules(metrics_by_name(fixed60), modules))["overall GC%"].status == "PASS"
    gc_row[1] = str(int(gc_row[1]) + 1)
    assert by_check_name(compare_modules(metrics_by_name(fixed60), modules))["overall GC%"].status == "FAIL"


def test_a_shifted_gc_curve_is_detected(fixed60):
    modules = parse_fastqc_data(fastqc_model_text(fixed60))
    rows = modules["Per sequence GC content"]["rows"]
    counts = [row[1] for row in rows]
    for row, count in zip(rows, counts[10:] + counts[:10]):          # shift everything by 10 %
        row[1] = count
    checks = by_check_name(compare_modules(metrics_by_name(fixed60), modules))
    assert checks["GC distribution (FastQC model)"].status == "FAIL"


def test_a_missing_module_is_skipped_not_failed(fixed60):
    modules = parse_fastqc_data(fastqc_model_text(fixed60))
    del modules["Per base N content"]
    checks = by_check_name(compare_modules(metrics_by_name(fixed60), modules))
    assert checks["N content (%)"].status == "SKIPPED"
    assert checks["N content (%)"].ok is None
    assert all(c.ok for name, c in checks.items() if name != "N content (%)")


def test_an_unknown_column_is_an_error(fixed60):
    modules = parse_fastqc_data(fastqc_model_text(fixed60))
    modules["Per base sequence quality"]["header"][1] = "Average"
    with pytest.raises(FastQCFormatError, match="not found"):
        compare_modules(metrics_by_name(fixed60), modules)


# ---- details, report and files -------------------------------------------------------------

def test_every_compared_number_is_listed(tmp_path, fixed60):
    path = write_fastqc_file(tmp_path, fastqc_model_text(fixed60))
    comparison = run_comparison(fixed60, path)
    assert comparison.info["reads"] == 250
    assert comparison.info["fastqc_version"] == "0.12.1"
    assert comparison.info["fastqc_encoding"] == "Sanger / Illumina 1.9"
    modules = {d.module for d in comparison.details}
    assert modules == {"Basic Statistics", "Per base sequence quality", "Per base sequence content",
                       "Per base N content", "Per sequence GC content"}
    quality = [d for d in comparison.details if d.module == "Per base sequence quality"]
    assert len(quality) == 60 * 6
    assert all(d.difference <= EXACT_LIMIT for d in comparison.details)


def test_the_report_is_written_in_markdown(tmp_path, fixed60):
    path = write_fastqc_file(tmp_path, fastqc_model_text(fixed60))
    report = format_report(run_comparison(fixed60, path))
    assert report.startswith("# گزارش مقایسه‌ی seqqc با FastQC")
    assert "`fixed60.fastq`" in report and "نسخه‌ی FastQC: 0.12.1" in report
    assert "| mean quality | EXACT |" in report
    assert "همه‌ی بررسی‌ها در حد مجاز بود" in report
    assert "## قاعده‌های FastQC" in report


def test_the_report_explains_a_failure_and_nan_values(tmp_path):
    modules_text = fastqc_model_text(TINY).replace("\n1\t38.2\t", "\n1\t30.0\t", 1)
    path = write_fastqc_file(tmp_path, modules_text)
    report = format_report(run_comparison(TINY, path))
    assert "**mean quality** رد شد" in report
    assert "NaN" in report and "۱۰۰ باز یا کمتر" in report


def test_the_files_written_by_the_comparison(tmp_path, fixed60):
    path = write_fastqc_file(tmp_path, fastqc_model_text(fixed60))
    comparison = run_comparison(fixed60, path)
    write_checks_csv(comparison.checks, tmp_path / "checks.csv")
    write_details_csv(comparison.details, tmp_path / "details.csv")
    write_report(comparison, tmp_path / "report.md")
    with open(tmp_path / "checks.csv", newline="") as handle:
        rows = list(csv.reader(handle))
    assert rows[0] == ["check", "result", "largest_difference", "allowed", "where"]
    assert len(rows) == 13 and rows[1][1] == "EXACT"
    with open(tmp_path / "details.csv", newline="") as handle:
        detail_rows = list(csv.reader(handle))
    assert detail_rows[0] == ["module", "where", "statistic", "fastqc", "seqqc", "difference"]
    assert len(detail_rows) == len(comparison.details) + 1
    assert (tmp_path / "report.md").read_text(encoding="utf-8").startswith("# گزارش")


def test_the_table_of_checks(tmp_path, fixed60):
    path = write_fastqc_file(tmp_path, fastqc_model_text(fixed60))
    text = format_checks(compare_fastq_with_fastqc(fixed60, path))
    assert "mean quality" in text and "EXACT" in text
    assert "all checks passed (12 of 12 exactly equal)" in text


# ---- the command `seqqc compare` -------------------------------------------------------

def test_cli_compare_passes(tmp_path, capsys):
    path = write_fastqc_file(tmp_path, fastqc_model_text(TINY))
    assert main(["compare", str(TINY), str(path)]) == 0
    assert "all checks passed" in capsys.readouterr().out


def test_cli_compare_fails_and_writes_the_files(tmp_path, capsys):
    text = fastqc_model_text(TINY).replace("\n1\t38.2\t", "\n1\t30.0\t", 1)
    path = write_fastqc_file(tmp_path, text)
    checks, details, report = tmp_path / "checks.csv", tmp_path / "details.csv", tmp_path / "report.md"
    assert main(["compare", str(TINY), str(path), "--out", str(checks), "--details", str(details), "--report", str(report)]) == 1
    assert "FAILED: mean quality" in capsys.readouterr().out
    assert "FAIL" in checks.read_text()
    assert details.exists() and "رد شد" in report.read_text(encoding="utf-8")


def test_cli_compare_reports_a_missing_file(tmp_path, capsys):
    assert main(["compare", str(TINY), str(tmp_path / "nothing.txt")]) == 1
    assert "nothing.txt" in capsys.readouterr().err


def test_cli_compare_reports_a_file_that_is_not_from_fastqc(tmp_path, capsys):
    path = write_fastqc_file(tmp_path, "hello\n")
    assert main(["compare", str(TINY), str(path)]) == 1
    assert "no FastQC modules" in capsys.readouterr().err
