import csv
import math
import random
import zipfile
from pathlib import Path

import pytest

from seqqc.cli import main
from seqqc.compare import (
    EXACT_LIMIT,
    REQUIRED_CHECKS,
    Check,
    FastQCFormatError,
    compare_fastq_with_fastqc,
    compare_modules,
    format_checks,
    format_report,
    parse_fastqc_data,
    read_fastqc_data,
    run_comparison,
    verdict,
    write_checks_csv,
    write_details_csv,
    write_report,
)
from seqqc.io import read_fastq
from seqqc.pipeline import default_metrics, run_fastq

DATA = Path(__file__).parent / "data"
TINY = DATA / "tiny.fastq"
SAMPLE = DATA / "sample_dna_reads.fastq"
PERCENTILE_CHECKS = {"median quality", "lower quartile", "upper quartile", "10th percentile", "90th percentile"}
ALL = len(REQUIRED_CHECKS)     # 17


# A model of FastQC's data file, written the plain way (sort the values, count the letters).
# It follows FastQC's own rules, but it is NOT produced by FastQC: it lets us test the reader and the
# comparison on any input. The tests marked "real FastQC" below use files written by FastQC 0.12.1.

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
    reads = [(r.seq.upper(), [ord(c) - offset for c in r.qual]) for r in read_fastq(path, offset)]
    lengths = [len(seq) for seq, _ in reads]
    bins = bins or [(i, i) for i in range(1, max(lengths) + 1)]

    def label(a, b):
        return str(a) if a == b else f"{a}-{b}"

    def module(title, header, rows):
        return [f">>{title}\tpass", "#" + "\t".join(header)] + ["\t".join(row) for row in rows] + [">>END_MODULE"]

    gc = sum(seq.count("G") + seq.count("C") for seq, _ in reads)
    acgt = sum(seq.count(x) for seq, _ in reads for x in "ACGT")
    length_text = str(min(lengths)) if min(lengths) == max(lengths) else f"{min(lengths)}-{max(lengths)}"
    out = ["##FastQC\t0.12.1"]
    out += module("Basic Statistics", ["Measure", "Value"], [
        ["Filename", Path(path).name], ["File type", "Conventional base calls"],
        ["Encoding", "Sanger / Illumina 1.9" if offset == 33 else "Illumina 1.5"],
        ["Total Sequences", str(len(reads))], ["Sequence length", length_text], ["%GC", str(100 * gc // acgt)]])

    rows = []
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
        rows.append([label(a, b)] + columns)
    out += module("Per base sequence quality",
                  ["Base", "Mean", "Median", "Lower Quartile", "Upper Quartile", "10th Percentile", "90th Percentile"], rows)

    scores = [sum(q) // len(q) for _, q in reads if q]
    out += module("Per sequence quality scores", ["Quality", "Count"],
                  [[str(s), fmt(scores.count(s))] for s in sorted(set(scores))])

    rows = []
    for a, b in bins:
        letters = "".join(seq[a - 1:b] for seq, _ in reads)
        total = sum(letters.count(x) for x in "GATC")
        rows.append([label(a, b)] + [fmt(100 * letters.count(x) / total) for x in "GATC"])
    out += module("Per base sequence content", ["Base", "G", "A", "T", "C"], rows)

    rows = []
    for a, b in bins:
        letters = "".join(seq[a - 1:b] for seq, _ in reads)
        rows.append([label(a, b), fmt(100 * letters.count("N") / len(letters))])
    out += module("Per base N content", ["Base", "N-Count"], rows)

    out += module("Per sequence GC content", ["GC Content", "Count"],
                  [[str(i), repr(c)] for i, c in enumerate(naive_gc_curve(reads))])
    out += module("Sequence Length Distribution", ["Length", "Count"],
                  [[str(n), fmt(lengths.count(n))] for n in range(min(lengths), max(lengths) + 1)])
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


def model_modules(path):
    return parse_fastqc_data(fastqc_model_text(path))


def check_model(path, modules, **kwargs):
    kwargs.setdefault("fastq_name", path.name)
    return compare_modules(metrics_by_name(path), modules, **kwargs)


def basic_row(modules, key):
    return [row for row in modules["Basic Statistics"]["rows"] if row[0] == key][0]


def write_fastqc_file(tmp_path, text, name="fastqc_data.txt"):
    path = tmp_path / name
    path.write_bytes(text.encode("utf-8"))
    return path


def statuses(checks):
    return {c.name: c.status for c in checks}


# ---- reading FastQC's file: only a complete, well formed file is accepted ----------------

def test_parse_fastqc_data_modules():
    modules = parse_fastqc_data(fastqc_model_text(TINY))
    assert set(modules) == {"Basic Statistics", "Per base sequence quality", "Per sequence quality scores",
                            "Per base sequence content", "Per base N content", "Per sequence GC content",
                            "Sequence Length Distribution"}
    assert len(modules["Per base sequence quality"]["rows"]) == 12


@pytest.mark.parametrize("damage,message", [
    (lambda text: "this is not a FastQC file\n", "no FastQC modules"),
    (lambda text: text.replace("##FastQC\t0.12.1\n", ""), "##FastQC"),
    (lambda text: text[: text.index(">>Per base N content") + 60], "cut off"),
    (lambda text: text.replace(">>END_MODULE\n", "", 1), "not closed"),
    (lambda text: text + ">>Basic Statistics\tpass\n>>END_MODULE\n", "appears twice"),
    (lambda text: text.replace(">>Basic Statistics", ">>Other"), "Basic Statistics"),
])
def test_damaged_fastqc_files_are_rejected(damage, message):
    with pytest.raises(FastQCFormatError, match=message):
        parse_fastqc_data(damage(fastqc_model_text(TINY)))


def test_a_value_that_is_not_a_number_is_an_error(fixed60):
    modules = model_modules(fixed60)
    modules["Per base sequence quality"]["rows"][0][1] = "abc"
    with pytest.raises(FastQCFormatError, match="not a number"):
        check_model(fixed60, modules)


def test_an_unknown_column_is_an_error(fixed60):
    modules = model_modules(fixed60)
    modules["Per base sequence quality"]["header"][1] = "Average"
    with pytest.raises(FastQCFormatError, match="not found"):
        check_model(fixed60, modules)


def test_zip_input(tmp_path):
    archive = tmp_path / "model_fastqc.zip"
    with zipfile.ZipFile(archive, "w") as handle:
        handle.writestr("model_fastqc/fastqc_data.txt", fastqc_model_text(TINY))
        handle.writestr("model_fastqc/summary.txt", "PASS\tBasic Statistics\ttiny.fastq\n")
    assert "Total Sequences" in read_fastqc_data(archive)


@pytest.mark.parametrize("entries", [["something.txt"], ["a/fastqc_data.txt", "b/fastqc_data.txt"]])
def test_a_zip_must_hold_exactly_one_data_file(tmp_path, entries):
    archive = tmp_path / "other.zip"
    with zipfile.ZipFile(archive, "w") as handle:
        for name in entries:
            handle.writestr(name, "x")
    with pytest.raises(FastQCFormatError, match="one fastqc_data.txt"):
        read_fastqc_data(archive)


def test_a_broken_zip_is_an_error(tmp_path):
    path = tmp_path / "broken.zip"
    path.write_bytes(b"this is not a zip")
    with pytest.raises(FastQCFormatError, match="not a valid zip"):
        read_fastqc_data(path)


def test_fastqc_file_with_windows_line_endings_and_trailing_spaces(fixed60):
    text = fastqc_model_text(fixed60).replace("\n", " \r\n")
    modules = parse_fastqc_data(text)
    basic_row(modules, "Filename")[1] = fixed60.name
    assert verdict(check_model(fixed60, modules)) == "PASSED"


# ---- the verdict: a required check that was not made is never a success ------------------

def all_exact():
    return [Check(name, 0.0, "0", "EXACT") for name in REQUIRED_CHECKS]


def test_verdict_passed_only_when_every_required_check_was_made():
    assert verdict(all_exact()) == "PASSED"
    assert verdict([]) == "INCOMPLETE"
    assert verdict(all_exact()[1:]) == "INCOMPLETE"               # a required check is simply absent


def test_verdict_with_a_skipped_or_failed_check():
    checks = all_exact()
    checks[3] = Check(checks[3].name, None, "0", "SKIPPED")
    assert verdict(checks) == "INCOMPLETE"
    checks[5] = Check(checks[5].name, 9.0, "0", "FAIL")
    assert verdict(checks) == "FAILED"                            # a failure wins over "incomplete"


def test_an_optional_check_may_be_skipped():
    checks = all_exact()
    checks[0] = Check(checks[0].name, None, "0", "SKIPPED", required=False)
    assert verdict(checks) == "PASSED"


@pytest.mark.parametrize("module", [
    "Per base sequence quality", "Per base sequence content", "Per base N content",
    "Per sequence GC content", "Per sequence quality scores", "Sequence Length Distribution",
])
def test_a_missing_module_makes_the_comparison_incomplete(tmp_path, module):
    path = tmp_path / "f.fastq"
    make_fastq(path, 150, (30, 30))
    modules = model_modules(path)
    del modules[module]
    checks = check_model(path, modules)
    assert verdict(checks) == "INCOMPLETE"
    assert any(c.status == "SKIPPED" and c.required for c in checks)
    assert not any(c.status == "FAIL" for c in checks)


@pytest.mark.parametrize("key", ["Total Sequences", "Sequence length", "%GC", "Encoding", "Filename"])
def test_a_missing_basic_statistic_makes_the_comparison_incomplete(fixed60, key):
    modules = model_modules(fixed60)
    modules["Basic Statistics"]["rows"].remove(basic_row(modules, key))
    assert verdict(check_model(fixed60, modules)) == "INCOMPLETE"


@pytest.mark.parametrize("module", ["Per base sequence quality", "Per base sequence content", "Per base N content"])
def test_rows_that_do_not_cover_every_position_fail(fixed60, module):
    modules = model_modules(fixed60)
    del modules[module]["rows"][1:]                  # only the first position is left
    checks = check_model(fixed60, modules)
    assert verdict(checks) == "FAILED"
    assert any("rows cover positions 1-1" in c.note for c in checks)
    modules = model_modules(fixed60)
    del modules[module]["rows"][5]                   # a gap in the middle
    assert verdict(check_model(fixed60, modules)) == "FAILED"


def test_a_gc_module_without_every_percentage_fails(fixed60):
    modules = model_modules(fixed60)
    del modules["Per sequence GC content"]["rows"][100]
    checks = by_check_name(check_model(fixed60, modules))
    assert checks["GC distribution (FastQC model)"].status == "FAIL"


# ---- the comparison follows FastQC's rules ---------------------------------------------

def test_a_fixed_length_file_is_exactly_equal(fixed60):
    checks = check_model(fixed60, model_modules(fixed60))
    assert len(checks) == ALL == 17
    assert set(statuses(checks).values()) == {"EXACT"}
    assert verdict(checks) == "PASSED"


def test_grouped_positions_follow_the_fastqc_group_rule(fixed60):
    bins = [(i, i) for i in range(1, 10)] + [(a, a + 4) for a in range(10, 55, 5)] + [(55, 60)]
    text = fastqc_model_text(fixed60, bins=bins)
    assert "\n10-14\t" in text
    assert set(statuses(check_model(fixed60, parse_fastqc_data(text))).values()) == {"EXACT"}


def test_reads_longer_than_100_use_the_cut_length_for_the_gc_curve(tmp_path):
    fastq = tmp_path / "long.fastq"
    make_fastq(fastq, 130, (150, 150))
    assert set(statuses(check_model(fastq, model_modules(fastq))).values()) == {"EXACT"}


def test_reads_of_different_lengths_match_ungrouped_and_grouped(tmp_path):
    fastq = tmp_path / "variable.fastq"
    make_fastq(fastq, 320, (20, 40))        # the far positions have fewer than 100 reads
    for bins in (None, [(1, 10), (11, 20), (21, 30), (31, 40)]):
        checks = check_model(fastq, parse_fastqc_data(fastqc_model_text(fastq, bins=bins)))
        assert set(statuses(checks).values()) == {"EXACT"}, format_checks(checks)
    ungrouped = by_check_name(check_model(fastq, model_modules(fastq)))
    assert "without a FastQC value" in ungrouped["median quality"].note


def test_a_tiny_file_cannot_be_verified():
    checks = check_model(TINY, model_modules(TINY))          # 5 reads: FastQC writes NaN for the percentiles
    assert {c.name for c in checks if c.status == "SKIPPED"} == PERCENTILE_CHECKS
    assert verdict(checks) == "INCOMPLETE"


# ---- real FastQC 0.12.1 output ------------------------------------------------------------
# tests/data/*_fastqc_data.txt were written by FastQC 0.12.1 itself from the FASTQ file of the same name:
# real_SRR6357070_2000: the first 2000 reads of the yeast run SRR6357070 (101 bp);
# real_varlen_400: 400 reads of the same run cut to 20-101 bp (positions with 100 reads or fewer, grouped positions);
# iupac: 300 generated reads with IUPAC codes and lower-case letters; sample_dna_reads: the 10-read course sample.

@pytest.mark.parametrize("name,ending", [("real_SRR6357070_2000", ".fastq.gz"), ("real_varlen_400", ".fastq.gz"), ("iupac", ".fastq")])
def test_real_fastqc_output_is_reproduced_exactly(name, ending):
    checks = compare_fastq_with_fastqc(DATA / f"{name}{ending}", DATA / f"{name}_fastqc_data.txt")
    assert len(checks) == ALL
    assert {c.status for c in checks} == {"EXACT"}, format_checks(checks)
    assert verdict(checks) == "PASSED"


def test_real_fastqc_gives_no_percentiles_for_ten_reads_so_the_result_is_incomplete():
    checks = compare_fastq_with_fastqc(SAMPLE, DATA / "sample_dna_reads_fastqc_data.txt")
    assert {c.name for c in checks if c.status == "SKIPPED"} == PERCENTILE_CHECKS
    assert not any(c.status == "FAIL" for c in checks)
    assert verdict(checks) == "INCOMPLETE"


def test_real_fastqc_output_of_another_file_is_rejected():
    checks = by_check_name(compare_fastq_with_fastqc(
        DATA / "real_varlen_400.fastq.gz", DATA / "real_SRR6357070_2000_fastqc_data.txt"))
    for name in ("input: file name", "total sequences", "input: per-read quality distribution", "mean quality"):
        assert checks[name].status == "FAIL", name


# ---- different inputs are found even when the number of reads is the same -----------------

def test_other_data_with_the_same_name_and_read_count_is_rejected(tmp_path, fixed60):
    other = tmp_path / "other" / "fixed60.fastq"
    other.parent.mkdir()
    make_fastq(other, 250, (60, 60), seed=99)
    checks = by_check_name(check_model(other, model_modules(fixed60)))
    assert checks["total sequences"].status == "EXACT"               # the read count says nothing
    assert checks["input: file name"].status == "EXACT"
    assert checks["input: exact content per position"].status == "FAIL"
    assert checks["input: per-read quality distribution"].status == "FAIL"


def test_one_changed_base_is_found_although_every_metric_is_within_tolerance(tmp_path, fixed60):
    changed = tmp_path / "changed" / "fixed60.fastq"
    changed.parent.mkdir()
    lines = fixed60.read_text().split("\n")
    lines[1] = ("A" if lines[1][0] != "A" else "C") + lines[1][1:]
    changed.write_text("\n".join(lines), newline="\n")
    checks = check_model(changed, model_modules(fixed60))
    named = by_check_name(checks)
    assert named["base content (%)"].status == "PASS"                # 1 base of 250 is only 0.4 %
    assert named["input: exact content per position"].status == "FAIL"
    assert verdict(checks) == "FAILED"


def test_a_renamed_file_fails_unless_it_is_allowed(fixed60):
    modules = model_modules(fixed60)
    basic_row(modules, "Filename")[1] = "original.fastq"
    checks = check_model(fixed60, modules)
    assert by_check_name(checks)["input: file name"].status == "FAIL"
    checks = check_model(fixed60, modules, allow_renamed=True)
    assert by_check_name(checks)["input: file name"].status == "SKIPPED"
    assert verdict(checks) == "PASSED"


def test_the_encoding_must_match_the_offset(fixed60):
    modules = model_modules(fixed60)
    basic_row(modules, "Encoding")[1] = "Illumina 1.5"              # FastQC read it with offset 64
    assert by_check_name(check_model(fixed60, modules))["input: encoding"].status == "FAIL"
    basic_row(modules, "Encoding")[1] = "something new"
    assert verdict(check_model(fixed60, modules)) == "INCOMPLETE"


def test_a_different_length_distribution_is_detected(fixed60):
    modules = model_modules(fixed60)
    modules["Sequence Length Distribution"]["rows"][0][1] = "249.0"
    assert by_check_name(check_model(fixed60, modules))["input: length distribution"].status == "FAIL"


def test_a_different_per_read_quality_distribution_is_detected(fixed60):
    modules = model_modules(fixed60)
    row = modules["Per sequence quality scores"]["rows"][0]
    row[1] = str(float(row[1]) + 1)
    assert by_check_name(check_model(fixed60, modules))["input: per-read quality distribution"].status == "FAIL"


# ---- wrong numbers are found -----------------------------------------------------------

def test_a_wrong_mean_is_detected(fixed60):
    modules = model_modules(fixed60)
    row = modules["Per base sequence quality"]["rows"][0]
    row[1] = str(float(row[1]) + 5.0)
    checks = by_check_name(check_model(fixed60, modules))
    assert checks["mean quality"].status == "FAIL"
    assert checks["mean quality"].value == pytest.approx(5.0)
    assert checks["mean quality"].note == "position 1"
    assert checks["median quality"].status == "EXACT"


def test_a_difference_of_one_in_a_quartile_is_accepted_but_not_exact(fixed60):
    modules = model_modules(fixed60)
    row = modules["Per base sequence quality"]["rows"][0]
    row[3] = str(float(row[3]) + 1.0)                                # lower quartile off by exactly 1
    assert by_check_name(check_model(fixed60, modules))["lower quartile"].status == "PASS"
    row[3] = str(float(row[3]) + 0.5)                                # now off by 1.5
    assert by_check_name(check_model(fixed60, modules))["lower quartile"].status == "FAIL"


def test_nan_in_only_one_tool_is_a_failure(fixed60):
    modules = model_modules(fixed60)
    modules["Per base sequence quality"]["rows"][0][2] = "NaN"        # FastQC says NaN, seqqc has a number
    checks = by_check_name(check_model(fixed60, modules))
    assert checks["median quality"].status == "FAIL"
    assert math.isinf(checks["median quality"].value)


@pytest.mark.parametrize("module,row,column,value,check", [
    ("Per base sequence content", 0, 1, "99.0", "base content (%)"),
    ("Per base N content", 3, 1, "50.0", "N content (%)"),
])
def test_a_wrong_percentage_is_detected(fixed60, module, row, column, value, check):
    modules = model_modules(fixed60)
    modules[module]["rows"][row][column] = value
    assert by_check_name(check_model(fixed60, modules))[check].status == "FAIL"


def test_overall_gc_is_compared_with_the_whole_number_part(fixed60):
    modules = model_modules(fixed60)
    row = basic_row(modules, "%GC")
    row[1] = str(int(row[1]) + 1)
    assert by_check_name(check_model(fixed60, modules))["overall GC%"].status == "PASS"
    row[1] = str(int(row[1]) + 1)
    assert by_check_name(check_model(fixed60, modules))["overall GC%"].status == "FAIL"


def test_a_shifted_gc_curve_is_detected(fixed60):
    modules = model_modules(fixed60)
    rows = modules["Per sequence GC content"]["rows"]
    counts = [row[1] for row in rows]
    for row, count in zip(rows, counts[10:] + counts[:10]):          # shift everything by 10 %
        row[1] = count
    checks = by_check_name(check_model(fixed60, modules))
    assert checks["GC distribution (FastQC model)"].status == "FAIL"


# ---- details, report and files -------------------------------------------------------------

def test_every_compared_number_is_listed(tmp_path, fixed60):
    path = write_fastqc_file(tmp_path, fastqc_model_text(fixed60))
    comparison = run_comparison(fixed60, path)
    assert comparison.info["reads"] == 250 and comparison.info["fastqc_version"] == "0.12.1"
    assert len(comparison.info["fastq_sha256"]) == len(comparison.info["fastqc_sha256"]) == 64
    assert len([d for d in comparison.details if d.module == "Per base sequence quality"]) == 60 * 6
    assert all(d.difference <= EXACT_LIMIT for d in comparison.details)


def test_the_report_states_the_verdict(tmp_path, fixed60):
    path = write_fastqc_file(tmp_path, fastqc_model_text(fixed60))
    report = format_report(run_comparison(fixed60, path))
    assert "**موفق (PASSED):**" in report and "SHA-256" in report
    assert "| mean quality | EXACT |" in report and "| input: file name | EXACT |" in report
    report = format_report(run_comparison(TINY, write_fastqc_file(tmp_path, fastqc_model_text(TINY), "tiny.txt")))
    assert "**ناقص (INCOMPLETE):**" in report and "انجام نشد" in report
    text = fastqc_model_text(TINY).replace("\n1\t38.2\t", "\n1\t30.0\t", 1)
    report = format_report(run_comparison(TINY, write_fastqc_file(tmp_path, text, "wrong.txt")))
    assert "**ناموفق (FAILED):**" in report and "**mean quality** رد شد" in report


def test_the_files_written_by_the_comparison(tmp_path, fixed60):
    path = write_fastqc_file(tmp_path, fastqc_model_text(fixed60))
    comparison = run_comparison(fixed60, path)
    write_checks_csv(comparison.checks, tmp_path / "checks.csv")
    write_details_csv(comparison.details, tmp_path / "details.csv")
    write_report(comparison, tmp_path / "report.md")
    with open(tmp_path / "checks.csv", newline="") as handle:
        rows = list(csv.reader(handle))
    assert rows[0] == ["check", "result", "largest_difference", "allowed", "required", "where"]
    assert len(rows) == ALL + 2 and rows[1][1] == "EXACT" and rows[-1][:2] == ["VERDICT", "PASSED"]
    with open(tmp_path / "details.csv", newline="") as handle:
        assert len(list(csv.reader(handle))) == len(comparison.details) + 1
    assert (tmp_path / "report.md").read_text(encoding="utf-8").startswith("# گزارش")


def test_the_last_line_of_the_table_is_the_verdict(fixed60):
    assert format_checks(check_model(fixed60, model_modules(fixed60))).endswith("RESULT: PASSED (17 of 17 checks exactly equal)")
    assert "RESULT: INCOMPLETE - not verified" in format_checks(check_model(TINY, model_modules(TINY)))


# ---- the command `seqqc compare` and its exit codes -------------------------------------------

def test_cli_compare_passes_with_exit_code_0(tmp_path, capsys, fixed60):
    path = write_fastqc_file(tmp_path, fastqc_model_text(fixed60))
    assert main(["compare", str(fixed60), str(path)]) == 0
    assert "RESULT: PASSED" in capsys.readouterr().out


def test_cli_compare_incomplete_has_exit_code_3(tmp_path, capsys):
    path = write_fastqc_file(tmp_path, fastqc_model_text(TINY))
    assert main(["compare", str(TINY), str(path)]) == 3
    out = capsys.readouterr().out
    assert "RESULT: INCOMPLETE" in out and "RESULT: PASSED" not in out


def test_cli_compare_failed_has_exit_code_1_and_writes_the_files(tmp_path, capsys):
    text = fastqc_model_text(TINY).replace("\n1\t38.2\t", "\n1\t30.0\t", 1)
    path = write_fastqc_file(tmp_path, text)
    checks, details, report = tmp_path / "checks.csv", tmp_path / "details.csv", tmp_path / "report.md"
    assert main(["compare", str(TINY), str(path), "--out", str(checks), "--details", str(details), "--report", str(report)]) == 1
    assert "RESULT: FAILED: input: exact content per position, mean quality" in capsys.readouterr().out
    assert "FAIL" in checks.read_text() and details.exists() and "رد شد" in report.read_text(encoding="utf-8")


def test_cli_compare_allow_renamed(tmp_path, capsys, fixed60):
    modules_text = fastqc_model_text(fixed60).replace("Filename\tfixed60.fastq", "Filename\told.fastq")
    path = write_fastqc_file(tmp_path, modules_text)
    assert main(["compare", str(fixed60), str(path)]) == 1
    assert main(["compare", str(fixed60), str(path), "--allow-renamed"]) == 0


@pytest.mark.parametrize("content,message", [(None, "nothing.txt"), ("hello\n", "no FastQC modules")])
def test_cli_compare_reports_input_errors(tmp_path, capsys, content, message):
    path = tmp_path / "nothing.txt"
    if content is not None:
        path.write_text(content)
    assert main(["compare", str(TINY), str(path)]) == 1
    assert message in capsys.readouterr().err


def test_cli_compare_rejects_an_empty_fastq_file(tmp_path, capsys):
    empty = tmp_path / "empty.fastq"
    empty.write_bytes(b"")
    path = write_fastqc_file(tmp_path, fastqc_model_text(TINY))
    assert main(["compare", str(empty), str(path)]) == 1
    assert "no reads" in capsys.readouterr().err
