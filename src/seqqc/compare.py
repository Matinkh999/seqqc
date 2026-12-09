"""Compare seqqc results with the data file that FastQC writes (fastqc_data.txt).

FastQC may report ranges of positions ("10-14") instead of single positions for long
reads. seqqc keeps the counts of every single position, so it adds them up over the
same range and the two tools can be compared bin by bin.
"""

import csv
import math
import zipfile
from dataclasses import dataclass

from .pipeline import default_metrics, run_fastq

# What counts as "the same result" (the first comparison with FastQC, see the proposal).
TOLERANCES = {
    "total sequences": 0,
    "sequence length": 0,
    "overall GC%": 1.0,        # FastQC reports a whole number
    "mean quality": 0.1,
    "median quality": 1.0,
    "lower quartile": 1.0,
    "upper quartile": 1.0,
    "10th percentile": 1.0,
    "90th percentile": 1.0,
    "base content (%)": 0.5,
    "N content (%)": 0.5,
    "GC distribution (correlation)": 0.99,
}


class FastQCFormatError(ValueError):
    """Raised when the FastQC data file cannot be understood."""


@dataclass
class Check:
    name: str
    value: float | None   # the largest difference (or the correlation); None when skipped
    allowed: str          # what is allowed, as text
    ok: bool | None       # None = skipped
    note: str = ""        # where the largest difference is


# ------------------------------------------------------------------ reading FastQC's file

def read_fastqc_data(path):
    """Text of fastqc_data.txt, from the file itself or from the *_fastqc.zip that contains it."""
    path = str(path)
    if path.lower().endswith(".zip"):
        with zipfile.ZipFile(path) as archive:
            for name in archive.namelist():
                if name.endswith("fastqc_data.txt"):
                    return archive.read(name).decode("utf-8")
        raise FastQCFormatError("there is no fastqc_data.txt inside the zip file")
    with open(path, encoding="utf-8") as handle:
        return handle.read()


def parse_fastqc_data(text):
    """{module name: {"status": ..., "header": [...], "rows": [[...], ...]}}."""
    modules, current = {}, None
    for line in text.splitlines():
        if line.startswith("##"):
            continue                      # "##FastQC <version>"
        if line.startswith(">>END_MODULE"):
            current = None
        elif line.startswith(">>"):
            name, _, status = line[2:].partition("\t")
            current = modules[name] = {"status": status, "header": [], "rows": []}
        elif current is not None and line.startswith("#"):
            current["header"] = line[1:].split("\t")
        elif current is not None and line.strip():
            current["rows"].append(line.split("\t"))
    if not modules:
        raise FastQCFormatError("no FastQC modules found; is this a fastqc_data.txt file?")
    return modules


def _column(module, name):
    names = [h.strip().lower() for h in module["header"]]
    if name not in names:
        raise FastQCFormatError(f"column '{name}' not found; the columns are: {', '.join(module['header'])}")
    return names.index(name)


def _bin(text):
    """'7' -> (7, 7);  '10-14' -> (10, 14)."""
    first, _, last = text.strip().partition("-")
    return int(first), int(last or first)


def pearson(xs, ys):
    """Correlation of two lists of numbers (1.0 if both are constant and equal)."""
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    if sxx == 0 or syy == 0:
        return 1.0 if list(xs) == list(ys) else 0.0
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / math.sqrt(sxx * syy)


# ------------------------------------------------------------------ the checks

def _largest(name, pairs):
    """Check from (difference, where) pairs: the largest difference must stay within the tolerance."""
    allowed = TOLERANCES[name]
    pairs = list(pairs)
    if not pairs:
        return Check(name, None, f"{allowed:g}", None, "nothing to compare")
    worst, where = max(pairs, key=lambda pair: pair[0])
    return Check(name, worst, f"{allowed:g}", worst <= allowed + 1e-9, where)


def _skipped(name, reason):
    return Check(name, None, "-", None, reason)


def compare_modules(by_name, modules):
    """List of Check objects: seqqc metrics (by name) against the parsed FastQC modules."""
    quality, bases = by_name["per_position_quality"], by_name["per_position_bases"]
    reads, gc = by_name["read_quality"].acc, by_name["gc_content"]
    checks = []

    # ---- Basic Statistics
    basic = modules.get("Basic Statistics")
    values = {row[0]: row[1] for row in basic["rows"] if len(row) >= 2} if basic else {}
    if "Total Sequences" in values:
        theirs = int(float(values["Total Sequences"]))
        checks.append(_largest("total sequences", [(abs(theirs - reads.reads), f"FastQC {theirs}, seqqc {reads.reads}")]))
    else:
        checks.append(_skipped("total sequences", "not in the FastQC file"))
    if "Sequence length" in values:
        low, high = _bin(values["Sequence length"])
        diff = abs(low - reads.min_length) + abs(high - reads.max_length)
        checks.append(_largest("sequence length", [(diff, f"FastQC {values['Sequence length']}, seqqc {reads.min_length}-{reads.max_length}")]))
    else:
        checks.append(_skipped("sequence length", "not in the FastQC file"))
    if "%GC" in values:
        ours = gc.result()["gc_percent"]
        checks.append(_largest("overall GC%", [(abs(float(values["%GC"]) - ours), f"FastQC {values['%GC']}, seqqc {ours:.2f}")]))
    else:
        checks.append(_skipped("overall GC%", "not in the FastQC file"))

    # ---- Per base sequence quality
    module = modules.get("Per base sequence quality")
    if module and module["rows"]:
        names = [("mean quality", "mean", "mean"), ("median quality", "median", "median"),
                 ("lower quartile", "lower quartile", "lower_quartile"), ("upper quartile", "upper quartile", "upper_quartile"),
                 ("10th percentile", "10th percentile", "p10"), ("90th percentile", "90th percentile", "p90")]
        columns = {title: _column(module, header) for title, header, _ in names}
        diffs = {title: [] for title, _, _ in names}
        for row in module["rows"]:
            start, end = _bin(row[0])
            ours = quality.stats(start, end)
            for title, _, key in names:
                theirs = float(row[columns[title]])
                diffs[title].append((abs(theirs - ours[key]) if ours else math.inf, f"position {row[0]}"))
        checks += [_largest(title, diffs[title]) for title, _, _ in names]
    else:
        checks.append(_skipped("mean quality", "module 'Per base sequence quality' not found"))

    # ---- Per base sequence content (percentages of A, C, G, T; N is not in the denominator)
    module = modules.get("Per base sequence content")
    if module and module["rows"]:
        columns = {letter: _column(module, letter.lower()) for letter in "GATC"}
        index = {"A": 0, "C": 1, "G": 2, "T": 3}
        diffs = []
        for row in module["rows"]:
            start, end = _bin(row[0])
            counts = bases.counts_for(start, end)
            acgt = sum(counts[:4])
            for letter, column in columns.items():
                ours = 100 * counts[index[letter]] / acgt if acgt else 0.0
                diffs.append((abs(float(row[column]) - ours), f"base {letter}, position {row[0]}"))
        checks.append(_largest("base content (%)", diffs))
    else:
        checks.append(_skipped("base content (%)", "module 'Per base sequence content' not found"))

    # ---- Per base N content (percentage of reads that have an N at that position)
    module = modules.get("Per base N content")
    if module and module["rows"]:
        diffs = []
        for row in module["rows"]:
            start, end = _bin(row[0])
            counts = bases.counts_for(start, end)
            total = sum(counts)
            ours = 100 * counts[4] / total if total else 0.0
            diffs.append((abs(float(row[1]) - ours), f"position {row[0]}"))
        checks.append(_largest("N content (%)", diffs))
    else:
        checks.append(_skipped("N content (%)", "module 'Per base N content' not found"))

    # ---- Per sequence GC content (distribution of GC% over the reads)
    module = modules.get("Per sequence GC content")
    if module and module["rows"]:
        theirs = [0.0] * 101
        for row in module["rows"]:
            theirs[int(float(row[0]))] = float(row[1])
        r = pearson(theirs, [float(c) for c in gc.hist])
        allowed = TOLERANCES["GC distribution (correlation)"]
        note = f"FastQC counts {sum(theirs):.1f}, seqqc counts {sum(gc.hist)}"
        checks.append(Check("GC distribution (correlation)", r, f">= {allowed:g}", r >= allowed - 1e-9, note))
    else:
        checks.append(_skipped("GC distribution (correlation)", "module 'Per sequence GC content' not found"))
    return checks


def compare_fastq_with_fastqc(fastq_path, fastqc_path, offset=33):
    """Run seqqc on the FASTQ file and compare it with FastQC's data file (or zip)."""
    modules = parse_fastqc_data(read_fastqc_data(fastqc_path))
    metrics = default_metrics(offset)
    run_fastq(fastq_path, metrics, offset)
    return compare_modules({metric.name: metric for metric in metrics}, modules)


# ------------------------------------------------------------------ output

def _result_text(check):
    return "SKIPPED" if check.ok is None else ("PASS" if check.ok else "FAIL")


def format_checks(checks):
    """Text table of the checks, and a last line with the verdict."""
    lines = [f"{'check':<32}{'result':<10}{'value':>10}{'allowed':>9}   where"]
    for c in checks:
        value = "-" if c.value is None else ("inf" if math.isinf(c.value) else f"{c.value:.4f}")
        lines.append(f"{c.name:<32}{_result_text(c):<10}{value:>10}{c.allowed:>9}   {c.note}")
    failed = [c.name for c in checks if c.ok is False]
    lines.append("")
    lines.append("all checks passed" if not failed else "FAILED: " + ", ".join(failed))
    return "\n".join(lines)


def write_checks_csv(checks, path):
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["check", "result", "value", "allowed", "where"])
        for c in checks:
            writer.writerow([c.name, _result_text(c), "" if c.value is None else f"{c.value:.4f}", c.allowed, c.note])
