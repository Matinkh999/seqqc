"""Compare seqqc results with the data file that FastQC writes (fastqc_data.txt).

A comparison is successful only if EVERY required check could be made and passed:

    PASSED      every required check is EXACT or PASS                      exit code 0
    FAILED      at least one check is FAIL                                 exit code 1
    INCOMPLETE  nothing failed, but a required check could not be made     exit code 3

Before the metrics are compared, the two inputs are checked: the FastQC file must be a
complete data file, and several things that depend only on the reads must agree (file
name, encoding, number of reads, length distribution, per-read quality distribution and
the exact content of every position). Equal read counts alone prove nothing.

For every number it compares, seqqc follows FastQC's own rule (checked against FastQC 0.12.1):

* A group of positions such as "10-14": the mean is the average of the per-position means;
  median, quartiles and 10th/90th percentile are the average of the per-position values over the
  positions that have MORE THAN 100 bases (FastQC writes NaN when there is no such position).
* Percentage of A, C, G, T: the counts of the group are added up and divided by A+C+G+T.
* Percentage of N: N divided by all bases of the group (IUPAC codes are not N).
* %GC in "Basic Statistics": the whole-number part of 100 (G+C) / (A+C+G+T).
* "Per sequence quality scores": the whole-number part of each read's mean quality.
* "Per sequence GC content": FastQC's own model (see metrics/gc_content.py).
"""

import csv
import hashlib
import math
import os
import zipfile
from dataclasses import dataclass, field

from . import __version__
from .metrics.gc_content import fastqc_gc_distribution
from .pipeline import default_metrics, run_fastq

# Largest difference that still counts as "the same result". The checks named "input: ..."
# only count things, so they must be exactly equal.
TOLERANCES = {
    "input: file name": 0,
    "input: encoding": 0,
    "total sequences": 0,
    "sequence length": 0,
    "input: length distribution": 0,
    "input: per-read quality distribution": 0,
    "input: exact content per position": 0,
    "overall GC%": 1.0,          # FastQC reports a whole number
    "mean quality": 0.1,
    "median quality": 1.0,
    "lower quartile": 1.0,
    "upper quartile": 1.0,
    "10th percentile": 1.0,
    "90th percentile": 1.0,
    "base content (%)": 0.5,
    "N content (%)": 0.5,
    "GC distribution (FastQC model)": 0.01,   # reads
}
REQUIRED_CHECKS = tuple(TOLERANCES)          # every one of them is needed for a successful comparison
EXACT_LIMIT = 1e-6   # a difference below this is only rounding of the last decimals: result EXACT
EXIT_CODES = {"PASSED": 0, "FAILED": 1, "INCOMPLETE": 3}

QUALITY_COLUMNS = (  # check name, column of FastQC, key of PerPositionQuality.fastqc_stats()
    ("mean quality", "mean", "mean"),
    ("median quality", "median", "median"),
    ("lower quartile", "lower quartile", "lower_quartile"),
    ("upper quartile", "upper quartile", "upper_quartile"),
    ("10th percentile", "10th percentile", "p10"),
    ("90th percentile", "90th percentile", "p90"),
)


class FastQCFormatError(ValueError):
    """Raised when the FastQC data file cannot be understood or is not complete."""


@dataclass
class Check:
    name: str
    value: float | None   # the largest difference; None when skipped
    allowed: str          # what is allowed, as text
    status: str           # EXACT, PASS, FAIL or SKIPPED
    note: str = ""        # where the largest difference is, or why it was skipped
    required: bool = True

    @property
    def ok(self):
        """True (EXACT/PASS), False (FAIL) or None (SKIPPED)."""
        return None if self.status == "SKIPPED" else self.status != "FAIL"


@dataclass
class Detail:
    module: str
    where: str
    statistic: str
    fastqc: float
    seqqc: float
    difference: float


@dataclass
class Comparison:
    checks: list
    details: list = field(default_factory=list)
    info: dict = field(default_factory=dict)

    @property
    def verdict(self):
        return verdict(self.checks)


def verdict(checks):
    """'PASSED', 'FAILED' or 'INCOMPLETE'. A check that is required but missing is never a success."""
    if any(c.status == "FAIL" for c in checks):
        return "FAILED"
    made = {c.name for c in checks if c.status != "SKIPPED"}
    optional = {c.name for c in checks if not c.required}
    if any(name not in made and name not in optional for name in REQUIRED_CHECKS):
        return "INCOMPLETE"
    return "PASSED"


# ------------------------------------------------------------------ reading FastQC's file

def read_fastqc_data(path):
    """Text of fastqc_data.txt, from the file itself or from the *_fastqc.zip that contains it."""
    path = str(path)
    try:
        if path.lower().endswith(".zip"):
            with zipfile.ZipFile(path) as archive:
                names = [n for n in archive.namelist() if n.rsplit("/", 1)[-1] == "fastqc_data.txt"]
                if len(names) != 1:
                    raise FastQCFormatError(f"the zip file must contain one fastqc_data.txt, it contains {len(names)}")
                return archive.read(names[0]).decode("utf-8")
        with open(path, encoding="utf-8") as handle:
            return handle.read()
    except zipfile.BadZipFile:
        raise FastQCFormatError(f"{path} is not a valid zip file") from None


def parse_fastqc_data(text):
    """{module name: {"status": ..., "header": [...], "rows": [[...], ...]}}.

    The file must be complete: it starts with "##FastQC", every module is closed
    by ">>END_MODULE", no module appears twice and "Basic Statistics" is present.
    """
    modules, current, name, versioned = {}, None, "", False
    for line in text.splitlines():
        if line.startswith("##"):
            versioned = versioned or line.startswith("##FastQC")
        elif line.startswith(">>END_MODULE"):
            if current is None:
                raise FastQCFormatError("'>>END_MODULE' without a module: the file is damaged")
            current = None
        elif line.startswith(">>"):
            if current is not None:
                raise FastQCFormatError(f"module '{name}' is not closed: the file is damaged")
            name, _, status = line[2:].partition("\t")
            if name in modules:
                raise FastQCFormatError(f"module '{name}' appears twice: the file is damaged")
            current = modules[name] = {"status": status.strip(), "header": [], "rows": []}
        elif current is not None and line.startswith("#"):
            current["header"] = line[1:].split("\t")
        elif current is not None and line.strip():
            current["rows"].append(line.split("\t"))
    if not modules:
        raise FastQCFormatError("no FastQC modules found; is this a fastqc_data.txt file?")
    if not versioned:
        raise FastQCFormatError("the '##FastQC <version>' line is missing: this is not a complete FastQC data file")
    if current is not None:
        raise FastQCFormatError(f"the file ends inside module '{name}': it is cut off")
    if "Basic Statistics" not in modules:
        raise FastQCFormatError("module 'Basic Statistics' is missing")
    return modules


def fastqc_version(text):
    for line in text.splitlines():
        if line.startswith("##FastQC"):
            return line[len("##FastQC"):].strip() or "unknown"
    return "unknown"


def _number_from(text, where):
    try:
        return float(text)
    except (TypeError, ValueError):
        raise FastQCFormatError(f"'{text}' is not a number ({where})") from None


def _cell(row, index, module):
    if index >= len(row):
        raise FastQCFormatError(f"a row of module '{module}' has too few columns: {row}")
    return row[index]


def _column(module, name):
    names = [h.strip().lower() for h in module["header"]]
    if name not in names:
        raise FastQCFormatError(f"column '{name}' not found; the columns are: {', '.join(module['header'])}")
    return names.index(name)


def _bin(text):
    """'7' -> (7, 7);  '10-14' -> (10, 14)."""
    first, _, last = text.strip().partition("-")
    try:
        return int(first), int(last or first)
    except ValueError:
        raise FastQCFormatError(f"'{text}' is not a position or a range of positions") from None


def _basic_statistics(modules):
    return {row[0]: row[1].strip() for row in modules.get("Basic Statistics", {"rows": []})["rows"] if len(row) >= 2}


def encoding_offset(encoding):
    """Phred offset that FastQC's 'Encoding' text means (None if it cannot be told)."""
    if any(old in encoding for old in ("Illumina 1.3", "Illumina 1.5", "Illumina <1.3", "Solexa")):
        return 64
    if "Sanger" in encoding or "Illumina 1.9" in encoding:
        return 33
    return None


# ------------------------------------------------------------------ making checks

def _difference(theirs, ours):
    """Absolute difference; NaN in both is no difference, NaN in only one is a very large one."""
    if math.isnan(theirs) and math.isnan(ours):
        return 0.0
    if math.isnan(theirs) or math.isnan(ours):
        return math.inf
    return abs(theirs - ours)


def _status(value, allowed):
    if value <= EXACT_LIMIT:
        return "EXACT"
    return "PASS" if value <= allowed + 1e-9 else "FAIL"


def _skipped(name, reason, required=True):
    return Check(name, None, f"{TOLERANCES[name]:g}", "SKIPPED", reason, required)


def _largest(name, pairs, empty="nothing to compare", missing=0):
    """Check from (difference, where) pairs: the largest difference must stay within the tolerance.

    missing = number of values that FastQC did not give and therefore were not compared.
    """
    allowed = TOLERANCES[name]
    pairs = list(pairs)
    if not pairs:
        return _skipped(name, empty)
    worst, where = max(pairs, key=lambda pair: pair[0])
    status = _status(worst, allowed)
    if status == "EXACT" and where.startswith(("position", "base ", "GC ", "length", "quality")):
        where = "no difference"
    if missing:
        where += f" ({missing} positions without a FastQC value)"
    return Check(name, worst, f"{allowed:g}", status, where)


def _same(name, same, note):
    return Check(name, 0.0 if same else 1.0, "same", "EXACT" if same else "FAIL", note)


def _coverage_problem(rows, max_length):
    """None if the rows cover the positions 1..max_length without gaps, else what is wrong."""
    expected = 1
    for row in rows:
        start, end = _bin(row[0])
        if start != expected or end < start:
            return f"the rows have a gap or overlap at '{row[0].strip()}'"
        expected = end + 1
    if expected - 1 != max_length:
        return f"the rows cover positions 1-{expected - 1}, the reads go up to {max_length}"
    return None


def _mark_incomplete(check, problem):
    return Check(check.name, check.value, check.allowed, "FAIL", problem, check.required)


def compare_modules(by_name, modules, details=None, fastq_name=None, offset=33, allow_renamed=False):
    """List of Check objects: seqqc metrics (by name) against the parsed FastQC modules.

    If a list is given as `details`, one Detail per compared number is added to it.
    fastq_name is the name of the FASTQ file that seqqc read.
    """
    details = [] if details is None else details
    quality, bases = by_name["per_position_quality"], by_name["per_position_bases"]
    read_quality, gc = by_name["read_quality"], by_name["gc_content"]
    lengths = by_name["read_lengths"]
    reads = read_quality.acc
    basic = _basic_statistics(modules)
    max_length = bases.positions
    inputs, metrics = [], []

    def record(module, where, statistic, theirs, ours):
        difference = _difference(theirs, ours)
        details.append(Detail(module, where, statistic, theirs, ours, difference))
        return difference

    # ---- inputs: file name, encoding, number of reads, shortest and longest read
    theirs_name = basic.get("Filename", "")
    if not fastq_name:
        inputs.append(_skipped("input: file name", "the name of the FASTQ file was not given", required=False))
    elif not theirs_name:
        inputs.append(_skipped("input: file name", "FastQC did not write a Filename"))
    elif theirs_name == fastq_name:
        inputs.append(_same("input: file name", True, theirs_name))
    elif allow_renamed:
        inputs.append(_skipped("input: file name", f"renamed: FastQC read '{theirs_name}', seqqc '{fastq_name}'", required=False))
    else:
        inputs.append(_same("input: file name", False, f"FastQC read '{theirs_name}', seqqc read '{fastq_name}' (use --allow-renamed if it is the same file)"))

    encoding = basic.get("Encoding", "")
    theirs_offset = encoding_offset(encoding)
    if theirs_offset is None:
        inputs.append(_skipped("input: encoding", "FastQC's Encoding is missing or unknown"))
    else:
        inputs.append(_same("input: encoding", theirs_offset == offset, f"FastQC '{encoding}', seqqc offset {offset}"))

    if "Total Sequences" in basic:
        theirs = int(_number_from(basic["Total Sequences"], "Total Sequences"))
        inputs.append(_largest("total sequences", [(record("Basic Statistics", "-", "Total Sequences", theirs, reads.reads), f"FastQC {theirs}, seqqc {reads.reads}")]))
    else:
        inputs.append(_skipped("total sequences", "not in the FastQC file"))
    if "Sequence length" in basic:
        low, high = _bin(basic["Sequence length"])
        difference = max(abs(low - reads.min_length), abs(high - reads.max_length))
        record("Basic Statistics", "-", "Sequence length (shortest + longest)", low + high, reads.min_length + reads.max_length)
        inputs.append(_largest("sequence length", [(difference, f"FastQC {basic['Sequence length']}, seqqc {reads.min_length}-{reads.max_length}")]))
    else:
        inputs.append(_skipped("sequence length", "not in the FastQC file"))

    # ---- inputs: how many reads have each length
    module = modules.get("Sequence Length Distribution")
    if module and module["rows"]:
        pairs, inside = [], 0
        for row in module["rows"]:
            start, end = _bin(row[0])
            ours = sum(count for length, count in lengths.counts.items() if start <= length <= end)
            inside += ours
            where = f"length {row[0].strip()}"
            theirs = _number_from(_cell(row, 1, "Sequence Length Distribution"), where)
            pairs.append((record("Sequence Length Distribution", where, "reads", theirs, ours), where))
        outside = reads.reads - inside
        if outside:
            pairs.append((float(outside), f"{outside} reads with a length that FastQC does not list"))
        inputs.append(_largest("input: length distribution", pairs))
    else:
        inputs.append(_skipped("input: length distribution", "module 'Sequence Length Distribution' not found"))

    # ---- inputs: how many reads have each mean quality (every read takes part)
    module = modules.get("Per sequence quality scores")
    if module and module["rows"]:
        theirs_hist = {int(_number_from(row[0], "quality")): _number_from(_cell(row, 1, "Per sequence quality scores"), "count") for row in module["rows"]}
        pairs = []
        for score in sorted(set(theirs_hist) | set(read_quality.mean_hist)):
            where = f"quality {score}"
            pairs.append((record("Per sequence quality scores", where, "reads", theirs_hist.get(score, 0.0), read_quality.mean_hist.get(score, 0)), where))
        inputs.append(_largest("input: per-read quality distribution", pairs))
    else:
        inputs.append(_skipped("input: per-read quality distribution", "module 'Per sequence quality scores' not found"))

    # ---- overall GC%
    if "%GC" in basic:
        ours = (100 * gc.gc) // gc.acgt if gc.acgt else 0          # FastQC keeps the whole-number part
        theirs = _number_from(basic["%GC"], "%GC")
        shown = f"{100 * gc.gc / gc.acgt:.2f}" if gc.acgt else "-"
        metrics.append(_largest("overall GC%", [(record("Basic Statistics", "-", "%GC", theirs, float(ours)), f"FastQC {basic['%GC']}, seqqc {shown}")]))
    else:
        metrics.append(_skipped("overall GC%", "not in the FastQC file"))

    content_diffs, content_missing = [], []     # for the exact-content check of the inputs

    # ---- Per base sequence quality
    title = "Per base sequence quality"
    module = modules.get(title)
    if module and module["rows"]:
        columns = {name: _column(module, header) for name, header, _ in QUALITY_COLUMNS}
        pairs = {name: [] for name, _, _ in QUALITY_COLUMNS}
        missing = {name: 0 for name, _, _ in QUALITY_COLUMNS}
        for row in module["rows"]:
            start, end = _bin(row[0])
            ours = quality.fastqc_stats(start, end)
            where = f"position {row[0].strip()}"
            for name, _, key in QUALITY_COLUMNS:
                theirs = _number_from(_cell(row, columns[name], title), where)
                difference = record(title, where, name, theirs, ours[key])
                if math.isnan(theirs) and math.isnan(ours[key]):
                    missing[name] += 1          # nothing was compared here
                else:
                    pairs[name].append((difference, where))
        problem = _coverage_problem(module["rows"], max_length)
        for name, _, _ in QUALITY_COLUMNS:
            check = _largest(name, pairs[name], "FastQC gives no value: no position has more than 100 bases", missing[name])
            metrics.append(_mark_incomplete(check, problem) if problem else check)
        content_diffs += pairs["mean quality"]
        if problem:
            content_diffs.append((math.inf, problem))
    else:
        metrics += [_skipped(name, f"module '{title}' not found") for name, _, _ in QUALITY_COLUMNS]
        content_missing.append(title)

    # ---- Per base sequence content (percentages of A, C, G, T; N and IUPAC codes are not in the denominator)
    title = "Per base sequence content"
    module = modules.get(title)
    if module and module["rows"]:
        columns = {letter: _column(module, letter.lower()) for letter in "GATC"}
        index = {"A": 0, "C": 1, "G": 2, "T": 3}
        pairs = []
        for row in module["rows"]:
            start, end = _bin(row[0])
            counts = bases.counts_for(start, end)
            acgt = sum(counts[:4])
            for letter, column in columns.items():
                ours = 100 * counts[index[letter]] / acgt if acgt else math.nan
                position = f"position {row[0].strip()}"
                difference = record(title, position, f"{letter} (%)", _number_from(_cell(row, column, title), position), ours)
                pairs.append((difference, f"base {letter}, {position}"))
        problem = _coverage_problem(module["rows"], max_length)
        check = _largest("base content (%)", pairs)
        metrics.append(_mark_incomplete(check, problem) if problem else check)
        content_diffs += pairs
        if problem:
            content_diffs.append((math.inf, problem))
    else:
        metrics.append(_skipped("base content (%)", f"module '{title}' not found"))
        content_missing.append(title)

    # ---- Per base N content
    title = "Per base N content"
    module = modules.get(title)
    if module and module["rows"]:
        pairs = []
        for row in module["rows"]:
            start, end = _bin(row[0])
            counts = bases.counts_for(start, end)
            total = sum(counts)
            ours = 100 * counts[4] / total if total else math.nan
            where = f"position {row[0].strip()}"
            pairs.append((record(title, where, "N (%)", _number_from(_cell(row, 1, title), where), ours), where))
        problem = _coverage_problem(module["rows"], max_length)
        check = _largest("N content (%)", pairs)
        metrics.append(_mark_incomplete(check, problem) if problem else check)
        content_diffs += pairs
        if problem:
            content_diffs.append((math.inf, problem))
    else:
        metrics.append(_skipped("N content (%)", f"module '{title}' not found"))
        content_missing.append(title)

    # ---- Per sequence GC content: FastQC's curve against the same model applied to seqqc's own counts
    title = "Per sequence GC content"
    module = modules.get(title)
    if module and module["rows"]:
        theirs = {int(_number_from(row[0], "GC")): _number_from(_cell(row, 1, title), "count") for row in module["rows"]}
        ours = fastqc_gc_distribution(gc.length_gc)
        pairs = []
        for percent in range(101):
            value = theirs.get(percent, 0.0)
            if value or ours[percent]:
                where = f"GC {percent}%"
                pairs.append((record(title, where, "count", value, ours[percent]), where))
        check = _largest("GC distribution (FastQC model)", pairs)
        if sorted(theirs) != list(range(101)):
            check = _mark_incomplete(check, "the module must list every GC percentage from 0 to 100")
        metrics.append(check)
    else:
        metrics.append(_skipped("GC distribution (FastQC model)", f"module '{title}' not found"))

    # ---- inputs: the content of every position must be EXACTLY the same, not only close
    if content_missing:
        inputs.append(_skipped("input: exact content per position", f"module '{content_missing[0]}' not found"))
    else:
        inputs.append(_largest("input: exact content per position", content_diffs))
    return inputs + metrics


def sha256_of(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def run_comparison(fastq_path, fastqc_path, offset=33, allow_renamed=False):
    """Check both inputs, run seqqc on the FASTQ file and compare it with FastQC's data file (or zip)."""
    text = read_fastqc_data(fastqc_path)
    modules = parse_fastqc_data(text)
    metrics = default_metrics(offset)
    run_fastq(fastq_path, metrics, offset)           # validates every record of the FASTQ file
    by_name = {metric.name: metric for metric in metrics}
    acc = by_name["read_quality"].acc
    if acc.reads == 0:
        raise FastQCFormatError(f"there are no reads in {fastq_path}: nothing to compare")
    details = []
    name = os.path.basename(str(fastq_path))
    checks = compare_modules(by_name, modules, details, name, offset, allow_renamed)
    basic = _basic_statistics(modules)
    info = {
        "fastq": name,
        "fastq_mb": os.path.getsize(fastq_path) / 1e6,
        "fastq_sha256": sha256_of(fastq_path),
        "reads": acc.reads, "bases": acc.bases, "min_length": acc.min_length, "max_length": acc.max_length,
        "offset": offset,
        "fastqc_file": os.path.basename(str(fastqc_path)),
        "fastqc_sha256": sha256_of(fastqc_path),
        "fastqc_version": fastqc_version(text),
        "fastqc_filename": basic.get("Filename", ""),
        "fastqc_encoding": basic.get("Encoding", ""),
        "seqqc_version": __version__,
    }
    return Comparison(checks, details, info)


def compare_fastq_with_fastqc(fastq_path, fastqc_path, offset=33, allow_renamed=False):
    """Only the list of checks (see run_comparison for the verdict, details and input information)."""
    return run_comparison(fastq_path, fastqc_path, offset, allow_renamed).checks


# ------------------------------------------------------------------ output

def _number(value, digits=6):
    if value is None:
        return "-"
    if math.isnan(value):
        return "NaN"
    if math.isinf(value):
        return "inf"
    return f"{value:.{digits}g}"


def verdict_line(checks):
    result = verdict(checks)
    if result == "PASSED":
        exact = sum(1 for c in checks if c.status == "EXACT")
        return f"RESULT: PASSED ({exact} of {len(checks)} checks exactly equal)"
    if result == "FAILED":
        return "RESULT: FAILED: " + ", ".join(c.name for c in checks if c.status == "FAIL")
    skipped = ", ".join(c.name for c in checks if c.status == "SKIPPED" and c.required)
    return f"RESULT: INCOMPLETE - not verified, these required checks could not be made: {skipped}"


def format_checks(checks):
    """Text table of the checks, and a last line with the verdict."""
    lines = [f"{'check':<38}{'result':<9}{'difference':>12}{'allowed':>9}   where / why"]
    for c in checks:
        lines.append(f"{c.name:<38}{c.status:<9}{_number(c.value, 4):>12}{c.allowed:>9}   {c.note}")
    lines += ["", verdict_line(checks)]
    return "\n".join(lines)


def write_checks_csv(checks, path):
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["check", "result", "largest_difference", "allowed", "required", "where"])
        for c in checks:
            writer.writerow([c.name, c.status, "" if c.value is None else _number(c.value, 8), c.allowed,
                             "yes" if c.required else "no", c.note])
        writer.writerow(["VERDICT", verdict(checks), "", "", "", ""])


def write_details_csv(details, path):
    """One row for every number that was compared (FastQC value, seqqc value and their difference)."""
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["module", "where", "statistic", "fastqc", "seqqc", "difference"])
        for d in details:
            writer.writerow([d.module, d.where, d.statistic, _number(d.fastqc, 10), _number(d.seqqc, 10), _number(d.difference, 4)])


HINTS = {
    "input: file name": "FastQC روی فایلی با نام دیگر اجرا شده است. اگر فقط نام عوض شده، `--allow-renamed` را بزن.",
    "input: encoding": "offset درست را با `--offset` بده (۳۳ یا ۶۴).",
    "total sequences": "تعداد خوانش‌ها فرق دارد: دو فایل یا دو زیرمجموعه‌ی مختلف.",
    "sequence length": "کوتاه‌ترین یا بلندترین خوانش فرق دارد: فایل یکسان نیست.",
    "input: length distribution": "توزیع طول خوانش‌ها فرق دارد: فایل یکسان نیست.",
    "input: per-read quality distribution": "توزیع میانگین کیفیت خوانش‌ها فرق دارد: فایل یا offset یکسان نیست.",
    "input: exact content per position": "محتوای موقعیت‌ها دقیقاً یکی نیست: دو ابزار داده‌ی یکسان نخوانده‌اند.",
    "overall GC%": "اختلاف بیش از ۱ یعنی شمارش بازها فرق دارد.",
    "mean quality": "اگر offset غلط باشد همه‌ی میانگین‌ها جابه‌جا می‌شوند؛ Encoding را ببین.",
    "median quality": "قاعده‌ی صدک یا بازه‌بندی با FastQC فرق دارد یا داده یکی نیست.",
    "lower quartile": "مثل میانه.",
    "upper quartile": "مثل میانه.",
    "10th percentile": "مثل میانه.",
    "90th percentile": "مثل میانه.",
    "base content (%)": "شمارش A/C/G/T فرق دارد.",
    "N content (%)": "شمارش N فرق دارد.",
    "GC distribution (FastQC model)": "طول کوتاه‌شده یا شمارش G و C خوانش‌ها فرق دارد.",
}

_VERDICT_TEXT = {
    "PASSED": "**موفق (PASSED):** همه‌ی بررسی‌های ضروری انجام شد و قبول بود.",
    "FAILED": "**ناموفق (FAILED):** دست‌کم یک بررسی رد شد.",
    "INCOMPLETE": "**ناقص (INCOMPLETE):** چیزی رد نشد، ولی دست‌کم یک بررسی ضروری انجام‌نشدنی بود؛ این مقایسه را نباید موفق حساب کرد.",
}


def format_report(comparison):
    """The comparison as a Markdown report (in Persian, with the technical terms in English)."""
    info, checks, details = comparison.info, comparison.checks, comparison.details
    result = comparison.verdict
    counts = {s: sum(1 for c in checks if c.status == s) for s in ("EXACT", "PASS", "FAIL", "SKIPPED")}
    lengths = str(info["min_length"]) if info["min_length"] == info["max_length"] else f"{info['min_length']} تا {info['max_length']}"
    out = ["# گزارش مقایسه‌ی seqqc با FastQC", "", "## نتیجه‌ی نهایی", "", _VERDICT_TEXT[result], ""]
    out.append(f"از {len(checks)} بررسی: EXACT = {counts['EXACT']}، PASS = {counts['PASS']}، FAIL = {counts['FAIL']}، SKIPPED = {counts['SKIPPED']}.")
    out += ["", "## داده", ""]
    out.append(f"- فایل FASTQ: `{info['fastq']}` ({info['fastq_mb']:.1f} مگابایت، {info['reads']:,} خوانش، {info['bases']:,} باز، طول خوانش: {lengths})")
    out.append(f"  - SHA-256: `{info['fastq_sha256']}`")
    out.append(f"- خروجی اصلی FastQC: `{info['fastqc_file']}` (نسخه‌ی FastQC: {info['fastqc_version']}؛ نام فایل داخل آن: `{info['fastqc_filename']}`؛ Encoding: {info['fastqc_encoding']})")
    out.append(f"  - SHA-256: `{info['fastqc_sha256']}`")
    out.append(f"- seqqc نسخه‌ی {info['seqqc_version']}، offset برابر {info['offset']}")
    out += ["", "EXACT یعنی اختلاف کمتر از 1e-6؛ PASS یعنی اختلاف در حد مجاز؛ SKIPPED یعنی بررسی انجام نشد.", ""]
    inputs = [c for c in checks if c.name.startswith("input:") or c.name in ("total sequences", "sequence length")]
    for heading, group in (("## بررسی ورودی‌ها (آیا هر دو ابزار یک داده را خوانده‌اند؟)", inputs),
                           ("## مقایسه‌ی شاخص‌ها", [c for c in checks if c not in inputs])):
        out += [heading, "", "| بررسی | نتیجه | بیشترین اختلاف | حد مجاز | جا یا دلیل |", "| --- | --- | --- | --- | --- |"]
        out += [f"| {c.name} | {c.status} | {_number(c.value, 4)} | {c.allowed} | {c.note} |" for c in group]
        out.append("")
    out.append("اثرانگشت داده از خود خروجی FastQC ساخته می‌شود (FastQC هش فایل را ذخیره نمی‌کند)؛ پس مثلاً جابه‌جا شدن ترتیب خوانش‌ها قابل تشخیص نیست، ولی روی هیچ شاخصی هم اثر ندارد.")

    finite = sorted((d for d in details if math.isfinite(d.difference) and d.difference > EXACT_LIMIT), key=lambda d: -d.difference)
    out += ["", "## اختلاف عددی هر شاخص", ""]
    out.append(f"در مجموع {len(details):,} عدد مقایسه شد (همه در فایل CSV جزئیات).")
    if finite:
        out += ["", "۱۰ بزرگ‌ترین اختلاف:", "", "| ماژول | جا | شاخص | FastQC | seqqc | اختلاف |", "| --- | --- | --- | --- | --- | --- |"]
        out += [f"| {d.module} | {d.where} | {d.statistic} | {_number(d.fastqc, 8)} | {_number(d.seqqc, 8)} | {_number(d.difference, 3)} |" for d in finite[:10]]
    else:
        noise = max((d.difference for d in details if math.isfinite(d.difference)), default=0.0)
        out.append(f"هیچ اختلافی بزرگ‌تر از 1e-6 دیده نشد (بزرگ‌ترین مقدار {_number(noise, 2)}: فقط گرد کردن عدد اعشاری).")

    out += ["", "## توضیح اختلاف‌ها و موارد انجام‌نشده", ""]
    notes = []
    for c in checks:
        if c.status == "FAIL":
            notes.append(f"- **{c.name}** رد شد ({c.note}). {HINTS.get(c.name, '')}")
        elif c.status == "PASS":
            notes.append(f"- {c.name}: اختلاف کوچک {_number(c.value, 4)} در {c.note}؛ در حد مجاز.")
        elif c.status == "SKIPPED":
            notes.append(f"- {c.name} انجام نشد: {c.note}" + ("" if c.required else " (اختیاری)"))
    nan_both = sum(1 for d in details if math.isnan(d.fastqc) and math.isnan(d.seqqc))
    if nan_both:
        notes.append(f"- {nan_both} مقدار را FastQC NaN نوشته است (موقعیت‌های ۱۰۰ باز یا کمتر)؛ این مقدارها مقایسه نشده‌اند.")
    out += notes or ["- اختلاف یا مورد انجام‌نشده‌ای نبود."]
    out += ["", "## تفاوت‌های تعریفی (خروجی CSV خود seqqc و FastQC)", ""]
    out += [
        "- `per_position_quality.csv` هر موقعیت را جدا می‌دهد و برای موقعیت‌های ۱۰۰ باز یا کمتر هم میانه و چارک دارد (FastQC آنجا NaN می‌دهد).",
        "- `per_position_bases.csv` درصدها را از همه‌ی بازها (با N و کدهای IUPAC) حساب می‌کند؛ FastQC درصد A/C/G/T را فقط از A+C+G+T.",
        "- GC کل: seqqc عدد اعشاری می‌دهد، FastQC فقط بخش صحیح.",
        "- `gc_distribution.csv` هیستوگرام ساده‌ی GC% خوانش‌هاست؛ منحنی FastQC مدل‌شده و روی طول کوتاه‌شده است.",
        "",
        "ماژول‌هایی از FastQC که seqqc ندارد: Per tile sequence quality، Sequence Duplication Levels، Overrepresented sequences و Adapter Content. قاعده‌های محاسبه در `docs/compare_with_fastqc.md` است.",
    ]
    return "\n".join(out) + "\n"


def write_report(comparison, path):
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(format_report(comparison))
