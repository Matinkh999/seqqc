"""Compare seqqc results with the data file that FastQC writes (fastqc_data.txt).

For every number it compares, seqqc follows FastQC's own rule, so that the two tools
can be compared one by one. The rules (checked against FastQC's source) are:

* A group of positions such as "10-14": the mean is the average of the per-position means;
  median, quartiles and 10th/90th percentile are the average of the per-position values over the
  positions that have MORE THAN 100 bases (FastQC writes NaN when there is no such position).
* Percentage of A, C, G, T: the counts of the group are added up and divided by A+C+G+T (no N).
* Percentage of N: N divided by all bases of the group.
* %GC in "Basic Statistics": the whole-number part of 100 (G+C) / (A+C+G+T).
* "Per sequence GC content": FastQC's own model (see metrics/gc_content.py).
"""

import csv
import math
import os
import zipfile
from dataclasses import dataclass, field

from . import __version__
from .metrics.gc_content import fastqc_gc_distribution
from .pipeline import default_metrics, run_fastq

# Largest difference that still counts as "the same result" (the proposal's acceptance criteria).
TOLERANCES = {
    "total sequences": 0,
    "sequence length": 0,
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
EXACT_LIMIT = 1e-6   # a difference below this is only rounding of the last decimals: result EXACT


class FastQCFormatError(ValueError):
    """Raised when the FastQC data file cannot be understood."""


@dataclass
class Check:
    name: str
    value: float | None   # the largest difference; None when skipped
    allowed: str          # what is allowed, as text
    status: str           # EXACT, PASS, FAIL or SKIPPED
    note: str = ""        # where the largest difference is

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
            current = modules[name] = {"status": status.strip(), "header": [], "rows": []}
        elif current is not None and line.startswith("#"):
            current["header"] = line[1:].split("\t")
        elif current is not None and line.strip():
            current["rows"].append(line.split("\t"))
    if not modules:
        raise FastQCFormatError("no FastQC modules found; is this a fastqc_data.txt file?")
    return modules


def fastqc_version(text):
    for line in text.splitlines():
        if line.startswith("##FastQC"):
            return line.partition("\t")[2].strip() or line[len("##FastQC"):].strip()
    return "unknown"


def _column(module, name):
    names = [h.strip().lower() for h in module["header"]]
    if name not in names:
        raise FastQCFormatError(f"column '{name}' not found; the columns are: {', '.join(module['header'])}")
    return names.index(name)


def _bin(text):
    """'7' -> (7, 7);  '10-14' -> (10, 14)."""
    first, _, last = text.strip().partition("-")
    return int(first), int(last or first)


# ------------------------------------------------------------------ the checks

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


def _largest(name, pairs):
    """Check from (difference, where) pairs: the largest difference must stay within the tolerance."""
    allowed = TOLERANCES[name]
    pairs = list(pairs)
    if not pairs:
        return Check(name, None, f"{allowed:g}", "SKIPPED", "nothing to compare")
    worst, where = max(pairs, key=lambda pair: pair[0])
    if worst <= EXACT_LIMIT and where.startswith(("position", "base ", "GC ")):
        where = "no difference"
    return Check(name, worst, f"{allowed:g}", _status(worst, allowed), where)


def _skipped(name, reason):
    return Check(name, None, "-", "SKIPPED", reason)


def compare_modules(by_name, modules, details=None):
    """List of Check objects: seqqc metrics (by name) against the parsed FastQC modules.

    If a list is given as `details`, one Detail per compared number is added to it.
    """
    details = [] if details is None else details
    quality, bases = by_name["per_position_quality"], by_name["per_position_bases"]
    reads, gc = by_name["read_quality"].acc, by_name["gc_content"]
    checks = []

    def record(module, where, statistic, theirs, ours):
        difference = _difference(theirs, ours)
        details.append(Detail(module, where, statistic, theirs, ours, difference))
        return difference

    # ---- Basic Statistics
    basic = modules.get("Basic Statistics")
    values = {row[0]: row[1] for row in basic["rows"] if len(row) >= 2} if basic else {}
    if "Total Sequences" in values:
        theirs = int(float(values["Total Sequences"]))
        checks.append(_largest("total sequences", [(record("Basic Statistics", "-", "Total Sequences", theirs, reads.reads), f"FastQC {theirs}, seqqc {reads.reads}")]))
    else:
        checks.append(_skipped("total sequences", "not in the FastQC file"))
    if "Sequence length" in values:
        low, high = _bin(values["Sequence length"])
        difference = record("Basic Statistics", "-", "Sequence length (shortest + longest)", low + high, reads.min_length + reads.max_length)
        difference = max(difference, abs(low - reads.min_length) + abs(high - reads.max_length))
        checks.append(_largest("sequence length", [(difference, f"FastQC {values['Sequence length'].strip()}, seqqc {reads.min_length}-{reads.max_length}")]))
    else:
        checks.append(_skipped("sequence length", "not in the FastQC file"))
    if "%GC" in values:
        ours = (100 * gc.gc) // gc.acgt if gc.acgt else 0          # FastQC keeps the whole-number part
        theirs = float(values["%GC"])
        checks.append(_largest("overall GC%", [(record("Basic Statistics", "-", "%GC", theirs, float(ours)), f"FastQC {values['%GC'].strip()}, seqqc {100 * gc.gc / gc.acgt:.2f}")]))
    else:
        checks.append(_skipped("overall GC%", "not in the FastQC file"))

    # ---- Per base sequence quality
    module = modules.get("Per base sequence quality")
    if module and module["rows"]:
        wanted = [("mean quality", "mean", "mean"), ("median quality", "median", "median"),
                  ("lower quartile", "lower quartile", "lower_quartile"), ("upper quartile", "upper quartile", "upper_quartile"),
                  ("10th percentile", "10th percentile", "p10"), ("90th percentile", "90th percentile", "p90")]
        columns = {title: _column(module, header) for title, header, _ in wanted}
        diffs = {title: [] for title, _, _ in wanted}
        for row in module["rows"]:
            start, end = _bin(row[0])
            ours = quality.fastqc_stats(start, end)
            for title, _, key in wanted:
                theirs = float(row[columns[title]])
                where = f"position {row[0].strip()}"
                diffs[title].append((record("Per base sequence quality", where, title, theirs, ours[key]), where))
        checks += [_largest(title, diffs[title]) for title, _, _ in wanted]
    else:
        checks.append(_skipped("mean quality", "module 'Per base sequence quality' not found"))

    # ---- Per base sequence content (percentages of A, C, G, T; N is not in the denominator)
    module = modules.get("Per base sequence content")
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
                where = f"base {letter}, position {row[0].strip()}"
                pairs.append((record("Per base sequence content", f"position {row[0].strip()}", f"{letter} (%)", float(row[column]), ours), where))
        checks.append(_largest("base content (%)", pairs))
    else:
        checks.append(_skipped("base content (%)", "module 'Per base sequence content' not found"))

    # ---- Per base N content (percentage of the bases that are N)
    module = modules.get("Per base N content")
    if module and module["rows"]:
        pairs = []
        for row in module["rows"]:
            start, end = _bin(row[0])
            counts = bases.counts_for(start, end)
            total = sum(counts)
            ours = 100 * counts[4] / total if total else math.nan
            where = f"position {row[0].strip()}"
            pairs.append((record("Per base N content", where, "N (%)", float(row[1]), ours), where))
        checks.append(_largest("N content (%)", pairs))
    else:
        checks.append(_skipped("N content (%)", "module 'Per base N content' not found"))

    # ---- Per sequence GC content: FastQC's curve against the same model applied to seqqc's own counts
    module = modules.get("Per sequence GC content")
    if module and module["rows"]:
        theirs = [0.0] * 101
        for row in module["rows"]:
            theirs[int(float(row[0]))] = float(row[1])
        ours = fastqc_gc_distribution(gc.length_gc)
        pairs = []
        for percent in range(101):
            if theirs[percent] or ours[percent]:
                where = f"GC {percent}%"
                pairs.append((record("Per sequence GC content", where, "count", theirs[percent], ours[percent]), where))
        checks.append(_largest("GC distribution (FastQC model)", pairs))
    else:
        checks.append(_skipped("GC distribution (FastQC model)", "module 'Per sequence GC content' not found"))
    return checks


def run_comparison(fastq_path, fastqc_path, offset=33):
    """Run seqqc on the FASTQ file and compare it with FastQC's data file (or zip)."""
    text = read_fastqc_data(fastqc_path)
    modules = parse_fastqc_data(text)
    metrics = default_metrics(offset)
    run_fastq(fastq_path, metrics, offset)
    by_name = {metric.name: metric for metric in metrics}
    details = []
    checks = compare_modules(by_name, modules, details)
    basic = {row[0]: row[1].strip() for row in modules.get("Basic Statistics", {"rows": []})["rows"] if len(row) >= 2}
    acc = by_name["read_quality"].acc
    info = {
        "fastq": os.path.basename(str(fastq_path)),
        "fastq_mb": os.path.getsize(fastq_path) / 1e6,
        "reads": acc.reads, "bases": acc.bases, "min_length": acc.min_length, "max_length": acc.max_length,
        "offset": offset,
        "fastqc_file": os.path.basename(str(fastqc_path)),
        "fastqc_version": fastqc_version(text),
        "fastqc_filename": basic.get("Filename", ""),
        "fastqc_encoding": basic.get("Encoding", ""),
        "seqqc_version": __version__,
    }
    return Comparison(checks, details, info)


def compare_fastq_with_fastqc(fastq_path, fastqc_path, offset=33):
    """Only the list of checks (see run_comparison for the details and the dataset information)."""
    return run_comparison(fastq_path, fastqc_path, offset).checks


# ------------------------------------------------------------------ output

def _number(value, digits=6):
    if value is None:
        return "-"
    if math.isnan(value):
        return "NaN"
    if math.isinf(value):
        return "inf"
    return f"{value:.{digits}g}"


def format_checks(checks):
    """Text table of the checks, and a last line with the verdict."""
    lines = [f"{'check':<32}{'result':<9}{'difference':>12}{'allowed':>9}   where"]
    for c in checks:
        lines.append(f"{c.name:<32}{c.status:<9}{_number(c.value, 4):>12}{c.allowed:>9}   {c.note}")
    failed = [c.name for c in checks if c.status == "FAIL"]
    exact = sum(1 for c in checks if c.status == "EXACT")
    lines.append("")
    lines.append(f"all checks passed ({exact} of {len(checks)} exactly equal)" if not failed else "FAILED: " + ", ".join(failed))
    return "\n".join(lines)


def write_checks_csv(checks, path):
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["check", "result", "largest_difference", "allowed", "where"])
        for c in checks:
            writer.writerow([c.name, c.status, "" if c.value is None else _number(c.value, 8), c.allowed, c.note])


def write_details_csv(details, path):
    """One row for every number that was compared (FastQC value, seqqc value and their difference)."""
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["module", "where", "statistic", "fastqc", "seqqc", "difference"])
        for d in details:
            writer.writerow([d.module, d.where, d.statistic, _number(d.fastqc, 10), _number(d.seqqc, 10), _number(d.difference, 4)])


HINTS = {
    "total sequences": "تعداد خوانش‌ها فرق دارد؛ احتمالاً FastQC و seqqc روی دو فایل (یا دو زیرمجموعه‌ی) مختلف اجرا شده‌اند.",
    "sequence length": "کمترین یا بیشترین طول فرق دارد؛ فایل یکسان نیست یا یکی از دو ابزار خوانش‌ها را فیلتر کرده است.",
    "overall GC%": "FastQC فقط بخش صحیح عدد را می‌نویسد؛ اختلافی بیش از ۱ یعنی شمارش بازها فرق دارد.",
    "mean quality": "اگر offset غلط باشد (۳۳ یا ۶۴) همه‌ی میانگین‌ها جابه‌جا می‌شوند؛ Encoding در گزارش FastQC را ببین و `--offset` را درست بگذار.",
    "median quality": "قاعده‌ی صدک یا بازه‌بندی با FastQC فرق دارد؛ بازه‌هایی را که کمتر از ۱۰۰ باز دارند بررسی کن.",
    "lower quartile": "مثل میانه: قاعده‌ی صدک یا بازه‌بندی را بررسی کن.",
    "upper quartile": "مثل میانه: قاعده‌ی صدک یا بازه‌بندی را بررسی کن.",
    "10th percentile": "مثل میانه: قاعده‌ی صدک یا بازه‌بندی را بررسی کن.",
    "90th percentile": "مثل میانه: قاعده‌ی صدک یا بازه‌بندی را بررسی کن.",
    "base content (%)": "درصد A/C/G/T باید بدون N حساب شود و شمارنده‌ی بازه جمع شود؛ نمادهای غیر ACGTN یا حروف کوچک را بررسی کن.",
    "N content (%)": "درصد N باید N تقسیم بر همه‌ی بازهای آن موقعیت یا بازه باشد.",
    "GC distribution (FastQC model)": "منحنی GC با مدل FastQC (طول کوتاه‌شده و پخش‌شدن شمارش) ساخته می‌شود؛ اختلاف یعنی طول کوتاه‌شده یا شمارش G و C فرق دارد.",
}


def format_report(comparison):
    """The comparison as a Markdown report (in Persian, with the technical terms in English)."""
    info, checks, details = comparison.info, comparison.checks, comparison.details
    counts = {s: sum(1 for c in checks if c.status == s) for s in ("EXACT", "PASS", "FAIL", "SKIPPED")}
    lengths = str(info["min_length"]) if info["min_length"] == info["max_length"] else f"{info['min_length']} تا {info['max_length']}"
    total_ok = next((c for c in checks if c.name == "total sequences"), None)
    same_name = os.path.basename(info["fastqc_filename"]).replace(".gz", "") == info["fastq"].replace(".gz", "")
    out = ["# گزارش مقایسه‌ی seqqc با FastQC", "", "## داده", ""]
    out.append(f"- فایل FASTQ: `{info['fastq']}` ({info['fastq_mb']:.1f} مگابایت، {info['reads']:,} خوانش، {info['bases']:,} باز، طول خوانش: {lengths})")
    out.append(f"- خروجی اصلی FastQC: `{info['fastqc_file']}` (نسخه‌ی FastQC: {info['fastqc_version']}؛ نام فایل داخل گزارش FastQC: `{info['fastqc_filename']}`؛ Encoding: {info['fastqc_encoding']})")
    out.append(f"- seqqc نسخه‌ی {info['seqqc_version']}، offset برابر {info['offset']}")
    same = "بله" if total_ok and total_ok.status in ("EXACT", "PASS") else "خیر"
    out.append(f"- هر دو مربوط به یک دیتاست‌اند: {same} (تعداد خوانش‌ها یکی است: {same}؛ نام فایل در گزارش FastQC با نام فایل FASTQ " + ("یکی است" if same_name else "یکی نیست، ولی اگر تعداد خوانش‌ها و همه‌ی شاخص‌ها یکی است مشکلی نیست") + ")")
    out += ["", "## خلاصه‌ی نتیجه", ""]
    out.append(f"از {len(checks)} بررسی: EXACT = {counts['EXACT']}، PASS = {counts['PASS']}، FAIL = {counts['FAIL']}، SKIPPED = {counts['SKIPPED']}.")
    out += ["", "EXACT یعنی اختلاف کمتر از 1e-6 است (فقط گرد کردن رقم‌های آخر)؛ PASS یعنی اختلاف از صفر بیشتر ولی در حد مجاز است.", ""]
    out += ["| بررسی | نتیجه | بیشترین اختلاف | حد مجاز | جای بیشترین اختلاف |", "| --- | --- | --- | --- | --- |"]
    for c in checks:
        out.append(f"| {c.name} | {c.status} | {_number(c.value, 4)} | {c.allowed} | {c.note} |")
    finite = sorted((d for d in details if math.isfinite(d.difference) and d.difference > EXACT_LIMIT), key=lambda d: -d.difference)
    out += ["", "## اختلاف عددی هر شاخص", ""]
    out.append(f"در مجموع {len(details):,} عدد با FastQC مقایسه شد (همه‌ی آن‌ها در فایل CSV جزئیات هستند).")
    if finite:
        out += ["", "۱۰ بزرگ‌ترین اختلاف:", "", "| ماژول | جا | شاخص | FastQC | seqqc | اختلاف |", "| --- | --- | --- | --- | --- | --- |"]
        for d in finite[:10]:
            out.append(f"| {d.module} | {d.where} | {d.statistic} | {_number(d.fastqc, 8)} | {_number(d.seqqc, 8)} | {_number(d.difference, 3)} |")
    else:
        noise = max((d.difference for d in details if math.isfinite(d.difference)), default=0.0)
        out.append(f"هیچ اختلافی بزرگ‌تر از 1e-6 دیده نشد. بزرگ‌ترین مقدار {_number(noise, 2)} است که فقط خطای گرد کردن عدد اعشاری در کامپیوتر است.")
    nan_both = sum(1 for d in details if math.isnan(d.fastqc) and math.isnan(d.seqqc))
    nan_one = [d for d in details if math.isinf(d.difference)]
    out += ["", "## توضیح اختلاف‌ها", ""]
    failed = [c for c in checks if c.status == "FAIL"]
    passed_small = [c for c in checks if c.status == "PASS"]
    if not failed:
        out.append("- همه‌ی بررسی‌ها در حد مجاز بود.")
    for c in failed:
        out.append(f"- **{c.name}** رد شد (بیشترین اختلاف {_number(c.value, 4)} در {c.note}). {HINTS.get(c.name, '')}")
    for c in passed_small:
        out.append(f"- {c.name}: اختلاف کوچک {_number(c.value, 4)} در {c.note}؛ در حد مجاز.")
    if nan_both:
        out.append(f"- در {nan_both} مورد FastQC برای میانه/چارک/صدک مقدار NaN نوشته است، چون آن موقعیت‌ها ۱۰۰ باز یا کمتر دارند (FastQC فقط برای موقعیت‌های دارای بیش از ۱۰۰ باز صدک حساب می‌کند). seqqc هم همان قاعده را دارد و NaN می‌دهد؛ این اختلاف حساب نمی‌شود.")
    if nan_one:
        out.append(f"- در {len(nan_one)} مورد فقط یکی از دو ابزار NaN داده است (اختلاف بی‌نهایت)؛ شمار بازهای آن موقعیت‌ها را در دو ابزار مقایسه کن.")
    out += ["", "## تفاوت‌های تعریفی (بین خروجی معمولی seqqc و FastQC)", ""]
    out += [
        "مقایسه‌ی بالا با قاعده‌های FastQC انجام شده است. فایل‌های CSV خود seqqc در چند جا عمداً تعریف دیگری دارند:",
        "",
        "- `per_position_quality.csv` هر موقعیت را جدا می‌دهد (FastQC موقعیت‌ها را در خوانش‌های بلند گروه می‌کند) و برای موقعیت‌های دارای ۱۰۰ باز یا کمتر هم میانه و چارک دارد (FastQC آنجا NaN می‌دهد).",
        "- `per_position_bases.csv` درصدها را با N حساب می‌کند (جمع A+C+G+T+N = 100)؛ FastQC درصد A/C/G/T را بدون N می‌دهد.",
        "- GC کل: seqqc عدد اعشاری می‌دهد، FastQC فقط بخش صحیح آن را.",
        "- `gc_distribution.csv` هیستوگرام ساده‌ی GC% هر خوانش (روی کل طول خوانش) است؛ منحنی FastQC مدل‌سازی‌شده و روی طول کوتاه‌شده است.",
        "",
        "ماژول‌هایی از FastQC که seqqc ندارد و مقایسه نشده‌اند: Per tile sequence quality، Per sequence quality scores، Sequence Length Distribution، Sequence Duplication Levels، Overrepresented sequences و Adapter Content.",
    ]
    out += ["", "## قاعده‌های FastQC که seqqc هم دنبال می‌کند", ""]
    out += [
        "- **بازه‌ی موقعیت‌ها** (مثلاً `10-14`): میانگین کیفیت = میانگین ساده‌ی میانگین‌های هر موقعیت (نه میانگین وزنی).",
        "- **میانه، چارک‌ها، صدک ۱۰ و ۹۰:** برای هر موقعیت، کوچک‌ترین کیفیتی که شمارش تجمعی‌اش به `floor(n × p / 100)` برسد؛ برای بازه، میانگین این مقدارها روی موقعیت‌هایی که بیش از ۱۰۰ باز دارند؛ اگر هیچ موقعیتی نداشته باشد NaN.",
        "- **درصد A/C/G/T:** شمارنده‌های بازه جمع می‌شوند و بر A+C+G+T (بدون N) تقسیم می‌شوند؛ **درصد N** = N تقسیم بر همه‌ی بازها.",
        "- **%GC در Basic Statistics:** بخش صحیح (floor) از 100·(G+C)/(A+C+G+T).",
        "- **منحنی GC خوانش‌ها:** FastQC G و C را روی طول کوتاه‌شده‌ی خوانش (بیش از ۱۰۰ ← مضرب ۱۰۰؛ بیش از ۱۰۰۰ ← مضرب ۱۰۰۰) می‌شمارد و شمارش هر خوانش را با یک مدل بین چند درصد مجاور پخش می‌کند (پس عددها اعشاری‌اند و جمعشان با تعداد خوانش‌ها برابر نیست). seqqc همان مدل را روی جدول (طول کوتاه‌شده، تعداد GC) خودش اعمال می‌کند.",
    ]
    return "\n".join(out) + "\n"


def write_report(comparison, path):
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(format_report(comparison))
