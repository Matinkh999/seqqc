# seqqc

یک ابزار کوچک پایتونی برای کنترل کیفیت داده‌های توالی‌یابی DNA (فرمت‌های FASTQ و FASTA). هسته‌ی ابزار فقط به کتابخانه‌ی استاندارد پایتون نیاز دارد.

## وضعیت پروژه (۲۴ دسامبر ۲۰۲۶)

| بخش | وضعیت |
| --- | --- |
| خواننده‌ی FASTQ و FASTA با اعتبارسنجی، gzip و پردازش جریانی | انجام شد |
| میانگین، میانه، چارک‌ها و صدک ۱۰ و ۹۰ در هر موقعیت؛ میانگین هر خوانش؛ Q20 و Q30 | انجام شد |
| توزیع نوکلئوتیدها، محتوای GC و توزیع GC خوانش‌ها، خوانش‌های با طول متفاوت | انجام شد |
| خط فرمان (`fastq`، `fasta`، `compare`، `benchmark`) و خروجی CSV | انجام شد |
| مقایسه با FastQC و تولید گزارش | انجام شد: **هر ۱۲ بررسی روی دو دیتاست واقعی دقیقاً برابر FastQC 0.12.1** |
| بنچمارک Streaming روی فایل واقعی | انجام شد (عددها پایین‌تر) |
| نمودارها، گزارش HTML و فایل JSON | هنوز انجام نشده |
| سازوکار افزونه با دو افزونه‌ی نمونه | فقط کلاس پایه و فهرست ثبت؛ افزونه‌های نمونه هنوز نوشته نشده‌اند |

## راه‌اندازی

```bash
python -m venv .venv
source .venv/bin/activate          # ویندوز (CMD): .venv\Scripts\activate
pip install -e ".[dev]"            # pytest را نصب می‌کند؛ خود ابزار بسته‌ی بیرونی لازم ندارد
pytest
```

بدون نصب هم می‌شود هر دستور را با `python scripts/run_seqqc.py ...` اجرا کرد.

## خط فرمان

```bash
seqqc fastq reads.fastq --out-dir results      # گزارش کیفیت + جدول‌های CSV
seqqc fasta genome.fasta                       # طول و GC% هر توالی
seqqc compare reads.fastq reads_fastqc.zip     # مقایسه با فایل داده‌ی FastQC
seqqc benchmark small.fastq big.fastq          # زمان اجرا و بیشینه‌ی حافظه
```

## گزارش کیفیت فایل FASTQ

```bash
python scripts/run_seqqc.py fastq tests/data/sample_dna_reads.fastq --out-dir results
```

```
file                : sample_dna_reads.fastq
reads               : 10
bases               : 500
read length         : mean 50.0 (min 50, max 50)
mean Phred (bases)  : 35.70
mean Phred per read : min 20.00 / mean 35.70 / max 40.00
Q20 (Q >= 20)       : 100.00 %
Q30 (Q >= 30)       : 80.00 %
GC content (bases)  : 45.64 %
GC% per read        : mean 44.00 / sd 15.80
N bases             : 18 (3.60 %)
read positions      : 50
```

### فایل‌های CSV (با `--out-dir`)

- `summary.csv`: ستون‌های `metric,value`؛ تعداد خوانش و باز، طول‌ها، میانگین Phred، Q20/Q30، GC و N.
- `per_position_quality.csv`: ستون‌های `position, reads, mean, median, lower_quartile, upper_quartile, p10, p90`.
- `per_position_bases.csv`: ستون‌های `position, reads, A, C, G, T, N` و درصد هر کدام.
- `gc_distribution.csv`: ستون‌های `gc_percent, reads` برای ۰ تا ۱۰۰.
- `read_lengths.csv`: ستون‌های `length, reads`.

گزینه‌ی `--per-read means.csv` میانگین Phred هر خوانش را هم می‌نویسد.

### تعریف‌ها

- موقعیت‌ها از ۱ شماره‌گذاری می‌شوند. موقعیت i فقط خوانش‌هایی را می‌شمارد که دست‌کم i باز دارند.
- میانه و چارک‌ها: کوچک‌ترین مقدار Phred که شمارش تجمعی‌اش به `floor(n * p / 100)` برسد (دست‌کم ۱).
- درصد نوکلئوتیدها در فایل CSV شامل N است؛ پس A + C + G + T + N برابر ۱۰۰٪ است.
- GC کل فایل = (G + C) / (A + C + G + T) × 100. GC% هر خوانش = (G + C) / طول خوانش × 100 با گرد کردن ۰٫۵ به بالا.

## مقایسه با FastQC

```bash
seqqc compare reads.fastq reads_fastqc.zip --report report.md --details details.csv --out checks.csv
```

نتیجه‌ی هر بررسی یکی از این‌هاست: `EXACT` (اختلاف کمتر از 1e-6)، `PASS` (در حد مجاز)، `FAIL` یا `SKIPPED`.
seqqc برای هر عدد همان قاعده‌ی FastQC را به کار می‌برد:

- برای بازه‌ی موقعیت‌ها (مثل `10-14`): میانگین کیفیت = میانگین ساده‌ی میانگین موقعیت‌ها؛ میانه، چارک‌ها و صدک‌ها = میانگین روی موقعیت‌هایی که بیش از ۱۰۰ باز دارند (اگر هیچ‌کدام نباشد NaN).
- درصد A، C، G و T بدون N حساب می‌شود؛ درصد N = N تقسیم بر همه‌ی بازها.
- `%GC` بخش صحیح عدد است.
- منحنی GC خوانش‌ها با مدل FastQC ساخته می‌شود (خوانش‌های بلندتر از ۱۰۰ تا مضرب ۱۰۰ کوتاه می‌شوند).

| بررسی | اختلاف مجاز |
| --- | --- |
| تعداد خوانش‌ها و طول | ۰ |
| GC کل | ۱ |
| میانگین کیفیت | ۰٫۱ |
| میانه، چارک‌ها، صدک ۱۰ و ۹۰ | ۱ |
| درصد بازها و درصد N | ۰٫۵ |
| توزیع GC (مدل FastQC، تعداد خوانش) | ۰٫۰۱ |

این قاعده‌ها اول از کد [fastqc-rust](https://docs.rs/crate/fastqc-rust/latest/source/) (بازنویسی FastQC) برداشته شدند و سپس **با FastQC واقعی نسخه‌ی 0.12.1 تأیید شدند**:

| دیتاست (خوانش واقعی) | تعداد خوانش | بررسی‌ها | نتیجه |
| --- | --- | --- | --- |
| SRR6357070_1، ۱۰۱ بازی | ۵۰٬۰۰۰ | ۱۲ | همه EXACT |
| ERR044595_1M_1، ۷۵ بازی | ۱٬۰۰۰٬۰۰۰ | ۱۲ | همه EXACT |

اختلاف میانه، چارک‌ها و صدک‌ها در همه‌ی موقعیت‌ها صفر است. گزارش‌ها، خروجی اصلی FastQC و منبع داده‌ها در [`docs/results/`](docs/results/RESULTS.md) هستند. آزمون‌های واحد هم مقایسه با خروجی واقعی FastQC را تکرار می‌کنند (`tests/data/real_*`).

## بنچمارک Streaming

خوانش‌های واقعی (۱۰۰٬۰۰۰ خوانش اول و همه‌ی ۱٬۰۰۰٬۰۰۰ خوانش ERR044595)، همه‌ی شاخص‌ها، ورودی gzip؛ لینوکس، Python 3.12.3؛ ۲۴ دسامبر ۲۰۲۶:

| خوانش | حجم فایل (gz) | زمان | بیشینه‌ی حافظه‌ی پردازه |
| --- | --- | --- | --- |
| ۱۰۰٬۰۰۰ | ۵٫۶ MB | ۲٫۴ ثانیه | ۱۵٫۹ MB |
| ۱٬۰۰۰٬۰۰۰ | ۵۷٫۶ MB | ۲۱٫۴ ثانیه | ۱۶٫۸ MB |

فایل ۱۰ برابر می‌شود و زمان هم حدود ۱۰ برابر، ولی بیشینه‌ی حافظه فقط ۰٫۹ مگابایت فرق می‌کند.

## همه‌ی بررسی‌ها و مدارک آن‌ها

```bash
python scripts/run_all_checks.py
python scripts/run_all_checks.py --fastq sub100k.fastq --fastqc sub100k_fastqc.zip --bench-files sub100k.fastq sub1m.fastq
```

این اسکریپت `pytest -v` (۱۶۸ آزمون) را اجرا می‌کند، دستورها را امتحان می‌کند، بنچمارک و مقایسه با FastQC را انجام می‌دهد و همه‌چیز را در `docs/results/` می‌نویسد (از `RESULTS.md` شروع کن).

## ساختار پروژه

- `src/seqqc/`: بسته‌ی اصلی (io، metrics، pipeline، compare، benchmark، cli و ...)
- `tests/`: آزمون‌های واحد؛ `tests/data` فایل‌های نمونه
- `docs/`: `formulas.md`، `compare_with_fastqc.md` و `results/` (مدارک بررسی‌ها)
- `scripts/`: `run_seqqc.py`، `run_all_checks.py`، `head_fastq.py`، `fastq_qc.py`، `fasta_gc.py`
