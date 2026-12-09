# seqqc

یک ابزار کوچک و قابل‌توسعه‌ی پایتونی برای کنترل کیفیت داده‌های توالی‌یابی DNA (فرمت‌های FASTQ / FASTA).

> وضعیت: هفته ۳ از ۸ — آمار Phred در هر موقعیت، توزیع نوکلئوتیدها و GC، خوانش‌هایی با طول متفاوت، رابط خط فرمان اصلی، خروجی CSV و اولین مقایسه با FastQC.

## قابلیت‌های برنامه‌ریزی‌شده

- خواننده‌ی جریانی (streaming) FASTQ/FASTA با پشتیبانی از gzip؛ مصرف حافظه با بزرگ‌شدن فایل بیشتر نمی‌شود
- شاخص‌ها: محتوای GC، میانگین کیفیت Phred (در هر موقعیت و در هر خوانش)، توزیع نوکلئوتیدها، Q20/Q30
- گزارش HTML مستقل (نمودارها داخل فایل تعبیه می‌شوند) و یک فایل JSON با همه‌ی مقادیر
- سازوکار افزونه (plugin): افزودن شاخص جدید به‌صورت یک فایل کوچک پایتون، بدون تغییر هسته
- اعتبارسنجی با FastQC روی مجموعه‌داده‌های عمومی

## راه‌اندازی برای توسعه

```bash
python -m venv .venv
source .venv/bin/activate          # ویندوز (CMD): .venv\Scripts\activate
pip install -e ".[dev]"            # هسته به هیچ بسته‌ی بیرونی نیاز ندارد؛ این دستور فقط pytest را نصب می‌کند
pytest
seqqc --version
```

بدون نصب هم می‌شود هر دستور را با `python scripts/run_seqqc.py ...` اجرا کرد.

## رابط خط فرمان

```bash
seqqc fastq reads.fastq --out-dir results      # گزارش کیفیت + جدول‌های CSV
seqqc fasta genome.fasta                       # طول و GC% هر توالی
seqqc compare reads.fastq reads_fastqc.zip     # مقایسه با فایل داده‌ی FastQC
```

## گزارش کیفیت یک فایل FASTQ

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

first 5 reads
read_id           length  mean_Phred
READ_001              50       40.00
READ_002              50       39.00
READ_003              50       20.00
READ_004              50       40.00
READ_005              50       40.00

CSV files in results:
  summary.csv
  read_lengths.csv
  gc_distribution.csv
  per_position_quality.csv
  per_position_bases.csv
```

### نتایج عددی (فایل‌های CSV در `--out-dir`)

- `summary.csv`: ستون‌های `metric,value`؛ تعداد خوانش‌ها و بازها، طول خوانش‌ها، میانگین Phred، درصد Q20/Q30، درصد GC، تعداد N و ...
- `per_position_quality.csv`: ستون‌های `position, reads, mean, median, lower_quartile, upper_quartile, p10, p90` (امتیازهای Phred)
- `per_position_bases.csv`: ستون‌های `position, reads, A, C, G, T, N` و درصد هر کدام (`A_percent` تا `N_percent`)
- `gc_distribution.csv`: ستون‌های `gc_percent, reads` برای ۰ تا ۱۰۰
- `read_lengths.csv`: ستون‌های `length, reads`

گزینه‌ی `--per-read means.csv` میانگین Phred هر خوانش را هم (`read_id, length, mean_phred`) می‌نویسد.

### تعریف‌ها

- موقعیت‌ها از ۱ شماره‌گذاری می‌شوند. خوانش‌ها می‌توانند طول متفاوت داشته باشند: موقعیت i فقط خوانش‌هایی را می‌شمارد که دست‌کم i باز دارند (ستون `reads` تعدادشان را می‌گوید).
- میانه و چارک‌ها (همان قاعده‌ی FastQC): کوچک‌ترین مقدار Phred که شمارش تجمعی‌اش به `floor(n * p / 100)` برسد (دست‌کم ۱).
- درصد نوکلئوتیدها N را هم شامل می‌شود؛ پس در هر موقعیت A + C + G + T + N برابر ۱۰۰٪ است.
- GC کل فایل = (G + C) / (A + C + G + T) × 100 (N نادیده گرفته می‌شود). GC% یک خوانش = (G + C) / طول خوانش × 100 که با گرد کردن (۰٫۵ به بالا) به عدد صحیح تبدیل می‌شود (N «غیر GC» حساب می‌شود)، مثل FastQC.
- Q20 و Q30: درصد همه‌ی بازهای فایل که امتیاز Phred آن‌ها ۲۰ یا بیشتر و ۳۰ یا بیشتر است.

### پردازش جریانی (Streaming)

فایل خوانش‌به‌خوانش خوانده می‌شود و فقط چند شمارنده برای هر موقعیت در حافظه می‌ماند؛ پس مصرف حافظه به اندازه‌ی فایل بستگی ندارد. روی فایل‌های ساخته‌شده (لینوکس، Python 3.12، همه‌ی شاخص‌ها با هم) بیشینه‌ی حافظه هم برای ۱۰۰٬۰۰۰ خوانش (فایل ۲۱ مگابایتی) و هم برای ۱٬۰۰۰٬۰۰۰ خوانش (فایل ۲۱۶ مگابایتی) حدود ۱۵ مگابایت بود؛ پردازش ۱ میلیون خوانش حدود ۲۱ ثانیه طول کشید. فایل `tests/test_streaming.py` این را خودکار بررسی می‌کند، برای خوانش‌های با طول متفاوت هم.

## مقایسه با FastQC

۱. FastQC را روی فایل FASTQ اجرا کن: در برنامه از File > Save Report (فایل `reads_fastqc.zip` ساخته می‌شود) یا در خط فرمان `fastqc reads.fastq`.
۲. مقایسه را اجرا کن (فایل zip یا `fastqc_data.txt` داخل آن):

```bash
seqqc compare reads.fastq reads_fastqc.zip --out checks.csv
```

برای هر بررسی یک خط (PASS / FAIL / SKIPPED) چاپ می‌کند و اگر بررسی‌ای رد شود با کد ۱ خارج می‌شود. برای خوانش‌های بلند FastQC بازه‌ی موقعیت‌ها (مثلاً `10-14`) گزارش می‌کند؛ seqqc شمارنده‌هایش را روی همان بازه جمع می‌کند، پس به گزینه‌ی خاصی در FastQC نیازی نیست.

معیارهای پذیرش (بیشترین اختلاف مجاز):

- تعداد خوانش‌ها و طول: ۰
- درصد GC کل (FastQC عدد صحیح گزارش می‌کند): ۱
- میانگین کیفیت هر موقعیت: ۰٫۱
- میانه، چارک‌ها، صدک ۱۰ و ۹۰: ۱
- درصد هر باز و درصد N (واحد درصد): ۰٫۵
- توزیع GC خوانش‌ها: همبستگی دست‌کم ۰٫۹۹

برای ساختن یک فایل کوچک از یک فایل بزرگ: `python scripts/head_fastq.py big.fastq.gz small.fastq 100000`.
آزمون‌ها از یک مدل دست‌ساز از فایل داده‌ی FastQC استفاده می‌کنند (`tests/test_compare.py`)؛ مقایسه با خروجی واقعی FastQC با `seqqc compare` انجام می‌شود (راهنما: `docs/compare_with_fastqc.md`).

## طول و درصد GC یک فایل FASTA

```bash
python scripts/fasta_gc.py tests/data/tiny.fasta
```

```
sequence                length      GC%
seq1                        20    35.00
seq2                         8     0.00
TOTAL                       28    25.00
```

درصد GC برابر است با (G + C) / (A + C + G + T) × 100. حرف N و سایر نمادهای مبهم در طول توالی حساب می‌شوند ولی در مخرج GC% نه. فایل‌های فشرده‌ی gzip (پسوند gz) هم کار می‌کنند. توالی‌ها خط‌به‌خط شمرده می‌شوند و هیچ‌وقت ذخیره نمی‌شوند؛ پس اینجا هم پردازش جریانی است.

## ساختار پروژه

- `src/seqqc/`: بسته‌ی اصلی (io، metrics، pipeline، compare، cli و ...)
- `tests/`: آزمون‌های واحد؛ پوشه‌ی `tests/data` فایل‌های نمونه را نگه می‌دارد
- `docs/`: `formulas.md` (تعریف‌ها) و `compare_with_fastqc.md` (راهنمای مقایسه)
- `scripts/`: `run_seqqc.py`، `head_fastq.py`، `fastq_qc.py` و `fasta_gc.py`

## نقشه‌ی راه

1. طراحی، فرمول‌ها، مخزن (انجام شد)
2. خواننده‌ی FASTQ با اعتبارسنجی، میانگین Phred هر خوانش، Q20/Q30 و پردازش جریانی (انجام شد)
3. آمار Phred در هر موقعیت، توزیع نوکلئوتیدها و GC، خوانش‌های با طول متفاوت، رابط خط فرمان، CSV و اولین ابزار مقایسه با FastQC (انجام شد؛ مقایسه روی داده‌ی واقعی با `seqqc compare` اجرا می‌شود)
4. نمودارها و گزارش HTML/JSON
5. سازوکار افزونه و دو افزونه‌ی نمونه
6. مقایسه با FastQC روی سه مجموعه‌داده‌ی عمومی
7. مستندسازی، گزارش نهایی و زمان ذخیره
