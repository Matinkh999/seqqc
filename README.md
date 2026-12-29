# seqqc

ابزار پایتونی کنترل کیفیت داده‌های توالی‌یابی DNA (FASTQ و FASTA). هسته‌ی ابزار فقط به کتابخانه‌ی استاندارد پایتون نیاز دارد.

## وضعیت پروژه

| بخش | وضعیت |
| --- | --- |
| خواندن جریانی FASTQ/FASTA با اعتبارسنجی، gzip و کدهای IUPAC | انجام شد |
| آمار Phred در هر موقعیت، Q20/Q30، توزیع نوکلئوتیدها و GC، طول‌های متفاوت | انجام شد |
| خط فرمان و خروجی CSV | انجام شد |
| مقایسه با FastQC با بررسی ورودی‌ها و سه نتیجه‌ی PASSED/FAILED/INCOMPLETE | انجام شد |
| بنچمارک تکرارشونده با ثبت مشخصات سیستم | انجام شد |
| نمودارها، گزارش HTML و JSON، افزونه‌های نمونه | هنوز انجام نشده |

FASTQ چندخطی عمداً پشتیبانی نمی‌شود (دلیل: [docs/formulas.md](docs/formulas.md)).

## راه‌اندازی و دستورها

```bash
pip install -e ".[dev]"
python -m pytest

seqqc fastq reads.fastq --out-dir results       # گزارش کیفیت و CSV
seqqc fasta genome.fasta                        # طول و GC% هر توالی
seqqc compare reads.fastq reads_fastqc.zip      # مقایسه با FastQC
seqqc benchmark small.fastq big.fastq --repeat 5
```

بدون نصب: `python scripts/run_seqqc.py ...`

## نتایج

- آزمون‌ها: ۲۱۵ passed با pytest.
- مقایسه با FastQC 0.12.1: دیتاست‌های SRR6357070 (۵۰٬۰۰۰ خوانش) و ERR044595 (۱٬۰۰۰٬۰۰۰ خوانش) هر دو PASSED، هر ۱۷ بررسی دقیقاً برابر.
- بنچمارک، ۵ اجرا برای هر فایل (۲۸ دسامبر ۲۰۲۶؛ لینوکس، Intel Xeon 2.30GHz، ۱ هسته، ۳٫۹ GB RAM، Python 3.12.3):

| خوانش | زمان، میانه (کمینه–بیشینه) | بیشینه‌ی حافظه، میانه |
| --- | --- | --- |
| ۱۰۰٬۰۰۰ | ۱٫۶۰ ثانیه (۱٫۵۱–۱٫۷۸) | ۱۵٫۳ MB |
| ۱٬۰۰۰٬۰۰۰ | ۱۶٫۵۰ ثانیه (۱۵٫۵۰–۱۸٫۶۰) | ۱۶٫۳ MB |

همه‌ی مدارک: [docs/results/RESULTS.md](docs/results/RESULTS.md) و منبع داده‌ها: [docs/results/DATASETS.md](docs/results/DATASETS.md).

## مستندات

- [docs/formulas.md](docs/formulas.md): تعریف شاخص‌ها، فرمت‌ها و فایل‌های CSV
- [docs/compare_with_fastqc.md](docs/compare_with_fastqc.md): بررسی‌ها، قاعده‌های FastQC و روش اجرا
- [docs/reports/](docs/reports/): گزارش مرحله‌ی اول و اسلایدها

## ساختار

```
src/seqqc/   کد ابزار
tests/       آزمون‌ها و داده‌های کوچک
scripts/     run_seqqc.py, run_all_checks.py, head_fastq.py, fastq_qc.py, fasta_gc.py
docs/        مستندات، گزارش‌ها و نتایج
```
