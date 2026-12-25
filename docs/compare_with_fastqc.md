# مقایسه‌ی seqqc با FastQC روی یک دیتاست واقعی

همه‌ی دستورها را در CMD و داخل پوشه‌ی پروژه بزن (همان که `pyproject.toml` دارد).

## ۱. دریافت داده‌ی واقعی

همان داده‌هایی که نتایج `docs/results` با آن‌ها ساخته شده (جزئیات: `docs/results/DATASETS.md`):

```
mkdir data
curl -L -o data/SRR6357070_1.fastq.gz https://raw.githubusercontent.com/nf-core/test-datasets/rnaseq/testdata/GSE110004/SRR6357070_1.fastq.gz
curl -L -o data/ERR044595_1M_1.fastq.gz https://raw.githubusercontent.com/nf-core/test-datasets/bacass/ERR044595_1M_1.fastq.gz
curl -L -o data/genome.fna.gz https://raw.githubusercontent.com/nf-core/test-datasets/modules/data/genomics/prokaryotes/bacteroides_fragilis/genome/genome.fna.gz
```

## ۲. ساختن فایل کوچک‌تر برای بنچمارک

```
python scripts/head_fastq.py data/ERR044595_1M_1.fastq.gz data/ERR044595_100k.fastq.gz 100000
```

## ۳. اجرای FastQC روی همان فایل

برنامه‌ی FastQC را باز کن (در ویندوز `run_fastqc.bat`)، File > Open، فایل `data/SRR6357070_1.fastq.gz` را انتخاب کن، صبر کن تا تحلیل تمام شود و File > Save Report را بزن و `SRR6357070_1_fastqc.zip` را در پوشه‌ی `data` ذخیره کن.

## ۴. اجرای همه‌ی بررسی‌ها

```
pip install pytest
python scripts/run_all_checks.py --fastq data/SRR6357070_1.fastq.gz --fastqc data/SRR6357070_1_fastqc.zip --fasta data/genome.fna.gz --bench-files data/ERR044595_100k.fastq.gz data/ERR044595_1M_1.fastq.gz
```

خروجی‌ها در `docs/results/` است (فایل‌های قبلی هم‌نام بازنویسی می‌شوند). فایل `<نام>_report.md` گزارش مقایسه است: اختلاف عددی هر شاخص، PASS/FAIL و توضیح اختلاف‌ها. فایل `<نام>_details.csv` تک‌تک عددهای مقایسه‌شده را دارد.

فقط مقایسه (بدون بقیه‌ی بررسی‌ها):

```
python scripts/run_seqqc.py compare data/SRR6357070_1.fastq.gz data/SRR6357070_1_fastqc.zip --report report.md --details details.csv
```

## ۵. نکته‌ها

- فایلی که به FastQC دادی و فایلی که به seqqc می‌دهی باید دقیقاً یکی باشند.
- اگر FastQC در Encoding نوشته Illumina 1.5 یا قدیمی‌تر، `--offset 64` را هم بزن.
- FastQC فقط برای موقعیت‌هایی که بیش از ۱۰۰ باز دارند میانه و چارک حساب می‌کند. برای فایل نمونه‌ی ۱۰ خوانشی این ستون‌ها NaN می‌شوند؛ برای بررسی چارک‌ها و صدک‌ها دیتاست واقعی لازم است.
- اگر بررسی‌ای FAIL شد، فایل `fastqc_comparison_report.md` و خروجی FastQC را نگه دار و برای بررسی بفرست.
