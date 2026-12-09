# مقایسه‌ی seqqc با FastQC روی یک دیتاست واقعی

هدف: نشان دادن اینکه خروجی seqqc با FastQC روی همان داده یکی است (با معیارهای پذیرش پروپوزال). نتیجه‌ی این مقایسه را (متن خروجی یا فایل `checks.csv`) برای استاد بفرست.

## ۱. داده‌ی واقعی

فایل R1 نمونه‌ی SRR2584863 (باکتری E. coli، Illumina) از ENA (در ویندوز `curl.exe` بنویس):

```
curl -O ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR258/003/SRR2584863/SRR2584863_1.fastq.gz
```

برای اینکه FastQC و مقایسه سریع باشند، ۱۰۰ هزار خوانش اول را جدا کن (فایل gz را مستقیم می‌خواند):

```
python scripts/head_fastq.py SRR2584863_1.fastq.gz sub100k.fastq 100000
```

## ۲. اجرای FastQC

- با برنامه: `run_fastqc.bat` (ویندوز) ← File > Open ← فایل `sub100k.fastq` ← بعد از پایان تحلیل، File > Save Report. فایل `sub100k_fastqc.zip` ساخته می‌شود.
- یا با خط فرمان (لینوکس/WSL): `fastqc sub100k.fastq` که `sub100k_fastqc.zip` و `sub100k_fastqc.html` را می‌سازد.

## ۳. مقایسه

```
python scripts/run_seqqc.py compare sub100k.fastq sub100k_fastqc.zip --out checks.csv
```

خروجی برای هر بررسی PASS، FAIL یا SKIPPED می‌گوید. ستون آخر جای بزرگ‌ترین اختلاف را نشان می‌دهد (مثلاً `position 10-14`). اگر در فایل FastQC عبارت Encoding از نوع Illumina 1.5 یا قدیمی‌تر بود، `--offset 64` را هم بزن.

## ۴. اگر بررسی‌ای FAIL شد

- اول نگاه کن که FastQC و seqqc روی دقیقاً یک فایل اجرا شده‌اند (همان `sub100k.fastq`).
- اختلاف کوچک در میانه یا چارک‌ها (یک واحد) پذیرفته است؛ اختلاف بزرگ‌تر یعنی تعریف یا خطا. متن خروجی را بفرست تا بررسی کنیم.
- توزیع GC خوانش‌ها: FastQC شمارش‌ها را بین دو عدد صحیح نزدیک پخش می‌کند (مقدارهای اعشاری)؛ برای همین معیار آن همبستگی است، نه برابری.
- خوانش‌های دارای N: FastQC و seqqc درصد GC یک خوانش را با طول کل خوانش حساب می‌کنند، ولی GC کل فایل را seqqc بدون N حساب می‌کند (اختلاف مجاز: ۱).

## فایل نمونه‌ی خود درس

همین روش را روی `tests/data/sample_dna_reads.fastq` هم می‌شود اجرا کرد: فایل را در FastQC باز کن، Save Report را بزن و بعد:

```
python scripts/run_seqqc.py compare tests/data/sample_dna_reads.fastq sample_dna_reads_fastqc.zip
```
