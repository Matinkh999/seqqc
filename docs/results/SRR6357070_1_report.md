# گزارش مقایسه‌ی seqqc با FastQC

## نتیجه‌ی نهایی

**موفق (PASSED):** همه‌ی بررسی‌های ضروری انجام شد و قبول بود.

از 17 بررسی: EXACT = 17، PASS = 0، FAIL = 0، SKIPPED = 0.

## داده

- فایل FASTQ: `SRR6357070_1.fastq.gz` (2.2 مگابایت، 50,000 خوانش، 5,050,000 باز، طول خوانش: 101)
  - SHA-256: `3f50541fa9cf2bedc87e7b682ada0fccfdfcd6d27b9bb81f17be230ff140ebe7`
- خروجی اصلی FastQC: `SRR6357070_1_fastqc.zip` (نسخه‌ی FastQC: 0.12.1؛ نام فایل داخل آن: `SRR6357070_1.fastq.gz`؛ Encoding: Sanger / Illumina 1.9)
  - SHA-256: `91e68feb2448338f2f4f1783afccec92679f8999ee54da016e56aa09f71bae35`
- seqqc نسخه‌ی 0.1.0، offset برابر 33

EXACT یعنی اختلاف کمتر از 1e-6؛ PASS یعنی اختلاف در حد مجاز؛ SKIPPED یعنی بررسی انجام نشد.

## بررسی ورودی‌ها (آیا هر دو ابزار یک داده را خوانده‌اند؟)

| بررسی | نتیجه | بیشترین اختلاف | حد مجاز | جا یا دلیل |
| --- | --- | --- | --- | --- |
| input: file name | EXACT | 0 | same | SRR6357070_1.fastq.gz |
| input: encoding | EXACT | 0 | same | FastQC 'Sanger / Illumina 1.9', seqqc offset 33 |
| total sequences | EXACT | 0 | 0 | FastQC 50000, seqqc 50000 |
| sequence length | EXACT | 0 | 0 | FastQC 101, seqqc 101-101 |
| input: length distribution | EXACT | 0 | 0 | no difference |
| input: per-read quality distribution | EXACT | 0 | 0 | no difference |
| input: exact content per position | EXACT | 7.105e-15 | 0 | no difference |

## مقایسه‌ی شاخص‌ها

| بررسی | نتیجه | بیشترین اختلاف | حد مجاز | جا یا دلیل |
| --- | --- | --- | --- | --- |
| overall GC% | EXACT | 0 | 1 | FastQC 40, seqqc 40.25 |
| mean quality | EXACT | 7.105e-15 | 0.1 | no difference |
| median quality | EXACT | 0 | 1 | no difference |
| lower quartile | EXACT | 0 | 1 | no difference |
| upper quartile | EXACT | 0 | 1 | no difference |
| 10th percentile | EXACT | 0 | 1 | no difference |
| 90th percentile | EXACT | 0 | 1 | no difference |
| base content (%) | EXACT | 7.105e-15 | 0.5 | no difference |
| N content (%) | EXACT | 6.939e-18 | 0.5 | no difference |
| GC distribution (FastQC model) | EXACT | 0 | 0.01 | no difference |

اثرانگشت داده از خود خروجی FastQC ساخته می‌شود (FastQC هش فایل را ذخیره نمی‌کند)؛ پس مثلاً جابه‌جا شدن ترتیب خوانش‌ها قابل تشخیص نیست، ولی روی هیچ شاخصی هم اثر ندارد.

## اختلاف عددی هر شاخص

در مجموع 696 عدد مقایسه شد (همه در فایل CSV جزئیات).
هیچ اختلافی بزرگ‌تر از 1e-6 دیده نشد (بزرگ‌ترین مقدار 7.1e-15: فقط گرد کردن عدد اعشاری).

## توضیح اختلاف‌ها و موارد انجام‌نشده

- اختلاف یا مورد انجام‌نشده‌ای نبود.

## تفاوت‌های تعریفی (خروجی CSV خود seqqc و FastQC)

- `per_position_quality.csv` هر موقعیت را جدا می‌دهد و برای موقعیت‌های ۱۰۰ باز یا کمتر هم میانه و چارک دارد (FastQC آنجا NaN می‌دهد).
- `per_position_bases.csv` درصدها را از همه‌ی بازها (با N و کدهای IUPAC) حساب می‌کند؛ FastQC درصد A/C/G/T را فقط از A+C+G+T.
- GC کل: seqqc عدد اعشاری می‌دهد، FastQC فقط بخش صحیح.
- `gc_distribution.csv` هیستوگرام ساده‌ی GC% خوانش‌هاست؛ منحنی FastQC مدل‌شده و روی طول کوتاه‌شده است.

ماژول‌هایی از FastQC که seqqc ندارد: Per tile sequence quality، Sequence Duplication Levels، Overrepresented sequences و Adapter Content. قاعده‌های محاسبه در `docs/compare_with_fastqc.md` است.
