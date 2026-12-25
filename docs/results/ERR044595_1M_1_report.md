# گزارش مقایسه‌ی seqqc با FastQC

## داده

- فایل FASTQ: `ERR044595_1M_1.fastq.gz` (57.6 مگابایت، 1,000,000 خوانش، 75,000,000 باز، طول خوانش: 75)
- خروجی اصلی FastQC: `ERR044595_1M_1_fastqc.zip` (نسخه‌ی FastQC: 0.12.1؛ نام فایل داخل گزارش FastQC: `ERR044595_1M_1.fastq.gz`؛ Encoding: Sanger / Illumina 1.9)
- seqqc نسخه‌ی 0.1.0، offset برابر 33
- هر دو مربوط به یک دیتاست‌اند: بله (تعداد خوانش‌ها یکی است: بله؛ نام فایل در گزارش FastQC با نام فایل FASTQ یکی است)

## خلاصه‌ی نتیجه

از 12 بررسی: EXACT = 12، PASS = 0، FAIL = 0، SKIPPED = 0.

EXACT یعنی اختلاف کمتر از 1e-6 است (فقط گرد کردن رقم‌های آخر)؛ PASS یعنی اختلاف از صفر بیشتر ولی در حد مجاز است.

| بررسی | نتیجه | بیشترین اختلاف | حد مجاز | جای بیشترین اختلاف |
| --- | --- | --- | --- | --- |
| total sequences | EXACT | 0 | 0 | FastQC 1000000, seqqc 1000000 |
| sequence length | EXACT | 0 | 0 | FastQC 75, seqqc 75-75 |
| overall GC% | EXACT | 0 | 1 | FastQC 33, seqqc 33.03 |
| mean quality | EXACT | 7.105e-15 | 0.1 | no difference |
| median quality | EXACT | 0 | 1 | no difference |
| lower quartile | EXACT | 0 | 1 | no difference |
| upper quartile | EXACT | 0 | 1 | no difference |
| 10th percentile | EXACT | 0 | 1 | no difference |
| 90th percentile | EXACT | 0 | 1 | no difference |
| base content (%) | EXACT | 7.105e-15 | 0.5 | no difference |
| N content (%) | EXACT | 1.735e-18 | 0.5 | no difference |
| GC distribution (FastQC model) | EXACT | 0 | 0.01 | no difference |

## اختلاف عددی هر شاخص

در مجموع 895 عدد با FastQC مقایسه شد (همه‌ی آن‌ها در فایل CSV جزئیات هستند).
هیچ اختلافی بزرگ‌تر از 1e-6 دیده نشد. بزرگ‌ترین مقدار 7.1e-15 است که فقط خطای گرد کردن عدد اعشاری در کامپیوتر است.

## توضیح اختلاف‌ها

- همه‌ی بررسی‌ها در حد مجاز بود.

## تفاوت‌های تعریفی (بین خروجی معمولی seqqc و FastQC)

مقایسه‌ی بالا با قاعده‌های FastQC انجام شده است. فایل‌های CSV خود seqqc در چند جا عمداً تعریف دیگری دارند:

- `per_position_quality.csv` هر موقعیت را جدا می‌دهد (FastQC موقعیت‌ها را در خوانش‌های بلند گروه می‌کند) و برای موقعیت‌های دارای ۱۰۰ باز یا کمتر هم میانه و چارک دارد (FastQC آنجا NaN می‌دهد).
- `per_position_bases.csv` درصدها را با N حساب می‌کند (جمع A+C+G+T+N = 100)؛ FastQC درصد A/C/G/T را بدون N می‌دهد.
- GC کل: seqqc عدد اعشاری می‌دهد، FastQC فقط بخش صحیح آن را.
- `gc_distribution.csv` هیستوگرام ساده‌ی GC% هر خوانش (روی کل طول خوانش) است؛ منحنی FastQC مدل‌سازی‌شده و روی طول کوتاه‌شده است.

ماژول‌هایی از FastQC که seqqc ندارد و مقایسه نشده‌اند: Per tile sequence quality، Per sequence quality scores، Sequence Length Distribution، Sequence Duplication Levels، Overrepresented sequences و Adapter Content.

## قاعده‌های FastQC که seqqc هم دنبال می‌کند

- **بازه‌ی موقعیت‌ها** (مثلاً `10-14`): میانگین کیفیت = میانگین ساده‌ی میانگین‌های هر موقعیت (نه میانگین وزنی).
- **میانه، چارک‌ها، صدک ۱۰ و ۹۰:** برای هر موقعیت، کوچک‌ترین کیفیتی که شمارش تجمعی‌اش به `floor(n × p / 100)` برسد؛ برای بازه، میانگین این مقدارها روی موقعیت‌هایی که بیش از ۱۰۰ باز دارند؛ اگر هیچ موقعیتی نداشته باشد NaN.
- **درصد A/C/G/T:** شمارنده‌های بازه جمع می‌شوند و بر A+C+G+T (بدون N) تقسیم می‌شوند؛ **درصد N** = N تقسیم بر همه‌ی بازها.
- **%GC در Basic Statistics:** بخش صحیح (floor) از 100·(G+C)/(A+C+G+T).
- **منحنی GC خوانش‌ها:** FastQC G و C را روی طول کوتاه‌شده‌ی خوانش (بیش از ۱۰۰ ← مضرب ۱۰۰؛ بیش از ۱۰۰۰ ← مضرب ۱۰۰۰) می‌شمارد و شمارش هر خوانش را با یک مدل بین چند درصد مجاور پخش می‌کند (پس عددها اعشاری‌اند و جمعشان با تعداد خوانش‌ها برابر نیست). seqqc همان مدل را روی جدول (طول کوتاه‌شده، تعداد GC) خودش اعمال می‌کند.
