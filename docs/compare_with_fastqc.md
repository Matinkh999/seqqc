# مقایسه با FastQC

## نتیجه‌ی مقایسه

| نتیجه | معنا | کد خروج |
| --- | --- | --- |
| PASSED | همه‌ی ۱۷ بررسی ضروری انجام و قبول شد | 0 |
| FAILED | دست‌کم یک بررسی رد شد (یا ورودی خراب است) | 1 |
| INCOMPLETE | چیزی رد نشد ولی یک بررسی ضروری انجام‌نشدنی بود | 3 |

بررسی انجام‌نشده (SKIPPED) هیچ‌وقت موفقیت حساب نمی‌شود. مثلاً FastQC برای موقعیت‌های ۱۰۰ باز یا کمتر میانه و چارک نمی‌دهد، پس فایل نمونه‌ی ۱۰ خوانشی INCOMPLETE می‌شود.

## بررسی‌ها

**ورودی‌ها** (باید دقیقاً یکی باشند): نام فایل، Encoding در برابر offset، تعداد خوانش‌ها، کمترین و بیشترین طول، توزیع طول‌ها، توزیع میانگین کیفیت خوانش‌ها، و محتوای دقیق هر موقعیت (میانگین کیفیت و درصد بازها و N). برابر بودن تعداد خوانش‌ها به‌تنهایی چیزی را ثابت نمی‌کند.

فایل FastQC باید کامل باشد (خط `##FastQC`، همه‌ی ماژول‌ها بسته‌شده، بدون تکرار) و ردیف‌هایش همه‌ی موقعیت‌ها را بدون فاصله بپوشانند. فایل FASTQ رکورد به رکورد اعتبارسنجی می‌شود.

محدودیت: FastQC هش فایل را ذخیره نمی‌کند، پس «یکسان بودن» از روی محتوای خروجی آن سنجیده می‌شود. تغییری که هیچ عدد خروجی را عوض نکند (مثل ترتیب خوانش‌ها) دیده نمی‌شود. SHA-256 هر دو فایل در گزارش ثبت می‌شود.

**شاخص‌ها** و اختلاف مجاز: GC کل ۱؛ میانگین کیفیت ۰٫۱؛ میانه، چارک‌ها و صدک ۱۰ و ۹۰ برابر ۱؛ درصد بازها و N برابر ۰٫۵؛ توزیع GC (مدل FastQC) ۰٫۰۱ خوانش.

اگر فایل FASTQ بعد از اجرای FastQC تغییر نام داده، `--allow-renamed` بررسی نام را کنار می‌گذارد.

## قاعده‌های FastQC که seqqc دنبال می‌کند

با خروجی واقعی FastQC 0.12.1 آزموده شده‌اند (`tests/data/*_fastqc_data.txt`):

- برای بازه‌ی موقعیت‌ها (مثل `10-14`): میانگین = میانگین ساده‌ی میانگین موقعیت‌ها؛ میانه و صدک‌ها = میانگین روی موقعیت‌هایی که بیش از ۱۰۰ باز دارند (وگرنه NaN).
- درصد A/C/G/T از A+C+G+T؛ درصد N از همه‌ی بازها.
- `%GC` بخش صحیح عدد است.
- «Per sequence quality scores» بخش صحیح میانگین هر خوانش را می‌شمارد.
- منحنی GC: خوانش‌های بلندتر از ۱۰۰ تا مضرب ۱۰۰ کوتاه می‌شوند و شمارش هر خوانش بین درصدهای مجاور پخش می‌شود.

## اجرا

دستورها را در CMD و داخل پوشه‌ی پروژه بزن.

```
mkdir data
curl -L -o data/SRR6357070_1.fastq.gz https://raw.githubusercontent.com/nf-core/test-datasets/rnaseq/testdata/GSE110004/SRR6357070_1.fastq.gz
curl -L -o data/ERR044595_1M_1.fastq.gz https://raw.githubusercontent.com/nf-core/test-datasets/bacass/ERR044595_1M_1.fastq.gz
curl -L -o data/genome.fna.gz https://raw.githubusercontent.com/nf-core/test-datasets/modules/data/genomics/prokaryotes/bacteroides_fragilis/genome/genome.fna.gz
python scripts/head_fastq.py data/ERR044595_1M_1.fastq.gz data/ERR044595_100k.fastq.gz 100000
```

FastQC (`run_fastqc.bat`): File > Open برای `data/SRR6357070_1.fastq.gz`، بعد File > Save Report در پوشه‌ی `data`. بعد:

```
pip install pytest
python scripts/run_all_checks.py --fastq data/SRR6357070_1.fastq.gz --fastqc data/SRR6357070_1_fastqc.zip --fasta data/genome.fna.gz --bench-files data/ERR044595_100k.fastq.gz data/ERR044595_1M_1.fastq.gz
```

نتایج در `docs/results/` نوشته می‌شوند و نتایج قبلی مقایسه را جایگزین می‌کنند. فقط مقایسه:

```
python scripts/run_seqqc.py compare data/SRR6357070_1.fastq.gz data/SRR6357070_1_fastqc.zip --report report.md
```
