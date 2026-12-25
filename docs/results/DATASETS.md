# داده‌های استفاده‌شده در بررسی‌ها

همه‌ی داده‌ها واقعی‌اند و از مخزن عمومی [nf-core/test-datasets](https://github.com/nf-core/test-datasets) دانلود شده‌اند (هر فایل FASTQ زیرمجموعه‌ای از یک run آرشیو عمومی است). FastQC نسخه‌ی 0.12.1 روی **همان فایلی** اجرا شده که seqqc خوانده است (`fastqc -o <پوشه> <فایل>.fastq.gz`).

## ۱. SRR6357070_1 (داده‌ی اصلی مقایسه؛ هر دو فایل در مخزن)

- ۵۰٬۰۰۰ خوانش ۱۰۱ بازی Illumina از run با شناسه‌ی SRR6357070 (مخمر S. cerevisiae طبق برچسب نام خوانش‌ها)
- دانلود: <https://raw.githubusercontent.com/nf-core/test-datasets/rnaseq/testdata/GSE110004/SRR6357070_1.fastq.gz>
- SHA-256: `3f50541fa9cf2bedc87e7b682ada0fccfdfcd6d27b9bb81f17be230ff140ebe7`
- فایل‌ها: `SRR6357070_1.fastq.gz` و خروجی اصلی FastQC در `SRR6357070_1_fastqc_output.zip`

## ۲. ERR044595_1M_1 (داده‌ی دوم و بنچمارک)

- ۱٬۰۰۰٬۰۰۰ خوانش ۷۵ بازی Illumina از run با شناسه‌ی ERR044595
- دانلود: <https://raw.githubusercontent.com/nf-core/test-datasets/bacass/ERR044595_1M_1.fastq.gz>
- SHA-256: `a44652997aeb9dc3443b8e5688b550bdea2b455686d05a247b648e2805117df6`
- فایل FASTQ (۵۸ مگابایت) برای مخزن بزرگ است؛ خروجی اصلی FastQC در `ERR044595_1M_1_fastqc_output.zip` است.
- برای بنچمارک، ۱۰۰٬۰۰۰ خوانش اول آن هم جدا شد (`scripts/head_fastq.py`).

## ۳. ژنوم واقعی برای دستور `fasta`

- ژنوم *Bacteroides fragilis* (سویه‌ی FDAARGOS_1225)
- دانلود: <https://raw.githubusercontent.com/nf-core/test-datasets/modules/data/genomics/prokaryotes/bacteroides_fragilis/genome/genome.fna.gz>
- SHA-256: `983b00ab06545493d620ae8f3e2ae960a45e41b7e9072c57206e259747a43f57`
- بررسی مستقل: طول و GC% هر دو توالی با یک دستور `awk` جدا حساب شد و با خروجی `seqqc fasta` یکی بود (۵٬۱۵۰٬۷۰۳ باز با ۴۳٫۲۲٪ و ۹۸٬۲۳۵ باز با ۴۲٫۷۰٪).

## آزمون‌های واحد با خروجی واقعی FastQC

`tests/data/real_*` خروجی واقعی FastQC 0.12.1 را برای دو فایل کوچک نگه می‌دارد: ۲۰۰۰ خوانش اول SRR6357070، و ۴۰۰ خوانش از همان run که به طول‌های ۲۰ تا ۱۰۱ کوتاه شده‌اند (برای بررسی طول‌های متفاوت، موقعیت‌های گروه‌شده و موقعیت‌هایی که ۱۰۰ باز یا کمتر دارند). `pytest` مقایسه‌ی آن‌ها را هر بار تکرار می‌کند.

همین بررسی روی `tests/data/sample_dna_reads.fastq` و `tiny.fastq` هم با FastQC واقعی انجام شد و هر ۱۲ مورد EXACT بود؛ در این فایل‌های کوچک FastQC ستون‌های میانه و چارک را NaN می‌نویسد.
