# Results of the checks

Made by `scripts/run_all_checks.py` on 2026-12-28 18:30, seqqc 0.1.0.

| step | result | detail | file |
| --- | --- | --- | --- |
| pytest (all unit tests) | OK | ============================= 215 passed in 34.96s ============================= | [pytest_output.txt](pytest_output.txt) |
| command-line checks | OK | 22 of 22 commands behaved as expected | [cli_checks.txt](cli_checks.txt) |
| streaming benchmark (time and peak memory) | OK | 5 runs of each file | [benchmark.md](benchmark.md) |
| comparison with FastQC (SRR6357070_1) | OK | RESULT: PASSED (17 of 17 checks exactly equal) | [SRR6357070_1_report.md](SRR6357070_1_report.md) |
| comparison with FastQC (ERR044595_1M_1) | OK | RESULT: PASSED (17 of 17 checks exactly equal) | [ERR044595_1M_1_report.md](ERR044595_1M_1_report.md) |

## System

| item | value |
| --- | --- |
| operating system | Linux-6.18.44-fc-v5796-x86_64-with-glibc2.39 |
| processor | Intel(R) Xeon(R) Processor @ 2.30GHz |
| logical processors | 1 |
| memory (RAM) | 3.9 GB |
| Python | CPython 3.12.3 (64bit) |
| seqqc | 0.1.0 |
| date and time | 2026-12-28 18:30 |

## Command-line checks

Exit codes of `compare`: 0 PASSED, 1 FAILED, 3 INCOMPLETE.

| command | exit code | expected | result |
| --- | --- | --- | --- |
| `seqqc --version` | 0 | 0 | OK |
| `seqqc -h` | 0 | 0 | OK |
| `seqqc fastq -h` | 0 | 0 | OK |
| `seqqc fasta -h` | 0 | 0 | OK |
| `seqqc compare -h` | 0 | 0 | OK |
| `seqqc benchmark -h` | 0 | 0 | OK |
| `seqqc fastq tests/data/sample_dna_reads.fastq` | 0 | 0 | OK |
| `seqqc fastq tests/data/sample_dna_reads.fastq --out-dir <temp>/sample_results` | 0 | 0 | OK |
| `seqqc fastq tests/data/sample_dna_reads.fastq --per-read <temp>/per_read.csv --show 3` | 0 | 0 | OK |
| `seqqc fastq tests/data/tiny.fastq` | 0 | 0 | OK |
| `seqqc fasta tests/data/tiny.fasta` | 0 | 0 | OK |
| `seqqc fastq no_such_file.fastq` | 1 | 1 | OK |
| `seqqc fastq tests/data/sample_dna_reads.fastq --offset 64` | 1 | 1 | OK |
| `seqqc fastq <temp>/wrapped.fastq` | 1 | 1 | OK |
| `seqqc compare tests/data/real_SRR6357070_2000.fastq.gz tests/data/real_SRR6357070_2000_fastqc_data.txt` | 0 | 0 | OK |
| `seqqc compare tests/data/real_varlen_400.fastq.gz tests/data/real_SRR6357070_2000_fastqc_data.txt` | 1 | 1 | OK |
| `seqqc compare tests/data/sample_dna_reads.fastq tests/data/sample_dna_reads_fastqc_data.txt` | 3 | 3 | OK |
| `seqqc fastq data/SRR6357070_1.fastq.gz --out-dir <temp>/SRR6357070_1_results --show 3` | 0 | 0 | OK |
| `seqqc compare data/SRR6357070_1.fastq.gz data/SRR6357070_1_fastqc.zip --out docs/results/SRR6357070_1_checks.csv --details docs/results/SRR6357070_1_details.csv --report docs/results/SRR6357070_1_report.md` | 0 | 0 | OK |
| `seqqc fastq data/ERR044595_1M_1.fastq.gz --out-dir <temp>/ERR044595_1M_1_results --show 3` | 0 | 0 | OK |
| `seqqc compare data/ERR044595_1M_1.fastq.gz data/ERR044595_1M_1_fastqc.zip --out docs/results/ERR044595_1M_1_checks.csv --details docs/results/ERR044595_1M_1_details.csv --report docs/results/ERR044595_1M_1_report.md` | 0 | 0 | OK |
| `seqqc fasta data/B_fragilis_genome.fna.gz` | 0 | 0 | OK |

## Streaming benchmark

Summary (5 runs of every file, each run in a new process)

| file | size (MB) | reads | bases | time median (s) | time min-max (s) | reads per second (median) | peak memory median (MB) | peak memory max (MB) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ERR044595_100k.fastq.gz | 5.6 | 100,000 | 7,500,000 | 1.60 | 1.51-1.78 | 62,473 | 15.3 | 15.4 |
| ERR044595_1M_1.fastq.gz | 57.6 | 1,000,000 | 75,000,000 | 16.50 | 15.50-18.60 | 60,611 | 16.3 | 16.4 |

Every run and the system: [benchmark.md](benchmark.md), [benchmark_runs.csv](benchmark_runs.csv).

## Comparison with FastQC

### SRR6357070_1

- FASTQ file: `SRR6357070_1.fastq.gz`, 2.24 MB, SHA-256 `3f50541fa9cf2bedc87e7b682ada0fccfdfcd6d27b9bb81f17be230ff140ebe7`
- FastQC output: `SRR6357070_1_fastqc.zip`, 0.37 MB, SHA-256 `91e68feb2448338f2f4f1783afccec92679f8999ee54da016e56aa09f71bae35`
- A compressed copy of the FASTQ file is saved here: `SRR6357070_1.fastq.gz`.
- The original FastQC output is saved here: `SRR6357070_1_fastqc_output.zip`.

```
check                                 result     difference  allowed   where / why
input: file name                      EXACT               0     same   SRR6357070_1.fastq.gz
input: encoding                       EXACT               0     same   FastQC 'Sanger / Illumina 1.9', seqqc offset 33
total sequences                       EXACT               0        0   FastQC 50000, seqqc 50000
sequence length                       EXACT               0        0   FastQC 101, seqqc 101-101
input: length distribution            EXACT               0        0   no difference
input: per-read quality distribution  EXACT               0        0   no difference
input: exact content per position     EXACT       7.105e-15        0   no difference
overall GC%                           EXACT               0        1   FastQC 40, seqqc 40.25
mean quality                          EXACT       7.105e-15      0.1   no difference
median quality                        EXACT               0        1   no difference
lower quartile                        EXACT               0        1   no difference
upper quartile                        EXACT               0        1   no difference
10th percentile                       EXACT               0        1   no difference
90th percentile                       EXACT               0        1   no difference
base content (%)                      EXACT       7.105e-15      0.5   no difference
N content (%)                         EXACT       6.939e-18      0.5   no difference
GC distribution (FastQC model)        EXACT               0     0.01   no difference

RESULT: PASSED (17 of 17 checks exactly equal)
```

Full report: [SRR6357070_1_report.md](SRR6357070_1_report.md); every compared number: [SRR6357070_1_details.csv](SRR6357070_1_details.csv).

### ERR044595_1M_1

- FASTQ file: `ERR044595_1M_1.fastq.gz`, 57.60 MB, SHA-256 `a44652997aeb9dc3443b8e5688b550bdea2b455686d05a247b648e2805117df6`
- FastQC output: `ERR044595_1M_1_fastqc.zip`, 0.43 MB, SHA-256 `44b86b96b923700a6870492380eca8c0b352c9091c3530b4edf364a48132bb4e`
- The FASTQ file is too big for the repository (over 20 MB even compressed); only its SHA-256 is recorded.
- The original FastQC output is saved here: `ERR044595_1M_1_fastqc_output.zip`.

```
check                                 result     difference  allowed   where / why
input: file name                      EXACT               0     same   ERR044595_1M_1.fastq.gz
input: encoding                       EXACT               0     same   FastQC 'Sanger / Illumina 1.9', seqqc offset 33
total sequences                       EXACT               0        0   FastQC 1000000, seqqc 1000000
sequence length                       EXACT               0        0   FastQC 75, seqqc 75-75
input: length distribution            EXACT               0        0   no difference
input: per-read quality distribution  EXACT               0        0   no difference
input: exact content per position     EXACT       7.105e-15        0   no difference
overall GC%                           EXACT               0        1   FastQC 33, seqqc 33.03
mean quality                          EXACT       7.105e-15      0.1   no difference
median quality                        EXACT               0        1   no difference
lower quartile                        EXACT               0        1   no difference
upper quartile                        EXACT               0        1   no difference
10th percentile                       EXACT               0        1   no difference
90th percentile                       EXACT               0        1   no difference
base content (%)                      EXACT       7.105e-15      0.5   no difference
N content (%)                         EXACT       1.735e-18      0.5   no difference
GC distribution (FastQC model)        EXACT               0     0.01   no difference

RESULT: PASSED (17 of 17 checks exactly equal)
```

Full report: [ERR044595_1M_1_report.md](ERR044595_1M_1_report.md); every compared number: [ERR044595_1M_1_details.csv](ERR044595_1M_1_details.csv).

