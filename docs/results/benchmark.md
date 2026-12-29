# Benchmark of the streaming pipeline (all metrics)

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

## Summary (5 runs of every file, each run in a new process)

| file | size (MB) | reads | bases | time median (s) | time min-max (s) | reads per second (median) | peak memory median (MB) | peak memory max (MB) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ERR044595_100k.fastq.gz | 5.6 | 100,000 | 7,500,000 | 1.60 | 1.51-1.78 | 62,473 | 15.3 | 15.4 |
| ERR044595_1M_1.fastq.gz | 57.6 | 1,000,000 | 75,000,000 | 16.50 | 15.50-18.60 | 60,611 | 16.3 | 16.4 |

## Every run

| file | run | time (s) | peak memory (MB) |
| --- | --- | --- | --- |
| ERR044595_100k.fastq.gz | 1 | 1.60 | 15.3 |
| ERR044595_100k.fastq.gz | 2 | 1.52 | 15.3 |
| ERR044595_100k.fastq.gz | 3 | 1.78 | 15.3 |
| ERR044595_100k.fastq.gz | 4 | 1.51 | 15.3 |
| ERR044595_100k.fastq.gz | 5 | 1.70 | 15.4 |
| ERR044595_1M_1.fastq.gz | 1 | 17.02 | 16.3 |
| ERR044595_1M_1.fastq.gz | 2 | 16.50 | 16.3 |
| ERR044595_1M_1.fastq.gz | 3 | 15.50 | 16.3 |
| ERR044595_1M_1.fastq.gz | 4 | 16.11 | 16.4 |
| ERR044595_1M_1.fastq.gz | 5 | 18.60 | 16.3 |

## Files

| file | SHA-256 |
| --- | --- |
| ERR044595_100k.fastq.gz | 7f1007ad629db9133bf730f0989343c1e01b11bb7d32b9d214188e6ee33c48b9 |
| ERR044595_1M_1.fastq.gz | a44652997aeb9dc3443b8e5688b550bdea2b455686d05a247b648e2805117df6 |
