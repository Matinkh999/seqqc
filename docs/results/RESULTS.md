# Results of the final checks

Made by `scripts/run_all_checks.py` on 2026-12-24 20:44.
System: Linux 6.18.44-fc-v5705, Python 3.12.3, seqqc 0.1.0.

| step | result | detail | file |
| --- | --- | --- | --- |
| pytest (all unit tests) | OK | ============================= 168 passed in 40.39s ============================= | [pytest_output.txt](pytest_output.txt) |
| command-line checks | OK | 19 of 19 commands behaved as expected | [cli_checks.txt](cli_checks.txt) |
| streaming benchmark (time and peak memory) | OK | two files of different sizes | [benchmark.md](benchmark.md) |
| comparison with FastQC (SRR6357070_1) | OK | all checks passed (12 of 12 exactly equal) | [SRR6357070_1_report.md](SRR6357070_1_report.md) |
| comparison with FastQC (ERR044595_1M_1) | OK | all checks passed (12 of 12 exactly equal) | [ERR044595_1M_1_report.md](ERR044595_1M_1_report.md) |

## Command-line checks

| command | exit code | expected | result |
| --- | --- | --- | --- |
| `seqqc --version` | 0 | 0 | OK |
| `seqqc -h` | 0 | 0 | OK |
| `seqqc fastq -h` | 0 | 0 | OK |
| `seqqc fasta -h` | 0 | 0 | OK |
| `seqqc compare -h` | 0 | 0 | OK |
| `seqqc benchmark -h` | 0 | 0 | OK |
| `seqqc fastq tests/data/sample_dna_reads.fastq` | 0 | 0 | OK |
| `seqqc fastq tests/data/sample_dna_reads.fastq --out-dir docs/results/sample_results` | 0 | 0 | OK |
| `seqqc fastq tests/data/sample_dna_reads.fastq --per-read docs/results/sample_per_read.csv --show 3` | 0 | 0 | OK |
| `seqqc fastq tests/data/tiny.fastq` | 0 | 0 | OK |
| `seqqc fasta tests/data/tiny.fasta` | 0 | 0 | OK |
| `seqqc fastq no_such_file.fastq` | 1 | 1 | OK |
| `seqqc fastq tests/data/sample_dna_reads.fastq --offset 64` | 1 | 1 | OK |
| `seqqc fastq data/SRR6357070_1.fastq.gz --out-dir docs/results/SRR6357070_1_results --show 3` | 0 | 0 | OK |
| `seqqc compare data/SRR6357070_1.fastq.gz data/SRR6357070_1_fastqc.zip --out docs/results/SRR6357070_1_checks.csv --details docs/results/SRR6357070_1_details.csv --report docs/results/SRR6357070_1_report.md` | 0 | 0 or 1 | OK |
| `seqqc fastq data/ERR044595_1M_1.fastq.gz --out-dir docs/results/ERR044595_1M_1_results --show 3` | 0 | 0 | OK |
| `seqqc compare data/ERR044595_1M_1.fastq.gz data/ERR044595_1M_1_fastqc.zip --out docs/results/ERR044595_1M_1_checks.csv --details docs/results/ERR044595_1M_1_details.csv --report docs/results/ERR044595_1M_1_report.md` | 0 | 0 or 1 | OK |
| `seqqc compare data/SRR6357070_1.fastq.gz data/ERR044595_1M_1_fastqc.zip` | 1 | 1 | OK |
| `seqqc fasta data/B_fragilis_genome.fna.gz` | 0 | 0 | OK |

## Streaming benchmark

Benchmark of the streaming pipeline (all metrics), seqqc 0.1.0, 2026-12-24
System: Linux 6.18.44-fc-v5705, Python 3.12.3

| file | size (MB) | reads | bases | time (s) | reads per second | MB per second | peak memory (MB) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| ERR044595_100k.fastq.gz | 5.6 | 100,000 | 7,500,000 | 2.4 | 40,950 | 2.3 | 15.9 |
| ERR044595_1M_1.fastq.gz | 57.6 | 1,000,000 | 75,000,000 | 21.4 | 46,622 | 2.7 | 16.8 |


## Comparison with FastQC

### SRR6357070_1

- FASTQ file: `SRR6357070_1.fastq.gz`, 2.24 MB, SHA-256 `3f50541fa9cf2bedc87e7b682ada0fccfdfcd6d27b9bb81f17be230ff140ebe7`
- FastQC output: `SRR6357070_1_fastqc.zip`, 0.37 MB, SHA-256 `91e68feb2448338f2f4f1783afccec92679f8999ee54da016e56aa09f71bae35`
- A compressed copy of the FASTQ file is saved here: `SRR6357070_1.fastq.gz`.
- The original FastQC output is saved here: `SRR6357070_1_fastqc_output.zip`.

```
check                           result     difference  allowed   where
total sequences                 EXACT               0        0   FastQC 50000, seqqc 50000
sequence length                 EXACT               0        0   FastQC 101, seqqc 101-101
overall GC%                     EXACT               0        1   FastQC 40, seqqc 40.25
mean quality                    EXACT       7.105e-15      0.1   no difference
median quality                  EXACT               0        1   no difference
lower quartile                  EXACT               0        1   no difference
upper quartile                  EXACT               0        1   no difference
10th percentile                 EXACT               0        1   no difference
90th percentile                 EXACT               0        1   no difference
base content (%)                EXACT       7.105e-15      0.5   no difference
N content (%)                   EXACT       6.939e-18      0.5   no difference
GC distribution (FastQC model)  EXACT               0     0.01   no difference

all checks passed (12 of 12 exactly equal)
```

Full report: [SRR6357070_1_report.md](SRR6357070_1_report.md); every compared number: [SRR6357070_1_details.csv](SRR6357070_1_details.csv).

### ERR044595_1M_1

- FASTQ file: `ERR044595_1M_1.fastq.gz`, 57.60 MB, SHA-256 `a44652997aeb9dc3443b8e5688b550bdea2b455686d05a247b648e2805117df6`
- FastQC output: `ERR044595_1M_1_fastqc.zip`, 0.43 MB, SHA-256 `44b86b96b923700a6870492380eca8c0b352c9091c3530b4edf364a48132bb4e`
- The FASTQ file is too big for the repository (over 20 MB even compressed); only its SHA-256 is recorded.
- The original FastQC output is saved here: `ERR044595_1M_1_fastqc_output.zip`.

```
check                           result     difference  allowed   where
total sequences                 EXACT               0        0   FastQC 1000000, seqqc 1000000
sequence length                 EXACT               0        0   FastQC 75, seqqc 75-75
overall GC%                     EXACT               0        1   FastQC 33, seqqc 33.03
mean quality                    EXACT       7.105e-15      0.1   no difference
median quality                  EXACT               0        1   no difference
lower quartile                  EXACT               0        1   no difference
upper quartile                  EXACT               0        1   no difference
10th percentile                 EXACT               0        1   no difference
90th percentile                 EXACT               0        1   no difference
base content (%)                EXACT       7.105e-15      0.5   no difference
N content (%)                   EXACT       1.735e-18      0.5   no difference
GC distribution (FastQC model)  EXACT               0     0.01   no difference

all checks passed (12 of 12 exactly equal)
```

Full report: [ERR044595_1M_1_report.md](ERR044595_1M_1_report.md); every compared number: [ERR044595_1M_1_details.csv](ERR044595_1M_1_details.csv).

