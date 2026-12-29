"""The main command line:  seqqc fastq | fasta | compare | benchmark  (and seqqc --version)."""

import argparse
import csv
import sys

from . import __version__
from .benchmark import run_benchmark
from .compare import (EXIT_CODES, FastQCFormatError, format_checks, run_comparison, write_checks_csv,
                      write_details_csv, write_report)
from .fasta_stats import main as fasta_main
from .fastq_stats import format_summary
from .io import FormatError
from .pipeline import default_metrics, extra_summary_lines, run_fastq, write_tables

ERRORS = (OSError, FormatError, FastQCFormatError, UnicodeDecodeError)


def build_parser():
    parser = argparse.ArgumentParser(
        prog="seqqc",
        description="Quality control for DNA sequencing data (FASTQ / FASTA).",
    )
    parser.add_argument("--version", action="version", version=f"seqqc {__version__}")
    commands = parser.add_subparsers(dest="command", metavar="command")

    fastq = commands.add_parser("fastq", help="quality report of a FASTQ file")
    fastq.add_argument("fastq", help="FASTQ file (.fastq, .fq; .gz is fine)")
    fastq.add_argument("--offset", type=int, choices=(33, 64), default=33,
                       help="Phred offset of the quality characters (default: 33)")
    fastq.add_argument("--out-dir", metavar="DIR",
                       help="write the numeric results as CSV files into this directory")
    fastq.add_argument("--per-read", metavar="CSV",
                       help="also write the mean Phred score of every read to this CSV file")
    fastq.add_argument("--show", type=int, default=5, metavar="N",
                       help="print the mean Phred score of the first N reads (default: 5)")

    fasta = commands.add_parser("fasta", help="length and GC%% of every sequence of a FASTA file")
    fasta.add_argument("fasta", help="FASTA file (.fasta, .fa, .fna; .gz is fine)")

    compare = commands.add_parser("compare", help="compare seqqc with the data file written by FastQC",
                                  description="Exit code 0: PASSED (every required check made and passed). "
                                              "1: FAILED or an input error. 3: INCOMPLETE (a required check could not be made).")
    compare.add_argument("fastq", help="the FASTQ file that FastQC analysed")
    compare.add_argument("fastqc", help="fastqc_data.txt, or the *_fastqc.zip file that contains it")
    compare.add_argument("--offset", type=int, choices=(33, 64), default=33,
                         help="Phred offset of the quality characters (default: 33)")
    compare.add_argument("--allow-renamed", action="store_true",
                         help="the FASTQ file was renamed after FastQC read it: do not compare the file names")
    compare.add_argument("--out", metavar="CSV", help="also write the table of checks to this CSV file")
    compare.add_argument("--details", metavar="CSV", help="write every compared number (FastQC, seqqc, difference) to this CSV file")
    compare.add_argument("--report", metavar="MD", help="write a full report (Markdown) with the results and the explanation of differences")

    bench = commands.add_parser("benchmark", help="run time and peak memory on files of different sizes")
    bench.add_argument("files", nargs="*", help="FASTQ files to benchmark (use files of different sizes)")
    bench.add_argument("--reads", type=int, nargs="+", default=[], metavar="N",
                       help="also benchmark synthetic files with N reads each")
    bench.add_argument("--offset", type=int, choices=(33, 64), default=33,
                       help="Phred offset of the quality characters (default: 33)")
    bench.add_argument("--repeat", type=int, default=3, metavar="N", help="runs of every file (default: 3)")
    bench.add_argument("--out", metavar="FILE", help="write the report (Markdown) to this file")
    bench.add_argument("--csv", metavar="FILE", help="write every run to this CSV file")
    return parser


def _fastq_command(args):
    metrics = default_metrics(args.offset)
    by_name = {metric.name: metric for metric in metrics}
    quality = by_name["read_quality"]
    first_reads = []
    csv_file = writer = None

    def on_read(record):
        mean = quality.last_mean
        read_id = (record.name.split() or ["(unnamed)"])[0]
        if len(first_reads) < args.show:
            first_reads.append((read_id, len(record.seq), mean))
        if writer:
            writer.writerow([read_id, len(record.seq), f"{mean:.4f}"])

    written = []
    try:
        if args.per_read:
            csv_file = open(args.per_read, "w", newline="", encoding="utf-8")
            writer = csv.writer(csv_file)
            writer.writerow(["read_id", "length", "mean_phred"])
        run_fastq(args.fastq, metrics, args.offset, on_read)
        if quality.acc.reads == 0:
            print(f"error: no reads found in {args.fastq}", file=sys.stderr)
            return 1
        if args.out_dir:
            written = write_tables(metrics, args.out_dir)
    except ERRORS as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    finally:
        if csv_file:
            csv_file.close()

    print(format_summary(quality.acc, args.fastq, first_reads, extra_summary_lines(metrics)))
    if written:
        print("", f"CSV files in {args.out_dir}:", sep="\n")
        for name in written:
            print(f"  {name}")
    return 0


def _compare_command(args):
    try:
        comparison = run_comparison(args.fastq, args.fastqc, args.offset, args.allow_renamed)
        if args.out:
            write_checks_csv(comparison.checks, args.out)
        if args.details:
            write_details_csv(comparison.details, args.details)
        if args.report:
            write_report(comparison, args.report)
    except ERRORS as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    print(format_checks(comparison.checks))
    return EXIT_CODES[comparison.verdict]


def _benchmark_command(args):
    if not args.files and not args.reads:
        print("error: give at least one FASTQ file or --reads N", file=sys.stderr)
        return 1
    try:
        text, _ = run_benchmark(args.files, args.reads, args.offset, args.out, args.repeat, args.csv)
    except (OSError, RuntimeError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    print(text)
    return 0


def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command == "fastq":
        return _fastq_command(args)
    if args.command == "fasta":
        return fasta_main([args.fasta])
    if args.command == "compare":
        return _compare_command(args)
    if args.command == "benchmark":
        return _benchmark_command(args)
    parser.print_help()
    return 0
