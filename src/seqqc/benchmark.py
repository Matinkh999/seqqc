"""Benchmark of the streaming pipeline: run time and peak memory for files of different sizes.

Every file is processed in a fresh Python process (so the peak memory of one file does
not hide the next one): `python -m seqqc.benchmark --worker FILE` does the work and prints
one line of JSON.
"""

import argparse
import json
import os
import platform
import random
import subprocess
import sys
import tempfile
import time
from datetime import date

from . import __version__


def peak_memory_mb():
    """Peak memory of this process in MB (None if the operating system does not tell)."""
    system = platform.system()
    try:
        if system == "Windows":
            import ctypes
            from ctypes import wintypes

            class Counters(ctypes.Structure):
                _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD),
                            ("PeakWorkingSetSize", ctypes.c_size_t), ("WorkingSetSize", ctypes.c_size_t),
                            ("QuotaPeakPagedPoolUsage", ctypes.c_size_t), ("QuotaPagedPoolUsage", ctypes.c_size_t),
                            ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t), ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                            ("PagefileUsage", ctypes.c_size_t), ("PeakPagefileUsage", ctypes.c_size_t)]

            kernel32, psapi = ctypes.windll.kernel32, ctypes.windll.psapi
            kernel32.GetCurrentProcess.restype = wintypes.HANDLE
            psapi.GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.POINTER(Counters), wintypes.DWORD]
            counters = Counters()
            counters.cb = ctypes.sizeof(Counters)
            if psapi.GetProcessMemoryInfo(kernel32.GetCurrentProcess(), ctypes.byref(counters), counters.cb):
                return counters.PeakWorkingSetSize / 1048576
            return None
        import resource
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return peak / 1048576 if system == "Darwin" else peak / 1024
    except Exception:
        return None


def run_worker(path, offset=33, trace=False):
    """Run the full pipeline on one file in THIS process; return the measurements as a dict."""
    from .pipeline import default_metrics, run_fastq

    metrics = default_metrics(offset)
    traced_peak = None
    if trace:
        import tracemalloc
        tracemalloc.start()
    try:
        start = time.perf_counter()
        run_fastq(path, metrics, offset)
        seconds = time.perf_counter() - start
        if trace:
            traced_peak = tracemalloc.get_traced_memory()[1] / 1048576
    finally:
        if trace:
            tracemalloc.stop()          # leaving it on would spoil any later measurement
    acc = next(m for m in metrics if m.name == "read_quality").acc
    result = {"file": os.path.basename(str(path)), "size_mb": os.path.getsize(path) / 1e6,
              "reads": acc.reads, "bases": acc.bases, "seconds": seconds}
    if trace:
        result["peak_mb"], result["peak_kind"] = traced_peak, "Python"
    else:
        result["peak_mb"] = peak_memory_mb()
        result["peak_kind"] = "process" if result["peak_mb"] is not None else None
    return result


def _worker_process(path, offset, trace=False):
    package_parent = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    env = dict(os.environ, PYTHONPATH=package_parent + os.pathsep + os.environ.get("PYTHONPATH", ""))
    command = [sys.executable, "-m", "seqqc.benchmark", "--worker", str(path), "--offset", str(offset)]
    if trace:
        command.append("--trace")
    done = subprocess.run(command, capture_output=True, text=True, env=env)
    if done.returncode != 0:
        raise RuntimeError(f"the benchmark of {path} failed:\n{done.stderr.strip()}")
    return json.loads(done.stdout.strip().splitlines()[-1])


def benchmark_files(paths, offset=33):
    """One measurement per file, each in its own process."""
    results = []
    for path in paths:
        result = _worker_process(path, offset)
        if result["peak_mb"] is None:              # the system does not tell: measure Python's own allocations
            result = dict(result, **{k: v for k, v in _worker_process(path, offset, trace=True).items()
                                     if k in ("peak_mb", "peak_kind")})
        results.append(result)
    return results


def make_synthetic_fastq(path, reads, length=100, seed=1):
    """Write a FASTQ file with random reads (read by read; nothing is kept in memory)."""
    rng = random.Random(seed)
    pool = [("".join(rng.choices("ACGTN", weights=[30, 20, 20, 29, 1], k=length)),
             "".join(rng.choices("IHGF5+#", weights=[40, 20, 15, 10, 8, 4, 3], k=length))) for _ in range(500)]
    with open(path, "w", newline="\n") as handle:
        for i in range(reads):
            seq, qual = pool[i % 500]
            handle.write(f"@read{i}\n{seq}\n+\n{qual}\n")


def format_markdown(results):
    system = f"{platform.system()} {platform.release()}"
    lines = [f"Benchmark of the streaming pipeline (all metrics), seqqc {__version__}, {date.today()}",
             f"System: {system}, Python {platform.python_version()}", "",
             "| file | size (MB) | reads | bases | time (s) | reads per second | MB per second | peak memory (MB) |",
             "| --- | --- | --- | --- | --- | --- | --- | --- |"]
    for r in results:
        peak = "n/a" if r["peak_mb"] is None else f"{r['peak_mb']:.1f}" + (" (Python allocations)" if r["peak_kind"] == "Python" else "")
        lines.append(f"| {r['file']} | {r['size_mb']:.1f} | {r['reads']:,} | {r['bases']:,} | {r['seconds']:.1f} | "
                     f"{r['reads'] / r['seconds']:,.0f} | {r['size_mb'] / r['seconds']:.1f} | {peak} |")
    return "\n".join(lines)


def run_benchmark(files=(), reads=(), offset=33, out=None):
    """Benchmark the given files and/or freshly made synthetic files of the given read counts."""
    paths = list(files)
    with tempfile.TemporaryDirectory() as folder:
        for count in reads:
            path = os.path.join(folder, f"synthetic_{count}_reads.fastq")
            make_synthetic_fastq(path, count)
            paths.append(path)
        results = benchmark_files(paths, offset)
    text = format_markdown(results)
    if out:
        with open(out, "w", encoding="utf-8", newline="\n") as handle:
            handle.write(text + "\n")
    return text, results


def main(argv=None):
    parser = argparse.ArgumentParser(prog="seqqc.benchmark", description="Run time and peak memory of seqqc on FASTQ files.")
    parser.add_argument("files", nargs="*", help="FASTQ files to benchmark (use files of different sizes)")
    parser.add_argument("--reads", type=int, nargs="+", default=[], metavar="N",
                        help="also benchmark synthetic files with N reads each")
    parser.add_argument("--offset", type=int, choices=(33, 64), default=33)
    parser.add_argument("--out", metavar="FILE", help="write the table to this file")
    parser.add_argument("--worker", metavar="FILE", help=argparse.SUPPRESS)
    parser.add_argument("--trace", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args(argv)
    if args.worker:
        print(json.dumps(run_worker(args.worker, args.offset, args.trace)))
        return 0
    if not args.files and not args.reads:
        parser.error("give at least one FASTQ file or --reads N")
    try:
        text, _ = run_benchmark(args.files, args.reads, args.offset, args.out)
    except (OSError, RuntimeError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
