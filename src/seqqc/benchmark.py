"""Benchmark of the streaming pipeline: run time and peak memory for files of different sizes.

Every file is processed several times, each time in a fresh Python process (so the peak
memory of one run does not hide the next one): `python -m seqqc.benchmark --worker FILE`
does the work and prints one line of JSON. The report gives the median, minimum and
maximum of the runs, every single run, and the system the runs were made on.
"""

import argparse
import json
import os
import platform
import sys
import time

# csv, hashlib, random, statistics, subprocess, tempfile and datetime are imported inside the functions that
# need them: a worker process must not load them, or they would be counted in the measured peak memory.

from . import __version__


def cpu_name():
    """The processor's name, as the operating system gives it."""
    import subprocess
    system = platform.system()
    try:
        if system == "Linux":
            with open("/proc/cpuinfo", encoding="utf-8") as handle:
                for line in handle:
                    if line.lower().startswith("model name"):
                        return line.split(":", 1)[1].strip()
        elif system == "Windows":
            import winreg
            with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, r"HARDWARE\DESCRIPTION\System\CentralProcessor\0") as key:
                return winreg.QueryValueEx(key, "ProcessorNameString")[0].strip()
        elif system == "Darwin":
            name = subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"], capture_output=True, text=True).stdout.strip()
            if name:
                return name
    except Exception:
        pass
    return platform.processor() or platform.machine() or "unknown"


def total_ram_gb():
    """Installed memory in GB (None if the operating system does not tell)."""
    try:
        if platform.system() == "Windows":
            import ctypes

            class Status(ctypes.Structure):
                _fields_ = [("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong)] + [
                    (name, ctypes.c_ulonglong) for name in (
                        "ullTotalPhys", "ullAvailPhys", "ullTotalPageFile", "ullAvailPageFile",
                        "ullTotalVirtual", "ullAvailVirtual", "ullAvailExtendedVirtual")]

            status = Status()
            status.dwLength = ctypes.sizeof(Status)
            if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status)):
                return status.ullTotalPhys / 1024 ** 3
            return None
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 1024 ** 3
    except Exception:
        return None


def system_info():
    """What the measurements depend on, as {item: value}."""
    from datetime import datetime
    ram = total_ram_gb()
    return {
        "operating system": platform.platform(),
        "processor": cpu_name(),
        "logical processors": str(os.cpu_count() or "unknown"),
        "memory (RAM)": "unknown" if ram is None else f"{ram:.1f} GB",
        "Python": f"{platform.python_implementation()} {platform.python_version()} ({platform.architecture()[0]})",
        "seqqc": __version__,
        "date and time": datetime.now().strftime("%Y-%m-%d %H:%M"),
    }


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
        if system == "Linux":
            # NOT resource.getrusage().ru_maxrss: on Linux that number is inherited from the program that
            # started this process, so it can show the parent's memory. VmHWM belongs to this process only.
            with open("/proc/self/status", encoding="utf-8") as handle:
                for line in handle:
                    if line.startswith("VmHWM:"):
                        return int(line.split()[1]) / 1024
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
    import subprocess
    package_parent = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    env = dict(os.environ, PYTHONPATH=package_parent + os.pathsep + os.environ.get("PYTHONPATH", ""))
    command = [sys.executable, "-m", "seqqc.benchmark", "--worker", str(path), "--offset", str(offset)]
    if trace:
        command.append("--trace")
    done = subprocess.run(command, capture_output=True, text=True, env=env)
    if done.returncode != 0:
        raise RuntimeError(f"the benchmark of {path} failed:\n{done.stderr.strip()}")
    return json.loads(done.stdout.strip().splitlines()[-1])


def _sha256(path):
    import hashlib
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _one_run(path, offset):
    result = _worker_process(path, offset)
    if result["peak_mb"] is None:              # the system does not tell: measure Python's own allocations
        traced = _worker_process(path, offset, trace=True)
        result["peak_mb"], result["peak_kind"] = traced["peak_mb"], traced["peak_kind"]
    return result


def summarize(runs):
    """One line of the summary table from the runs of one file."""
    import statistics
    seconds = [r["seconds"] for r in runs]
    peaks = [r["peak_mb"] for r in runs if r["peak_mb"] is not None]
    first = runs[0]
    return {"file": first["file"], "size_mb": first["size_mb"], "reads": first["reads"], "bases": first["bases"],
            "sha256": first.get("sha256", ""), "runs": len(runs), "seconds_median": statistics.median(seconds),
            "seconds_min": min(seconds), "seconds_max": max(seconds),
            "peak_median": statistics.median(peaks) if peaks else None, "peak_max": max(peaks) if peaks else None,
            "peak_kind": first["peak_kind"], "all_runs": runs}


def benchmark_files(paths, offset=33, repeat=3):
    """`repeat` measurements of every file, each in its own process; one summary per file."""
    if repeat < 1:
        raise ValueError("the number of runs must be at least 1")
    summaries = []
    for path in paths:
        runs = [_one_run(path, offset) for _ in range(repeat)]
        for run in runs:
            run["sha256"] = _sha256(path)
        summaries.append(summarize(runs))
    return summaries


def make_synthetic_fastq(path, reads, length=100, seed=1):
    """Write a FASTQ file with random reads (read by read; nothing is kept in memory)."""
    import random
    rng = random.Random(seed)
    pool = [("".join(rng.choices("ACGTN", weights=[30, 20, 20, 29, 1], k=length)),
             "".join(rng.choices("IHGF5+#", weights=[40, 20, 15, 10, 8, 4, 3], k=length))) for _ in range(500)]
    with open(path, "w", newline="\n") as handle:
        for i in range(reads):
            seq, qual = pool[i % 500]
            handle.write(f"@read{i}\n{seq}\n+\n{qual}\n")


def _mb(value):
    return "n/a" if value is None else f"{value:.1f}"


def format_markdown(summaries, info=None):
    info = system_info() if info is None else info
    runs = summaries[0]["runs"] if summaries else 0
    lines = ["# Benchmark of the streaming pipeline (all metrics)", "", "## System", "", "| item | value |", "| --- | --- |"]
    lines += [f"| {item} | {value} |" for item, value in info.items()]
    lines += ["", f"## Summary ({runs} runs of every file, each run in a new process)", "",
              "| file | size (MB) | reads | bases | time median (s) | time min-max (s) | reads per second (median) | peak memory median (MB) | peak memory max (MB) |",
              "| --- | --- | --- | --- | --- | --- | --- | --- | --- |"]
    for s in summaries:
        lines.append(f"| {s['file']} | {s['size_mb']:.1f} | {s['reads']:,} | {s['bases']:,} | {s['seconds_median']:.2f} | "
                     f"{s['seconds_min']:.2f}-{s['seconds_max']:.2f} | {s['reads'] / s['seconds_median']:,.0f} | "
                     f"{_mb(s['peak_median'])} | {_mb(s['peak_max'])} |")
    if any(s["peak_kind"] == "Python" for s in summaries):
        lines += ["", "Peak memory: Python's own allocations (the operating system did not give the process peak)."]
    lines += ["", "## Every run", "", "| file | run | time (s) | peak memory (MB) |", "| --- | --- | --- | --- |"]
    for s in summaries:
        lines += [f"| {s['file']} | {number} | {r['seconds']:.2f} | {_mb(r['peak_mb'])} |" for number, r in enumerate(s["all_runs"], start=1)]
    lines += ["", "## Files", "", "| file | SHA-256 |", "| --- | --- |"]
    lines += [f"| {s['file']} | {s['sha256']} |" for s in summaries]
    return "\n".join(lines)


def write_runs_csv(summaries, path, info):
    import csv
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["file", "sha256", "size_mb", "reads", "bases", "run", "seconds", "peak_mb", "peak_kind"] + list(info))
        for s in summaries:
            for number, r in enumerate(s["all_runs"], start=1):
                writer.writerow([s["file"], s["sha256"], f"{s['size_mb']:.3f}", s["reads"], s["bases"], number,
                                 f"{r['seconds']:.4f}", "" if r["peak_mb"] is None else f"{r['peak_mb']:.2f}", r["peak_kind"]]
                                + list(info.values()))


def run_benchmark(files=(), reads=(), offset=33, out=None, repeat=3, csv_path=None):
    """Benchmark the given files and/or freshly made synthetic files of the given read counts."""
    import tempfile
    paths = list(files)
    with tempfile.TemporaryDirectory() as folder:
        for count in reads:
            path = os.path.join(folder, f"synthetic_{count}_reads.fastq")
            make_synthetic_fastq(path, count)
            paths.append(path)
        summaries = benchmark_files(paths, offset, repeat)
    info = system_info()
    text = format_markdown(summaries, info)
    if out:
        with open(out, "w", encoding="utf-8", newline="\n") as handle:
            handle.write(text + "\n")
    if csv_path:
        write_runs_csv(summaries, csv_path, info)
    return text, summaries


def main(argv=None):
    parser = argparse.ArgumentParser(prog="seqqc.benchmark", description="Run time and peak memory of seqqc on FASTQ files.")
    parser.add_argument("files", nargs="*", help="FASTQ files to benchmark (use files of different sizes)")
    parser.add_argument("--reads", type=int, nargs="+", default=[], metavar="N",
                        help="also benchmark synthetic files with N reads each")
    parser.add_argument("--offset", type=int, choices=(33, 64), default=33)
    parser.add_argument("--repeat", type=int, default=3, metavar="N", help="runs of every file (default: 3)")
    parser.add_argument("--out", metavar="FILE", help="write the report (Markdown) to this file")
    parser.add_argument("--csv", metavar="FILE", help="write every run to this CSV file")
    parser.add_argument("--worker", metavar="FILE", help=argparse.SUPPRESS)
    parser.add_argument("--trace", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args(argv)
    if args.worker:
        print(json.dumps(run_worker(args.worker, args.offset, args.trace)))
        return 0
    if not args.files and not args.reads:
        parser.error("give at least one FASTQ file or --reads N")
    try:
        text, _ = run_benchmark(args.files, args.reads, args.offset, args.out, args.repeat, args.csv)
    except (OSError, RuntimeError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
