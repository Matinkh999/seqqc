"""Run the metrics over a FASTQ file in ONE streaming pass, and write the CSV tables.

The file is read read-by-read; every read is handed to every metric and then
forgotten, so memory use does not depend on the size of the file.
"""

import csv
import os

from . import metrics as _builtin_metrics  # noqa: F401  (importing it registers the built-in metrics)
from .io import read_fastq
from .metrics.base import get_registered_metrics

DEFAULT_FASTQ_METRICS = (
    "read_quality",
    "read_lengths",
    "gc_content",
    "per_position_quality",
    "per_position_bases",
)


def make_metrics(names=DEFAULT_FASTQ_METRICS, offset=33):
    """Create metric objects by registry name."""
    registry = get_registered_metrics()
    unknown = [name for name in names if name not in registry]
    if unknown:
        raise ValueError(
            f"unknown metric(s): {', '.join(unknown)}; available: {', '.join(sorted(registry))}"
        )
    return [registry[name](offset) for name in names]


def default_metrics(offset=33):
    return make_metrics(DEFAULT_FASTQ_METRICS, offset)


def run_fastq(path, metrics, offset=33, on_read=None):
    """Read a FASTQ file once and feed every read to every metric.

    on_read(record), if given, is called for each read after the metrics have seen it.
    """
    for record in read_fastq(path, offset):
        for metric in metrics:
            metric.update(record)
        if on_read is not None:
            on_read(record)
    return metrics


def format_value(value):
    if value is None:
        return ""
    if isinstance(value, float):
        return f"{value:.4f}"
    return str(value)


def summary_rows(metrics):
    """[metric_name, value] rows from the result() of every metric."""
    rows, seen = [], set()
    for metric in metrics:
        for key, value in metric.result().items():
            label = key if key not in seen else f"{metric.name}.{key}"
            seen.add(key)
            rows.append([label, format_value(value)])
    return rows


def write_tables(metrics, out_dir):
    """Write summary.csv and every table of every metric into out_dir; return the file names."""
    os.makedirs(out_dir, exist_ok=True)
    tables = {"summary": (["metric", "value"], summary_rows(metrics))}
    for metric in metrics:
        tables.update(metric.tables())
    written = []
    for stem, (header, rows) in tables.items():
        with open(os.path.join(out_dir, stem + ".csv"), "w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(header)
            writer.writerows(rows)
        written.append(stem + ".csv")
    return written


def extra_summary_lines(metrics):
    """Lines for the text report that come from the metrics beyond read_quality."""
    by_name = {metric.name: metric for metric in metrics}
    lines = []
    if "gc_content" in by_name:
        r = by_name["gc_content"].result()
        lines.append(f"GC content (bases)  : {r['gc_percent']:.2f} %")
        lines.append(f"GC% per read        : mean {r['read_gc_mean']:.2f} / sd {r['read_gc_sd']:.2f}")
    if "per_position_bases" in by_name:
        r = by_name["per_position_bases"].result()
        lines.append(f"N bases             : {r['n_bases']:,} ({r['n_percent']:.2f} %)")
        if r["ambiguous_bases"]:
            lines.append(f"other IUPAC codes   : {r['ambiguous_bases']:,} ({r['ambiguous_percent']:.2f} %)")
    if "per_position_quality" in by_name:
        lines.append(f"read positions      : {by_name['per_position_quality'].positions}")
    return lines
