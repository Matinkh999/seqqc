"""GC content of a FASTQ file and the distribution of GC% over the reads.

Two numbers, two denominators (as in FastQC):

* gc_percent (whole file)  = (G + C) / (A + C + G + T) x 100      - N is ignored
* GC% of one read          = (G + C) / read length x 100          - N counts as "not GC"

The GC% of a read is rounded to a whole number (0.5 rounds up) and the number of
reads at each whole percentage 0..100 is kept: 101 counters, whatever the file size.

FastQC draws its "Per sequence GC content" curve in a different way: it counts the
G and C of the first bases of each read (reads longer than 100 are cut to a multiple of
100, reads longer than 1000 to a multiple of 1000) and spreads every read over a few
neighbouring percentages with a small model. To be able to compare with that curve,
this metric also keeps a table {(cut length, GC count): reads} (a few hundred entries
at most) and fastqc_gc_distribution() applies FastQC's model to it.
"""

import math

from .base import BaseMetric, register_metric


def fastqc_truncate_length(length):
    """The read length FastQC uses for its GC curve."""
    if length > 1000:
        return length - length % 1000
    if length > 100:
        return length - length % 100
    return length


def _round_half_up(x):
    """Round a non-negative number, 0.5 up (the rounding FastQC uses)."""
    whole = math.floor(x)
    return int(whole) + (1 if x - whole >= 0.5 else 0)


_MODELS = {}


def _gc_model(read_length):
    """FastQC's GC model for reads of one length.

    Returns, for every possible GC count, the list of (percentage, weight) pairs that
    a read with that GC count adds to the curve.
    """
    if read_length not in _MODELS:
        ranges, claims = [], [0] * 101
        for gc in range(read_length + 1):
            low = 0.0 if gc == 0 else gc - 0.5
            high = min(gc + 0.5, float(read_length))
            low_percent = _round_half_up(low * 100.0 / read_length)
            high_percent = _round_half_up(high * 100.0 / read_length)
            ranges.append((low_percent, high_percent))
            for percent in range(low_percent, high_percent + 1):
                claims[percent] += 1
        _MODELS[read_length] = [
            [(percent, 1.0 / claims[percent]) for percent in range(low, high + 1)]
            for low, high in ranges
        ]
    return _MODELS[read_length]


def fastqc_gc_distribution(length_gc):
    """101 numbers: FastQC's 'Per sequence GC content' for a table {(cut length, GC count): reads}."""
    curve = [0.0] * 101
    for (length, gc), reads in length_gc.items():
        for percent, weight in _gc_model(length)[gc]:
            curve[percent] += weight * reads
    return curve


@register_metric
class GCContent(BaseMetric):
    name = "gc_content"

    def __init__(self, offset=33):
        super().__init__(offset)
        self.gc = 0            # G + C in the whole file
        self.acgt = 0          # A + C + G + T in the whole file
        self.hist = [0] * 101  # hist[p] = reads whose GC% rounds to p
        self.empty_reads = 0   # reads without any base (no GC% can be given)
        self.length_gc = {}    # (cut length, GC count of the cut read) -> reads, for FastQC's curve

    def update(self, record):
        seq = record.seq.upper()
        gc = seq.count("G") + seq.count("C")
        self.gc += gc
        self.acgt += gc + seq.count("A") + seq.count("T")
        n = len(seq)
        if n:
            self.hist[(200 * gc + n) // (2 * n)] += 1  # 100 * gc / n, rounded half up
            cut = fastqc_truncate_length(n)
            cut_gc = gc if cut == n else seq[:cut].count("G") + seq[:cut].count("C")
            key = (cut, cut_gc)
            self.length_gc[key] = self.length_gc.get(key, 0) + 1
        else:
            self.empty_reads += 1

    def result(self):
        reads = sum(self.hist)
        mean = sum(p * c for p, c in enumerate(self.hist)) / reads if reads else 0.0
        variance = sum(c * (p - mean) ** 2 for p, c in enumerate(self.hist)) / reads if reads else 0.0
        return {
            "gc_percent": 100 * self.gc / self.acgt if self.acgt else 0.0,
            "read_gc_mean": mean,
            "read_gc_sd": variance ** 0.5,
            "empty_reads": self.empty_reads,
        }

    def tables(self):
        return {"gc_distribution": (["gc_percent", "reads"], [[p, c] for p, c in enumerate(self.hist)])}
