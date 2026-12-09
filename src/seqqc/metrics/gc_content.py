"""GC content of a FASTQ file and the distribution of GC% over the reads.

Two numbers, two denominators (as in FastQC):

* gc_percent (whole file)  = (G + C) / (A + C + G + T) x 100      - N is ignored
* GC% of one read          = (G + C) / read length x 100          - N counts as "not GC"

The GC% of a read is rounded to a whole number (0.5 rounds up) and the number of
reads at each whole percentage 0..100 is kept: 101 counters, whatever the file size.
"""

from .base import BaseMetric, register_metric


@register_metric
class GCContent(BaseMetric):
    name = "gc_content"

    def __init__(self, offset=33):
        super().__init__(offset)
        self.gc = 0            # G + C in the whole file
        self.acgt = 0          # A + C + G + T in the whole file
        self.hist = [0] * 101  # hist[p] = reads whose GC% rounds to p
        self.empty_reads = 0   # reads without any base (no GC% can be given)

    def update(self, record):
        seq = record.seq.upper()
        gc = seq.count("G") + seq.count("C")
        self.gc += gc
        self.acgt += gc + seq.count("A") + seq.count("T")
        n = len(seq)
        if n:
            self.hist[(200 * gc + n) // (2 * n)] += 1  # 100 * gc / n, rounded half up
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
