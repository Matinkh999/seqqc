"""Per-read mean Phred score and the Q20/Q30 percentages of the whole file."""

import math

from ..fastq_stats import QualityAccumulator
from .base import BaseMetric, register_metric


@register_metric
class ReadQuality(BaseMetric):
    name = "read_quality"

    def __init__(self, offset=33):
        super().__init__(offset)
        self.acc = QualityAccumulator(offset)
        self.last_mean = 0.0  # mean Phred score of the read that was added last
        self.mean_hist = {}   # whole part of a read's mean Phred score -> number of reads (FastQC's rule)

    def update(self, record):
        self.last_mean = self.acc.add(record.qual)
        if record.qual:
            score = math.floor(self.last_mean + 1e-9)
            self.mean_hist[score] = self.mean_hist.get(score, 0) + 1

    def tables(self):
        rows = [[score, self.mean_hist[score]] for score in sorted(self.mean_hist)]
        return {"per_read_quality": (["mean_quality", "reads"], rows)}

    def result(self):
        a = self.acc
        return {
            "reads": a.reads,
            "bases": a.bases,
            "min_length": a.min_length,
            "mean_length": a.mean_length,
            "max_length": a.max_length,
            "mean_phred": a.mean_phred,
            "mean_read_phred": a.mean_read_phred,
            "min_read_phred": a.min_read_mean,
            "max_read_phred": a.max_read_mean,
            "q20_percent": a.q20_percent,
            "q30_percent": a.q30_percent,
        }
