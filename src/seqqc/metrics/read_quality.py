"""Per-read mean Phred score and the Q20/Q30 percentages of the whole file."""

from ..fastq_stats import QualityAccumulator
from .base import BaseMetric, register_metric


@register_metric
class ReadQuality(BaseMetric):
    name = "read_quality"

    def __init__(self, offset=33):
        super().__init__(offset)
        self.acc = QualityAccumulator(offset)
        self.last_mean = 0.0  # mean Phred score of the read that was added last

    def update(self, record):
        self.last_mean = self.acc.add(record.qual)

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
