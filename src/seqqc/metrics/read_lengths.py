"""Distribution of read lengths (reads of different lengths are fine)."""

from .base import BaseMetric, register_metric


@register_metric
class ReadLengths(BaseMetric):
    name = "read_lengths"

    def __init__(self, offset=33):
        super().__init__(offset)
        self._counts = {}  # length -> number of reads (one entry per distinct length)

    def update(self, record):
        n = len(record.seq)
        self._counts[n] = self._counts.get(n, 0) + 1

    @property
    def counts(self):
        """{read length: number of reads}."""
        return self._counts

    def result(self):
        return {"distinct_lengths": len(self._counts)}

    def tables(self):
        return {"read_lengths": (["length", "reads"], [[n, c] for n, c in sorted(self._counts.items())])}
