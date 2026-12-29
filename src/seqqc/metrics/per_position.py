"""Per-position metrics: quality statistics and nucleotide distribution.

Both keep one small row of counters per read POSITION (not per read), so memory
use depends on the longest read and not on the number of reads.

Reads of different lengths are supported: position i only counts the reads that
are at least i bases long (the "reads" column says how many that are).
Positions are numbered from 1.
"""

import math

from .base import BaseMetric, register_metric

_ASCII = 128                    # one counter per ASCII code in the quality histogram of a position
BASES = ("A", "C", "G", "T", "N", "other")   # other = IUPAC ambiguity codes (R, Y, S, ...)
PERCENTILE_KEYS = ("median", "lower_quartile", "upper_quartile", "p10", "p90")


def _base_table():
    table = bytearray([5]) * 256          # everything that is not A, C, G, T or N is "other"
    for index, letter in enumerate("ACGTN"):
        table[ord(letter)] = index
        table[ord(letter.lower())] = index
    return bytes(table)


_BASE_TABLE = _base_table()


def quality_percentile(counts, p, total=None):
    """Percentile p (0-100) of a histogram, the way FastQC does it.

    counts[code] = number of bases whose quality character has this ASCII code.
    The answer is the smallest code whose cumulative count reaches
    floor(total * p / 100) (at least 1). This equals sorted_values[target - 1]
    for the sorted list of all values. Returns None for an empty histogram.
    """
    if total is None:
        total = sum(counts)
    target = max(1, total * p // 100)
    running = 0
    for code, n in enumerate(counts):
        running += n
        if running >= target:
            return code
    return None


def quality_summary(counts, offset=33):
    """Mean, median, quartiles, 10th and 90th percentile (as Phred scores) of one histogram."""
    total = sum(counts)
    if not total:
        return None
    return {
        "reads": total,
        "mean": sum(code * n for code, n in enumerate(counts)) / total - offset,
        "median": quality_percentile(counts, 50, total) - offset,
        "lower_quartile": quality_percentile(counts, 25, total) - offset,
        "upper_quartile": quality_percentile(counts, 75, total) - offset,
        "p10": quality_percentile(counts, 10, total) - offset,
        "p90": quality_percentile(counts, 90, total) - offset,
    }


@register_metric
class PerPositionQuality(BaseMetric):
    name = "per_position_quality"

    def __init__(self, offset=33):
        super().__init__(offset)
        self._hist = []  # _hist[i][ascii_code] = bases at position i+1 with that quality character

    def update(self, record):
        hist = self._hist
        qual = record.qual
        missing = len(qual) - len(hist)
        if missing > 0:                       # a longer read than ever seen: add positions
            hist.extend([0] * _ASCII for _ in range(missing))
        for counts, code in zip(hist, qual.encode("ascii")):
            counts[code] += 1

    @property
    def positions(self):
        return len(self._hist)

    def counts_for(self, start, end=None):
        """Histogram of positions start..end (1-based, both included), added together."""
        end = start if end is None else end
        columns = self._hist[start - 1:end]
        return [sum(c) for c in zip(*columns)] if columns else [0] * _ASCII

    def stats(self, start, end=None):
        """quality_summary of positions start..end (None if no read reaches them)."""
        return quality_summary(self.counts_for(start, end), self.offset)

    def fastqc_stats(self, start, end=None):
        """The numbers FastQC reports for positions start..end (1-based, both included).

        FastQC does not pool the histograms of a group of positions, it averages per-position values:

        * mean: the average of the means of the positions that have at least one base;
        * median, quartiles, 10th and 90th percentile: the average of the per-position values over
          the positions that have MORE THAN 100 bases; NaN when there is no such position.

        For a single position this is the value of that position (NaN for the percentiles if
        the position has 100 bases or fewer).
        """
        end = start if end is None else end
        means, percentiles = [], {key: [] for key in PERCENTILE_KEYS}
        for position in range(start, min(end, len(self._hist)) + 1):
            s = quality_summary(self._hist[position - 1], self.offset)
            if s is None:
                continue
            means.append(s["mean"])
            if s["reads"] > 100:
                for key in PERCENTILE_KEYS:
                    percentiles[key].append(s[key])
        result = {"mean": sum(means) / len(means) if means else math.nan}
        for key, values in percentiles.items():
            result[key] = sum(values) / len(values) if values else math.nan
        return result

    def result(self):
        return {"positions": len(self._hist)}

    def tables(self):
        header = ["position", "reads", "mean", "median", "lower_quartile", "upper_quartile", "p10", "p90"]
        rows = []
        for position in range(1, len(self._hist) + 1):
            s = quality_summary(self._hist[position - 1], self.offset)
            rows.append([position, s["reads"], f"{s['mean']:.4f}", s["median"], s["lower_quartile"],
                         s["upper_quartile"], s["p10"], s["p90"]])
        return {"per_position_quality": (header, rows)}


@register_metric
class PerPositionBases(BaseMetric):
    name = "per_position_bases"

    def __init__(self, offset=33):
        super().__init__(offset)
        self._counts = []  # _counts[i] = [A, C, G, T, N, other] at position i+1

    def update(self, record):
        counts = self._counts
        codes = record.seq.encode("ascii").translate(_BASE_TABLE)
        missing = len(codes) - len(counts)
        if missing > 0:
            counts.extend([0] * len(BASES) for _ in range(missing))
        for column, code in zip(counts, codes):
            column[code] += 1

    @property
    def positions(self):
        return len(self._counts)

    def counts_for(self, start, end=None):
        """[A, C, G, T, N, other] counts of positions start..end (1-based, both included), added together."""
        end = start if end is None else end
        columns = self._counts[start - 1:end]
        return [sum(c) for c in zip(*columns)] if columns else [0] * len(BASES)

    def result(self):
        n_bases = sum(column[4] for column in self._counts)
        other = sum(column[5] for column in self._counts)
        all_bases = sum(sum(column) for column in self._counts)
        return {"n_bases": n_bases, "n_percent": 100 * n_bases / all_bases if all_bases else 0.0,
                "ambiguous_bases": other, "ambiguous_percent": 100 * other / all_bases if all_bases else 0.0}

    def tables(self):
        header = ["position", "reads"] + list(BASES) + [f"{b}_percent" for b in BASES]
        rows = []
        for position, column in enumerate(self._counts, start=1):
            total = sum(column)
            rows.append([position, total] + column + [f"{100 * n / total:.4f}" for n in column])
        return {"per_position_bases": (header, rows)}
