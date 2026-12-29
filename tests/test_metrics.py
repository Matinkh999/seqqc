import math
import random
from collections import Counter
from pathlib import Path

import pytest

from seqqc.io import FastqRecord, read_fastq
from seqqc.metrics.base import get_registered_metrics
from seqqc.metrics.gc_content import GCContent, fastqc_gc_distribution, fastqc_truncate_length
from seqqc.metrics.per_position import (
    PerPositionBases,
    PerPositionQuality,
    quality_percentile,
    quality_summary,
)
from seqqc.metrics.read_lengths import ReadLengths
from seqqc.metrics.read_quality import ReadQuality

DATA = Path(__file__).parent / "data"
TINY = DATA / "tiny.fastq"
SAMPLE = DATA / "sample_dna_reads.fastq"


def feed(metric, path):
    for record in read_fastq(path):
        metric.update(record)
    return metric


def rec(seq, qual):
    return FastqRecord("r", seq, qual)


def histogram(values, offset=33):
    counts = [0] * 128
    for value in values:
        counts[value + offset] += 1
    return counts


def naive_percentile(values, p):
    """The same definition, written the plain way: sort the values and take one of them."""
    ordered = sorted(values)
    return ordered[max(1, len(ordered) * p // 100) - 1]


def test_builtin_metrics_are_registered():
    names = set(get_registered_metrics())
    assert {"read_quality", "read_lengths", "gc_content", "per_position_quality", "per_position_bases"} <= names


# ---- percentiles of a histogram ------------------------------------------------------

def test_percentile_of_a_small_histogram():
    counts = histogram([10, 10, 20, 30])
    assert quality_percentile(counts, 50) - 33 == 10
    assert quality_percentile(counts, 75) - 33 == 20
    assert quality_percentile(counts, 25) - 33 == 10
    assert quality_percentile(counts, 90) - 33 == 20


def test_percentile_of_an_empty_histogram_is_none():
    assert quality_percentile([0] * 128, 50) is None
    assert quality_summary([0] * 128) is None


def test_percentile_equals_the_sorted_list_definition():
    rng = random.Random(5)
    for _ in range(200):
        values = [rng.randint(0, 41) for _ in range(rng.randint(1, 60))]
        counts = histogram(values)
        for p in (10, 25, 50, 75, 90):
            assert quality_percentile(counts, p) - 33 == naive_percentile(values, p)


def test_quality_summary_of_position_1_of_the_small_sample_by_hand():
    # position 1 of tests/data/tiny.fastq: the qualities 40, 40, 40, 40 and 31 (the '@' of read5)
    s = quality_summary(histogram([40, 40, 40, 40, 31]))
    assert s["reads"] == 5
    assert s["mean"] == pytest.approx(38.2)
    assert (s["median"], s["lower_quartile"], s["upper_quartile"], s["p10"], s["p90"]) == (40, 31, 40, 31, 40)


# ---- per-position quality ------------------------------------------------------------

def test_per_position_quality_of_the_small_sample_matches_a_plain_calculation():
    metric = feed(PerPositionQuality(), TINY)
    records = list(read_fastq(TINY))
    assert metric.positions == 12
    for i, column in enumerate(zip(*[[ord(c) - 33 for c in r.qual] for r in records]), start=1):
        s = metric.stats(i)
        assert s["reads"] == 5
        assert s["mean"] == pytest.approx(sum(column) / 5)
        assert s["median"] == naive_percentile(column, 50)
        assert s["lower_quartile"] == naive_percentile(column, 25)
        assert s["upper_quartile"] == naive_percentile(column, 75)
        assert s["p10"] == naive_percentile(column, 10)
        assert s["p90"] == naive_percentile(column, 90)


def test_per_position_quality_of_the_course_sample():
    metric = feed(PerPositionQuality(), SAMPLE)       # 10 reads, each read has one quality character
    assert metric.positions == 50
    s = metric.stats(1)
    assert s["mean"] == pytest.approx(35.7)
    assert (s["median"], s["lower_quartile"], s["upper_quartile"], s["p10"], s["p90"]) == (39, 20, 40, 20, 40)


def test_reads_of_different_lengths_count_only_where_they_exist():
    metric = PerPositionQuality()
    for read in (rec("ACGTA", "IIIII"), rec("AC", "55"), rec("ACG", "???")):   # Q40 x5, Q20 x2, Q30 x3
        metric.update(read)
    assert metric.positions == 5
    assert [metric.stats(i)["reads"] for i in range(1, 6)] == [3, 3, 2, 1, 1]
    assert metric.stats(1)["mean"] == pytest.approx(30.0)      # 40, 20, 30
    assert metric.stats(3)["mean"] == pytest.approx(35.0)      # 40, 30
    assert metric.stats(3)["median"] == 30                     # the sorted values are 30, 40
    assert metric.stats(5) == {"reads": 1, "mean": 40.0, "median": 40, "lower_quartile": 40,
                               "upper_quartile": 40, "p10": 40, "p90": 40}


def test_counts_for_adds_positions_together():
    metric = feed(PerPositionQuality(), TINY)
    together = metric.counts_for(1, 3)
    assert sum(together) == 15
    assert together == [a + b + c for a, b, c in zip(metric.counts_for(1), metric.counts_for(2), metric.counts_for(3))]
    assert metric.stats(20) is None          # no read is that long


def test_per_position_quality_table():
    header, rows = feed(PerPositionQuality(), TINY).tables()["per_position_quality"]
    assert header == ["position", "reads", "mean", "median", "lower_quartile", "upper_quartile", "p10", "p90"]
    assert len(rows) == 12
    assert rows[0] == [1, 5, "38.2000", 40, 31, 40, 31, 40]


def test_quality_offset_64():
    metric = PerPositionQuality(offset=64)
    metric.update(rec("ACGT", "hhTT"))          # Q40, Q40, Q20, Q20 with offset 64
    assert metric.stats(1)["mean"] == 40.0
    assert metric.stats(3)["mean"] == 20.0


# ---- nucleotide distribution ---------------------------------------------------------

def test_nucleotide_counts_of_the_small_sample_match_a_plain_count():
    metric = feed(PerPositionBases(), TINY)
    seqs = [r.seq for r in read_fastq(TINY)]
    assert metric.positions == 12
    for i, column in enumerate(zip(*seqs), start=1):
        counts = Counter(column)
        assert metric.counts_for(i) == [counts["A"], counts["C"], counts["G"], counts["T"], counts["N"], 0]


def test_nucleotide_counts_by_hand():
    metric = feed(PerPositionBases(), TINY)
    assert metric.counts_for(1) == [2, 0, 2, 1, 0, 0]     # G, G, A, T, A
    assert metric.counts_for(5) == [2, 1, 1, 0, 1, 0]     # A, G, N, C, A


def test_lower_case_n_and_iupac_codes():
    metric = PerPositionBases()
    metric.update(rec("acgtnR", "IIIIII"))             # R is an IUPAC code: "other", not N
    columns = [metric.counts_for(i) for i in range(1, 7)]
    assert columns == [[1, 0, 0, 0, 0, 0], [0, 1, 0, 0, 0, 0], [0, 0, 1, 0, 0, 0],
                       [0, 0, 0, 1, 0, 0], [0, 0, 0, 0, 1, 0], [0, 0, 0, 0, 0, 1]]


def test_iupac_codes_are_counted_apart_from_n():
    metric = PerPositionBases()
    metric.update(rec("RYSWKMBDHVN", "I" * 11))
    result = metric.result()
    assert (result["n_bases"], result["ambiguous_bases"]) == (1, 10)
    gc = GCContent()
    gc.update(rec("GCRYSWKMBDHVN", "I" * 13))          # S (= G or C) is not counted as G or C, as in FastQC
    assert gc.result()["gc_percent"] == pytest.approx(100.0)   # only G and C are unambiguous here
    assert gc.hist[15] == 1                            # 2 of 13 bases


def test_per_read_quality_uses_the_whole_part_of_the_mean_as_fastqc_does():
    metric = ReadQuality()
    metric.update(rec("AAAA", "IIIH"))                 # mean 39.75 -> 39
    metric.update(rec("AA", "II"))                     # mean 40.00 -> 40
    metric.update(rec("", ""))                         # no quality, not counted
    assert metric.mean_hist == {39: 1, 40: 1}
    assert metric.tables()["per_read_quality"] == (["mean_quality", "reads"], [[39, 1], [40, 1]])


def test_nucleotide_reads_of_different_lengths():
    metric = PerPositionBases()
    for read in (rec("AAAA", "IIII"), rec("CC", "II")):
        metric.update(read)
    assert [sum(metric.counts_for(i)) for i in range(1, 5)] == [2, 2, 1, 1]


def test_nucleotide_table_percentages_add_up_to_100():
    header, rows = feed(PerPositionBases(), TINY).tables()["per_position_bases"]
    assert header[:8] == ["position", "reads", "A", "C", "G", "T", "N", "other"]
    assert header[8:] == ["A_percent", "C_percent", "G_percent", "T_percent", "N_percent", "other_percent"]
    for row in rows:
        assert sum(float(x) for x in row[8:14]) == pytest.approx(100.0, abs=1e-3)


def test_nucleotide_summary_counts_n_bases():
    result = feed(PerPositionBases(), TINY).result()
    assert result["n_bases"] == 2
    assert result["n_percent"] == pytest.approx(100 * 2 / 60)


# ---- GC content ----------------------------------------------------------------------

def test_gc_content_of_the_small_sample_by_hand():
    metric = feed(GCContent(), TINY)
    result = metric.result()
    assert result["gc_percent"] == pytest.approx(100 * 27 / 58)     # 27 G/C among 58 A/C/G/T
    # GC% of the five reads: 25, 67, 42 (N counts as "not GC"), 42, 50
    assert (metric.hist[25], metric.hist[42], metric.hist[50], metric.hist[67]) == (1, 2, 1, 1)
    assert sum(metric.hist) == 5
    assert result["read_gc_mean"] == pytest.approx(45.2)
    assert result["read_gc_sd"] == pytest.approx(185.36 ** 0.5)


def test_gc_percent_of_a_read_is_rounded_half_up():
    metric = GCContent()
    metric.update(rec("GAAAAAAA", "IIIIIIII"))      # 1 of 8 = 12.5 %  -> 13
    metric.update(rec("GGGAAAAA", "IIIIIIII"))      # 3 of 8 = 37.5 %  -> 38
    assert metric.hist[13] == 1
    assert metric.hist[38] == 1


def test_gc_extremes_and_empty_reads():
    metric = GCContent()
    metric.update(rec("GGCC", "IIII"))      # 100 %
    metric.update(rec("ATAT", "IIII"))      # 0 %
    metric.update(rec("", ""))              # an empty read has no GC%
    assert (metric.hist[100], metric.hist[0], metric.empty_reads) == (1, 1, 1)
    assert metric.result()["gc_percent"] == pytest.approx(50.0)


def test_gc_reads_of_different_lengths():
    metric = GCContent()
    metric.update(rec("GC", "II"))              # 100 %
    metric.update(rec("GCAATT", "IIIIII"))      # 33 %
    metric.update(rec("A", "I"))                # 0 %
    assert (metric.hist[100], metric.hist[33], metric.hist[0]) == (1, 1, 1)


def test_gc_distribution_table_has_101_rows():
    header, rows = feed(GCContent(), TINY).tables()["gc_distribution"]
    assert header == ["gc_percent", "reads"]
    assert len(rows) == 101
    assert rows[25] == [25, 1]


# ---- read lengths and read quality ---------------------------------------------------

def test_read_length_distribution():
    metric = ReadLengths()
    for n in (3, 5, 3, 4, 3):
        metric.update(rec("A" * n, "I" * n))
    header, rows = metric.tables()["read_lengths"]
    assert header == ["length", "reads"]
    assert rows == [[3, 3], [4, 1], [5, 1]]
    assert metric.result() == {"distinct_lengths": 3}


def test_read_quality_metric_wraps_the_accumulator():
    metric = feed(ReadQuality(), SAMPLE)
    result = metric.result()
    assert (result["reads"], result["bases"]) == (10, 500)
    assert result["mean_phred"] == pytest.approx(35.7)
    assert (result["q20_percent"], result["q30_percent"]) == (100.0, 80.0)
    assert metric.last_mean == 39.0           # the last read of the sample is made of 'H' (Q39)


# ---- FastQC's rule for a group of positions ------------------------------------------------


def test_group_mean_is_the_average_of_the_position_means_not_the_pooled_mean():
    metric = PerPositionQuality()
    for _ in range(150):
        metric.update(rec("AC", "II"))       # Q40, Q40
    for _ in range(150):
        metric.update(rec("A", "5"))         # Q20
    assert metric.stats(1)["mean"] == pytest.approx(30.0)          # 150 x 40 and 150 x 20
    assert metric.stats(2)["mean"] == pytest.approx(40.0)
    assert metric.fastqc_stats(1, 2)["mean"] == pytest.approx(35.0)  # the average of 30 and 40
    assert metric.stats(1, 2)["mean"] == pytest.approx(100 / 3)      # the pooled mean is different


def test_percentiles_exist_only_for_positions_with_more_than_100_bases():
    metric = PerPositionQuality()
    for _ in range(100):
        metric.update(rec("A", "I"))
    assert math.isnan(metric.fastqc_stats(1)["median"])            # exactly 100 bases: FastQC gives NaN
    assert metric.fastqc_stats(1)["mean"] == pytest.approx(40.0)
    metric.update(rec("A", "I"))
    assert metric.fastqc_stats(1)["median"] == 40.0                # 101 bases


def test_a_group_averages_the_percentiles_of_the_positions_that_count():
    metric = PerPositionQuality()
    for _ in range(170):
        metric.update(rec("AAA", "III"))     # Q40 at positions 1 to 3
    for _ in range(30):
        metric.update(rec("AAAA", "5555"))   # Q20 at positions 1 to 4
    # position 3: 200 bases (170 x Q40, 30 x Q20): mean 37, the 100th smallest value is 40 -> median 40
    # position 4: only 30 bases (all Q20): mean 20, FastQC gives no percentiles
    stats = metric.fastqc_stats(3, 4)
    assert stats["mean"] == pytest.approx((37.0 + 20.0) / 2)       # average of the two position means
    assert stats["median"] == pytest.approx(40.0)                  # only position 3 has more than 100 bases
    assert math.isnan(metric.fastqc_stats(4)["median"])


def test_a_range_past_the_longest_read_is_empty():
    metric = feed(PerPositionQuality(), TINY)
    assert math.isnan(metric.fastqc_stats(20, 25)["mean"])


# ---- FastQC's GC model ----------------------------------------------------------------------

def test_the_length_used_for_the_gc_curve():
    assert [fastqc_truncate_length(n) for n in (50, 100, 101, 150, 250, 1000, 1001, 2500)] == [50, 100, 100, 100, 200, 1000, 1000, 2000]


def test_gc_model_for_reads_of_100_bases_spreads_a_read_over_two_percentages():
    curve = fastqc_gc_distribution({(100, 50): 1})
    assert {i: v for i, v in enumerate(curve) if v} == {50: 0.5, 51: 0.5}


def test_gc_model_for_reads_of_50_bases_spreads_a_read_over_three_percentages():
    curve = fastqc_gc_distribution({(50, 10): 1})
    assert {i: v for i, v in enumerate(curve) if v} == {19: 0.5, 20: 1.0, 21: 0.5}


def test_gc_model_weight_of_one_read_of_100_bases():
    for gc in (1, 37, 50, 99):
        assert sum(fastqc_gc_distribution({(100, gc): 1})) == pytest.approx(1.0)
    # the two ends of FastQC's model are different: 0 G/C gets 1.5, 100 G/C gets 0.5
    assert sum(fastqc_gc_distribution({(100, 0): 1})) == pytest.approx(1.5)
    assert sum(fastqc_gc_distribution({(100, 100): 1})) == pytest.approx(0.5)


def test_gc_model_scales_with_the_number_of_reads():
    one = fastqc_gc_distribution({(100, 40): 1})
    many = fastqc_gc_distribution({(100, 40): 7})
    assert many == pytest.approx([7 * x for x in one])


def test_gc_metric_keeps_the_cut_length_and_the_gc_of_the_cut_read():
    metric = GCContent()
    metric.update(rec("GC" * 25, "I" * 50))                       # 50 bases, all of them G or C
    metric.update(rec("A" * 100 + "G" * 50, "I" * 150))           # 150 bases: only the first 100 count for FastQC
    metric.update(rec("A" * 60, "I" * 60))
    assert metric.length_gc == {(50, 50): 1, (100, 0): 1, (60, 0): 1}
    assert metric.hist[100] == 1 and metric.hist[33] == 1 and metric.hist[0] == 1   # the plain GC% uses the whole read
