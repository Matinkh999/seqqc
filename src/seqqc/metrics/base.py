"""Base class and registry for metrics (the plugin interface).

A metric is a small class that sees every read of a FASTQ file exactly once:

* update(record) - receive one read (a FastqRecord); called once per read
* result()       - return the single summary values as a JSON-serialisable dict
* tables()       - optional: tables for CSV files, {"file_name": (header, rows)}
* plot(ax)       - optional: draw the metric on a matplotlib Axes

The pipeline reads the file once and hands every read to all metrics, so memory
use depends on what the metrics keep (a few counters per read position), not on
the size of the file. Adding a new metric = one new class + the @register_metric
decorator; the core does not change.
"""

from abc import ABC, abstractmethod

_REGISTRY: dict[str, type["BaseMetric"]] = {}


class BaseMetric(ABC):
    #: unique key used on the command line and in the reports
    name: str = ""

    def __init__(self, offset: int = 33):
        self.offset = offset  # Phred offset of the quality characters (33 or 64)

    @abstractmethod
    def update(self, record) -> None:
        """Consume one read (a FastqRecord). Called once per read."""

    @abstractmethod
    def result(self) -> dict:
        """Return the single summary values as a JSON-serialisable dict."""

    def tables(self) -> dict:
        """Optional: tables for CSV files, as {file_name_without_extension: (header, rows)}."""
        return {}

    def plot(self, ax) -> None:
        """Optional: draw the metric on ``ax``. The default draws nothing."""
        return None


def register_metric(cls):
    """Class decorator that adds a metric to the registry."""
    if not cls.name:
        raise ValueError(f"{cls.__name__} must define a non-empty 'name'")
    if cls.name in _REGISTRY:
        raise ValueError(f"metric name already registered: {cls.name}")
    _REGISTRY[cls.name] = cls
    return cls


def get_registered_metrics() -> dict[str, type[BaseMetric]]:
    """Return a copy of the registry (name -> class)."""
    return dict(_REGISTRY)
