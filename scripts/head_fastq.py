"""Copy the first N reads of a (big, maybe .gz) FASTQ file into a small file:

    python scripts/head_fastq.py SRR2584863_1.fastq.gz sub100k.fastq 100000
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from seqqc.tools import head_fastq  # noqa: E402

if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit("usage: python scripts/head_fastq.py INPUT OUTPUT NUMBER_OF_READS")
    copied = head_fastq(sys.argv[1], sys.argv[2], int(sys.argv[3]))
    print(f"{copied:,} reads written to {sys.argv[2]}")
