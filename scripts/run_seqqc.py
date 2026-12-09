"""Run the main seqqc command line without installing the package:

    python scripts/run_seqqc.py fastq reads.fastq --out-dir results
    python scripts/run_seqqc.py fasta genome.fasta
    python scripts/run_seqqc.py compare reads.fastq reads_fastqc.zip
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from seqqc.cli import main  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(main())
