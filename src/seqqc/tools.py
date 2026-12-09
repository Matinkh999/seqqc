"""Small helpers around FASTQ files."""

import gzip

from .io import open_text


def head_fastq(src, dst, reads):
    """Copy the first `reads` reads of a FASTQ file (.gz is fine) to dst; return how many were copied.

    Useful to cut a small test file from a big one. dst may end in .gz. The file is
    copied line by line, so memory use does not depend on the size of the file.
    """
    out = gzip.open(dst, "wt", encoding="utf-8", newline="\n") if str(dst).endswith(".gz") \
        else open(dst, "w", encoding="utf-8", newline="\n")
    copied = 0
    with open_text(src) as source, out:
        while copied < reads:
            lines = [source.readline() for _ in range(4)]
            if not all(lines):          # end of file, or a record that is cut off
                break
            out.writelines(lines)
            copied += 1
    return copied
