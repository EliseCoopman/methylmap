import io
import gzip

import pandas as pd
import pysam


def fetch_table(path, window, names=None):
    """
    The lines of a bgzipped, tabix-indexed table overlapping window (a Region), as a
    DataFrame. Reads in-process with pysam, so no tabix binary is needed, and errors are
    exceptions rather than an exit of the process (which would stop a web app worker).
    names: the column names; by default the first line (header) of the file.
    A chromosome that is not in the index gives an empty table, as with the tabix tool.
    """
    if names is None:
        with gzip.open(path, "rt") as f:
            names = f.readline().rstrip("\n").split("\t")
    with pysam.TabixFile(path) as tbx:
        if str(window.chromosome) not in tbx.contigs:
            lines = []
        else:
            # tabix regions are 1-based and inclusive, pysam's are 0-based and half-open
            lines = list(
                tbx.fetch(str(window.chromosome), max(0, window.begin - 1), window.end)
            )
    return pd.read_csv(
        io.StringIO("\n".join(lines)), sep="\t", header=None, names=names
    ) if lines else pd.DataFrame(columns=names)
