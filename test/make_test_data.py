"""
Write a small synthetic dataset for tests, in the formats the web app reads:
  <out>/1000Genomes_all.tsv.gz(.tbi)                  chrom, position, one column per sample
  <out>/annotation/gencode_sorted.gff3.gz(.tbi)        genes and transcripts with gene_name
Usage: python test/make_test_data.py <out>
"""

import os
import sys

import numpy as np
import pysam

SAMPLES = [f"HG{i:05d}" for i in range(1, 13)]
# a region on chr20 around GNAS (the app's default region) and one on chr1
REGIONS = [("chr1", 100_000, 140_000), ("chr20", 58_830_000, 58_920_000)]
GENES = [
    ("chr1", 105_000, 120_000, "+", "TESTGENE1"),
    ("chr20", 58_839_718, 58_911_192, "+", "GNAS"),
]


def write_table(path):
    rng = np.random.default_rng(1)
    raw = path[: -len(".gz")]
    with open(raw, "w") as f:
        f.write("\t".join(["chrom", "position"] + SAMPLES) + "\n")
        for chrom, start, end in REGIONS:
            for position in range(start, end, 50):
                values = rng.random(len(SAMPLES))
                # some missing values, as in the real data
                cells = ["" if rng.random() < 0.02 else f"{v:.3f}" for v in values]
                f.write("\t".join([chrom, f"{position}.0"] + cells) + "\n")
    pysam.tabix_index(raw, seq_col=0, start_col=1, end_col=1, line_skip=1, force=True)


def write_gff(path):
    raw = path[: -len(".gz")]
    with open(raw, "w") as f:
        f.write("##gff-version 3\n")
        for i, (chrom, start, end, strand, name) in enumerate(GENES):
            gene_id = f"ENSG{i:011d}"
            f.write(
                f"{chrom}\ttest\tgene\t{start}\t{end}\t.\t{strand}\t.\t"
                f"ID={gene_id};gene_id={gene_id};gene_name={name}\n"
            )
            f.write(
                f"{chrom}\ttest\ttranscript\t{start}\t{end}\t.\t{strand}\t.\t"
                f"ID=ENST{i:011d};Parent={gene_id};gene_name={name};transcript_id=ENST{i:011d};transcript_name={name}-201\n"
            )
            for exon_start in range(start, end - 500, 4000):
                f.write(
                    f"{chrom}\ttest\texon\t{exon_start}\t{exon_start + 500}\t.\t{strand}\t.\t"
                    f"Parent=ENST{i:011d};gene_name={name};transcript_id=ENST{i:011d};transcript_name={name}-201\n"
                )
    pysam.tabix_index(raw, preset="gff", force=True)


def main(out):
    os.makedirs(os.path.join(out, "annotation"), exist_ok=True)
    write_table(os.path.join(out, "1000Genomes_all.tsv.gz"))
    write_gff(os.path.join(out, "annotation", "gencode_sorted.gff3.gz"))


if __name__ == "__main__":
    main(sys.argv[1])
