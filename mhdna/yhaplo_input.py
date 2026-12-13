"""Convert the Y-chromosome calls of a MyHeritage CSV into yhaplo input.

yhaplo (https://github.com/23andMe/yhaplo) assigns a Y haplogroup (paternal line)
from GRCh37 Y genotypes using the ISOGG tree. MyHeritage does not report a
Y haplogroup for autosomal-only tests, but the raw file contains ~3,500 Y SNPs.

    python -m mhdna.yhaplo_input MyHeritage_raw_dna_data.csv out/sample.genos.txt
    pip install yhaplo
    yhaplo -i out/sample.genos.txt -o out/yhaplo -hp -ds -as

The Y chromosome is hemizygous (one copy), so only homozygous SNV calls are kept.
Heterozygous Y calls are genotyping errors; they, no-calls and indels are written
as '.' (unobserved). Women have no Y chromosome: the tool exits with a message.

Output format: yhaplo "sample-major text": a header row (ID + positions) and one
row per sample with one base per position.
"""
from __future__ import annotations

import argparse
import collections

from .reader import read_calls


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv")
    ap.add_argument("out", help="output .genos.txt path")
    ap.add_argument("--id", default="sample", help="sample ID written to the file (default: sample)")
    a = ap.parse_args()

    pos, gts = [], []
    n = collections.Counter()
    for c in read_calls(a.csv):
        if c.chrom != "Y":
            continue
        if c.is_snv and not c.is_het:
            gts.append(c.gt[0])
            n["used"] += 1
        else:
            gts.append(".")
            n["het_error" if c.is_snv else "nocall_or_indel"] += 1
        pos.append(str(c.pos))

    if n["used"] < 100:
        raise SystemExit(f"Only {n['used']} usable Y calls: this looks like a female sample (no Y chromosome).")
    with open(a.out, "w") as o:
        o.write("\t".join(["ID"] + pos) + "\n")
        o.write("\t".join([a.id] + gts) + "\n")
    print(f"wrote {a.out}: {dict(n)}")


if __name__ == "__main__":
    main()
