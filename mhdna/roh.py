"""Runs of homozygosity (ROH): long stretches where both copies are identical.

Long ROH are the footprint of parents who share recent ancestors. A child of
first cousins carries on average about 1/16 of the genome (~180 Mb) in ROH;
children of unrelated parents usually have only a few short segments.

The sliding-window algorithm follows the logic of PLINK's --homozyg:
windows of 50 SNPs with at most 1 heterozygous and 5 missing calls; a SNP is in
ROH if at least 5 % of the windows covering it are homozygous. A segment must
be >= 1000 kb, >= 100 SNPs, with gaps <= 1000 kb and density <= 50 kb/SNP.
Autosomes only.

    python -m mhdna.roh MyHeritage_raw_dna_data.csv [--tsv segments.tsv]

Caveat: a genotyping array sees ~0.02 % of the genome and its SNP density is
uneven, so short segments (< 1.5 Mb) are noisy. Compare totals, not single segments.
"""
from __future__ import annotations

import argparse
import collections

import numpy as np

from .reader import read_calls

AUTOSOMAL_MB_GRCH37 = 2881  # approximate autosomal length, used for F_ROH

# Rough expected total ROH for offspring of related parents (sum = F x genome length).
EXPECTED = [("second cousins", 1 / 64), ("first cousins", 1 / 16), ("uncle-niece / double first cousins", 1 / 8)]


def find_segments(path: str, window=50, max_het=1, max_missing=5, hit=0.05,
                  min_kb=1000, min_snps=100, max_gap_kb=1000, max_density=50):
    per = collections.defaultdict(list)
    for c in read_calls(path):
        if c.chrom.isdigit():
            state = 2 if c.missing else (1 if c.is_het else 0)
            per[int(c.chrom)].append((c.pos, state))

    segments = []
    for chrom in sorted(per):
        a = sorted(per[chrom])
        pos = np.array([x[0] for x in a])
        st = np.array([x[1] for x in a])
        n = len(pos)
        if n < window:
            continue
        ch = np.concatenate([[0], np.cumsum(st == 1)])
        cm = np.concatenate([[0], np.cumsum(st == 2)])
        starts = np.arange(n - window + 1)
        homozygous_window = ((ch[starts + window] - ch[starts] <= max_het) &
                             (cm[starts + window] - cm[starts] <= max_missing)).astype(int)
        cw = np.concatenate([[0], np.cumsum(homozygous_window)])
        idx = np.arange(n)
        lo = np.clip(idx - window + 1, 0, len(starts))
        hi = np.clip(idx + 1, 0, len(starts))
        in_roh = (cw[hi] - cw[lo]) / np.maximum(hi - lo, 1) >= hit

        i = 0
        while i < n:
            if not in_roh[i]:
                i += 1
                continue
            j = i
            while j + 1 < n and in_roh[j + 1] and pos[j + 1] - pos[j] <= max_gap_kb * 1000:
                j += 1
            kb = (pos[j] - pos[i]) / 1000
            snps = j - i + 1
            if kb >= min_kb and snps >= min_snps and kb / snps <= max_density:
                segments.append((chrom, int(pos[i]), int(pos[j]), kb, snps))
            i = j + 1
    return segments


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv")
    ap.add_argument("--tsv", help="write all segments to this TSV file")
    a = ap.parse_args()
    segs = find_segments(a.csv)

    if a.tsv:
        with open(a.tsv, "w") as o:
            o.write("chrom\tstart\tend\tlength_mb\tsnps\n")
            for s in segs:
                o.write(f"{s[0]}\t{s[1]}\t{s[2]}\t{s[3] / 1000:.3f}\t{s[4]}\n")

    long = sorted((s for s in segs if s[3] >= 4000), key=lambda s: -s[3])
    print(f"{'chr':>3} {'start':>11} {'end':>11} {'Mb':>6} {'SNPs':>5}   (segments >= 4 Mb)")
    for s in long:
        print(f"{s[0]:>3} {s[1]:>11} {s[2]:>11} {s[3] / 1000:>6.1f} {s[4]:>5}")
    if not long:
        print("  none")
    print()
    for t in (1000, 1500, 4000, 8000):
        tot = sum(s[3] for s in segs if s[3] >= t) / 1000
        k = sum(1 for s in segs if s[3] >= t)
        print(f">= {t / 1000:>3.1f} Mb: {k:3d} segments, total {tot:7.1f} Mb, F_ROH = {tot / AUTOSOMAL_MB_GRCH37:.4f}")
    print("\nFor comparison, expected average total ROH in offspring of:")
    for name, f in EXPECTED:
        print(f"  {name:<36} ~{f * AUTOSOMAL_MB_GRCH37:4.0f} Mb (F = {f:.4f})")


if __name__ == "__main__":
    main()
