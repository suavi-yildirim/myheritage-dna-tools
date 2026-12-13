"""File overview: call rate, heterozygosity per chromosome and a genetic-sex check.

    python -m mhdna.summary MyHeritage_raw_dna_data.csv
"""
from __future__ import annotations

import argparse
import collections
import json

from .reader import read_calls, read_header

ORDER = [str(i) for i in range(1, 23)] + ["X", "Y", "XY", "MT"]


def summarize(path: str) -> dict:
    total = collections.Counter()
    missing = collections.Counter()
    het = collections.Counter()
    kinds = collections.Counter()
    x_nonpar_called = x_nonpar_het = 0
    for c in read_calls(path):
        total[c.chrom] += 1
        if c.missing:
            missing[c.chrom] += 1
            continue
        if c.is_snv:
            kinds["snv"] += 1
        elif set(c.gt) <= set("ID"):
            kinds["indel"] += 1
        else:
            kinds["other"] += 1
        if c.is_het:
            het[c.chrom] += 1
        if c.chrom == "X" and not c.in_par and c.is_snv:
            x_nonpar_called += 1
            x_nonpar_het += c.is_het

    n = sum(total.values())
    per_chrom = {}
    for ch in ORDER + sorted(set(total) - set(ORDER)):
        if total[ch]:
            called = total[ch] - missing[ch]
            per_chrom[ch] = {
                "markers": total[ch],
                "no_calls": missing[ch],
                "het_percent": round(100 * het[ch] / max(called, 1), 2),
            }

    y_called = total["Y"] - missing["Y"]
    x_het_rate = x_nonpar_het / max(x_nonpar_called, 1)
    # Males are hemizygous for non-PAR X: true heterozygous calls should be ~0
    # (a fraction of a percent remains as genotyping error). Females show ~20-30 %.
    if x_het_rate < 0.02 and y_called > 100:
        sex = "male"
    elif x_het_rate > 0.10 and y_called < 100:
        sex = "female"
    else:
        sex = "unclear"

    return {
        "header": read_header(path),
        "markers": n,
        "no_calls": sum(missing.values()),
        "call_rate": round(1 - sum(missing.values()) / max(n, 1), 4),
        "call_types": dict(kinds),
        "genetic_sex": {
            "call": sex,
            "x_nonpar_het_rate": round(x_het_rate, 4),
            "x_nonpar_het_calls": x_nonpar_het,
            "y_called": y_called,
        },
        "per_chromosome": per_chrom,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv", help="MyHeritage raw DNA CSV")
    ap.add_argument("--json", action="store_true", help="print JSON instead of a table")
    a = ap.parse_args()
    s = summarize(a.csv)
    if a.json:
        print(json.dumps(s, indent=1))
        return
    print(f"markers      {s['markers']:,}")
    print(f"no-calls     {s['no_calls']:,}  (call rate {100 * s['call_rate']:.2f} %)")
    print(f"call types   {s['call_types']}")
    g = s["genetic_sex"]
    print(f"genetic sex  {g['call']}  (non-PAR X het rate {100 * g['x_nonpar_het_rate']:.2f} %, "
          f"{g['x_nonpar_het_calls']} het calls; {g['y_called']} Y calls)")
    print(f"\n{'chr':>4} {'markers':>9} {'no-call':>8} {'het %':>7}")
    for ch, d in s["per_chromosome"].items():
        print(f"{ch:>4} {d['markers']:>9,} {d['no_calls']:>8,} {d['het_percent']:>7.2f}")


if __name__ == "__main__":
    main()
