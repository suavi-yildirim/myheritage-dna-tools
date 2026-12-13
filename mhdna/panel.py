"""Look up a curated list of well-known SNPs and count effect-allele copies.

    python -m mhdna.panel MyHeritage_raw_dna_data.csv                 # all panels
    python -m mhdna.panel MyHeritage_raw_dna_data.csv --panel traits  # one panel
    python -m mhdna.panel MyHeritage_raw_dna_data.csv --tsv out.tsv

Panels live in ../panels/*.tsv (rsid, gene, topic, other_allele, effect_allele, note).
All alleles are written on the GRCh37 forward (+) strand, the same strand as the
MyHeritage file. A genotype containing an allele that is neither the effect nor
the other allele is flagged: it usually means a strand or multi-allelic problem,
so that row should not be interpreted.

These are research associations, mostly with small effects. Not a diagnosis.
"""
from __future__ import annotations

import argparse
import csv
import pathlib

from .reader import by_rsid

PANEL_DIR = pathlib.Path(__file__).resolve().parent.parent / "panels"


def load_panels(names=None):
    rows = []
    for f in sorted(PANEL_DIR.glob("*.tsv")):
        if names and f.stem not in names:
            continue
        with open(f, encoding="utf-8") as fh:
            for r in csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"):
                r["panel"] = f.stem
                rows.append(r)
    return rows


def evaluate(csv_path: str, panels=None):
    calls = by_rsid(csv_path)
    out = []
    for p in load_panels(panels):
        c = calls.get(p["rsid"])
        res = dict(p, genotype="", copies="", status="")
        if c is None:
            res["status"] = "not on chip / removed by vendor"
        elif c.missing:
            res.update(genotype=c.gt, status="no call")
        elif not c.is_snv:
            res.update(genotype=c.gt, status="indel call (II/DD) - not interpretable here")
        elif not set(c.gt) <= {p["effect_allele"], p["other_allele"]}:
            res.update(genotype=c.gt, status="ALLELE MISMATCH - check strand, do not interpret")
        else:
            res.update(genotype=c.gt, copies=str(c.gt.count(p["effect_allele"])), status="ok")
        out.append(res)
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv")
    ap.add_argument("--panel", action="append", help="panel name (file stem in panels/); repeatable")
    ap.add_argument("--tsv", help="write results to TSV")
    a = ap.parse_args()
    res = evaluate(a.csv, a.panel)
    if a.tsv:
        cols = ["panel", "rsid", "gene", "topic", "other_allele", "effect_allele", "genotype", "copies", "status", "note"]
        with open(a.tsv, "w", newline="", encoding="utf-8") as o:
            w = csv.DictWriter(o, fieldnames=cols, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            w.writerows(res)
    current = None
    for r in res:
        if r["panel"] != current:
            current = r["panel"]
            print(f"\n== {current} ==")
            print(f"{'rsid':<12} {'gene':<22} {'gt':<4} {'eff':<3} {'n':<2} {'topic':<34} status / note")
        note = r["note"] if r["status"] == "ok" else r["status"]
        print(f"{r['rsid']:<12} {r['gene'][:22]:<22} {r['genotype'] or '-':<4} {r['effect_allele']:<3} "
              f"{r['copies'] or '-':<2} {r['topic'][:34]:<34} {note}")


if __name__ == "__main__":
    main()
