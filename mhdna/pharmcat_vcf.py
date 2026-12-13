"""Convert a MyHeritage CSV (GRCh37) into a GRCh38 VCF that PharmCAT can read.

PharmCAT (https://pharmcat.org) turns genotypes into CPIC / DPWG drug-gene
recommendations. It expects GRCh38 VCF at the positions listed in its own
positions file, so this script matches by rsID instead of by coordinate.

    python -m mhdna.pharmcat_vcf MyHeritage_raw_dna_data.csv pharmcat_positions.vcf out/sample.vcf
    java -jar pharmcat-<version>-all.jar -vcf out/sample.vcf -o out/pharmcat

Get both files from https://github.com/PharmGKB/PharmCAT/releases
(pharmcat-<version>-all.jar and pharmcat_positions_<version>.vcf.bgz; gunzip the latter).

Rules:
* Only SNVs present in both files are written. Missing positions stay missing:
  PharmCAT treats them as "not tested", never as reference.
* Alleles are checked against REF/ALT. A mismatch is reported and skipped.
* With --male, homozygous X calls are written as haploid.
* --exclude rsA,rsB drops calls you consider artefacts, for example a rare variant
  reported as homozygous (a typical chip error) that would otherwise yield an
  implausible star allele.
"""
from __future__ import annotations

import argparse
import json

from .reader import read_calls


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv")
    ap.add_argument("positions", help="PharmCAT positions VCF (uncompressed)")
    ap.add_argument("out")
    ap.add_argument("--exclude", default="", help="comma-separated rsIDs to drop")
    ap.add_argument("--male", action="store_true", help="write homozygous chrX calls as haploid")
    ap.add_argument("--sample", default="SAMPLE")
    a = ap.parse_args()

    exclude = {x for x in a.exclude.split(",") if x}
    calls = {c.rsid: c for c in read_calls(a.csv)}
    header, body = [], []
    stats = {"written": 0, "not_on_chip": 0, "no_call": 0, "indel_skipped": 0, "excluded": [], "allele_mismatch": []}

    with open(a.positions) as fh:
        for line in fh:
            if line.startswith("##"):
                header.append(line)
                continue
            if line.startswith("#"):
                header.append("\t".join(line.rstrip("\n").split("\t")[:9] + [a.sample]) + "\n")
                continue
            f = line.rstrip("\n").split("\t")
            chrom, _pos, ids, ref, alt = f[:5]
            hit = next((i for i in ids.split(";") if i in calls), None)
            if not hit:
                stats["not_on_chip"] += 1
                continue
            if hit in exclude:
                stats["excluded"].append(hit)
                continue
            c = calls[hit]
            alts = alt.split(",")
            if c.missing:
                stats["no_call"] += 1
                continue
            if len(ref) != 1 or any(len(x) != 1 for x in alts) or not c.is_snv:
                stats["indel_skipped"] += 1
                continue
            alleles = [ref] + alts
            if any(x not in alleles for x in c.gt):
                stats["allele_mismatch"].append((hit, ref, alt, c.gt))
                continue
            idx = sorted(str(alleles.index(x)) for x in c.gt)
            gt = idx[0] if (a.male and chrom in ("chrX", "X") and idx[0] == idx[1]) else "/".join(idx)
            body.append("\t".join(f[:8] + ["GT", gt]) + "\n")
            stats["written"] += 1

    with open(a.out, "w") as o:
        o.writelines(header + body)
    print(json.dumps(stats, indent=1))


if __name__ == "__main__":
    main()
