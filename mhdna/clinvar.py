"""Match a MyHeritage CSV against ClinVar (GRCh37 VCF) by position and allele.

    curl -O https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/clinvar.vcf.gz
    python -m mhdna.clinvar MyHeritage_raw_dna_data.csv clinvar.vcf.gz out/clinvar [--male]

Outputs in the output folder:
  clinvar_all_matches.tsv          every chip position that has a ClinVar record
  clinvar_pathogenic_carried.tsv   (likely) pathogenic records where you carry the ALT allele
  clinvar_pathogenic_indel.tsv     pathogenic indel records (chip I/D calls cannot be matched)
  clinvar_summary.json             counts

READ THIS BEFORE OPENING THE RESULTS
* Consumer arrays are unreliable for rare variants: most rare "pathogenic" calls
  on a chip are false positives (Weedon et al., BMJ 2021;372:n214).
* Review stars matter: 0-star records have no assertion criteria.
* Male X/Y heterozygous calls outside the pseudo-autosomal regions are biologically
  impossible; with --male they are flagged as chip errors.
* Carrying one copy of a recessive variant (carrier) has no effect on you.
Any finding needs confirmation with a clinical-grade test before it means anything.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import pathlib
from collections import Counter

from .reader import read_calls

STARS = {
    "practice_guideline": 4,
    "reviewed_by_expert_panel": 3,
    "criteria_provided,_multiple_submitters,_no_conflicts": 2,
    "criteria_provided,_conflicting_classifications": 1,
    "criteria_provided,_conflicting_interpretations": 1,
    "criteria_provided,_single_submitter": 1,
}
COLS = ["gene", "rsid_chip", "chrom", "pos", "ref", "alt", "genotype", "status", "alt_copies", "flag",
        "significance", "stars", "review_status", "condition", "variant_type", "consequence",
        "max_pop_freq", "clinvar_id", "rsid_clinvar"]


def parse_info(s: str) -> dict:
    d = {}
    for kv in s.split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k] = v
    return d


def is_pathogenic(sig: str) -> bool:
    s = sig.lower()
    return "pathogenic" in s and "benign" not in s and "conflicting" not in s


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv")
    ap.add_argument("vcf", help="clinvar.vcf.gz (GRCh37)")
    ap.add_argument("outdir")
    ap.add_argument("--male", action="store_true", help="flag impossible heterozygous X/Y calls")
    a = ap.parse_args()
    out = pathlib.Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)

    G = {(c.chrom, c.pos): c for c in read_calls(a.csv)}
    cnt = Counter()
    all_rows, carried, indel = [], [], []

    with gzip.open(a.vcf, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.split("\t", 8)
            c = G.get((f[0], int(f[1])))
            if c is None:
                continue
            ref, alt = f[3], f[4]
            info = parse_info(f[7].rstrip("\n"))
            freqs = [float(info[k]) for k in ("AF_EXAC", "AF_ESP", "AF_TGP") if k in info]
            rec = {
                "gene": info.get("GENEINFO", "").split(":")[0], "rsid_chip": c.rsid, "chrom": c.chrom, "pos": c.pos,
                "ref": ref, "alt": alt, "genotype": c.gt, "clinvar_id": f[2],
                "rsid_clinvar": ("rs" + info["RS"]) if "RS" in info else "",
                "significance": info.get("CLNSIG", ""), "review_status": info.get("CLNREVSTAT", ""),
                "stars": STARS.get(info.get("CLNREVSTAT", ""), 0),
                "condition": info.get("CLNDN", "").replace("_", " "), "variant_type": info.get("CLNVC", ""),
                "consequence": info.get("MC", "").split("|")[-1] if "MC" in info else "",
                "max_pop_freq": max(freqs) if freqs else "", "alt_copies": "", "flag": "",
            }
            cnt["matched_records"] += 1
            snv = len(ref) == 1 and len(alt) == 1 and ref in "ACGT" and alt in "ACGT"
            if c.missing:
                rec["status"] = "no_call"
            elif snv and c.is_snv:
                if not set(c.gt) <= {ref, alt}:
                    rec["status"] = "allele_mismatch"  # usually another ALT at a multi-allelic site
                else:
                    k = c.gt.count(alt)
                    rec["alt_copies"] = k
                    rec["status"] = ["ref_hom", "het", "alt_hom"][k]
            else:
                rec["status"] = "indel_unresolved"
            if a.male and c.is_het and c.chrom in ("X", "Y") and not c.in_par:
                rec["flag"] = "impossible_in_male_chip_error"
            elif rec["stars"] == 0 and is_pathogenic(rec["significance"]):
                rec["flag"] = "zero_star_record"
            cnt[rec["status"]] += 1
            all_rows.append(rec)
            if is_pathogenic(rec["significance"]):
                cnt["pathogenic_records_on_chip"] += 1
                if rec["status"] in ("het", "alt_hom"):
                    carried.append(rec)
                elif rec["status"] == "indel_unresolved":
                    indel.append(rec)

    def write(name, rows):
        with open(out / name, "w", newline="", encoding="utf-8") as o:
            w = csv.DictWriter(o, fieldnames=COLS, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)

    write("clinvar_all_matches.tsv", all_rows)
    write("clinvar_pathogenic_carried.tsv", sorted(carried, key=lambda r: (-r["stars"], r["gene"])))
    write("clinvar_pathogenic_indel.tsv", indel)
    cnt["pathogenic_carried"] = len(carried)
    cnt["chip_positions"] = len(G)
    json.dump(dict(cnt), open(out / "clinvar_summary.json", "w"), indent=1)
    print(json.dumps(dict(cnt), indent=1))
    if carried:
        print("\nPathogenic ALT carried (confirm clinically; see caveats in --help):")
        for r in sorted(carried, key=lambda r: (-r["stars"], r["gene"])):
            print(f"  {r['gene']:<10} {r['rsid_chip']:<14} {r['genotype']}  {r['stars']}*  {r['flag']}  {r['condition'][:60]}")


if __name__ == "__main__":
    main()
