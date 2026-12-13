# myheritage-dna-tools

Offline tools for exploring a **MyHeritage raw DNA export** (the `MyHeritage_raw_dna_data.csv` you can download from your account). Everything runs on your own computer. Your genotype file is never uploaded anywhere.

What you can do with it:

| Tool | What it tells you |
|---|---|
| `mhdna.summary` | What is in the file: marker count, call rate, heterozygosity per chromosome, and a genetic-sex check |
| `mhdna.roh` | **Runs of homozygosity**: whether your parents are likely to be related (cousin marriage leaves long identical stretches) |
| `mhdna.panel` | Genotype and effect-allele count for ~100 well-known SNPs: traits, common-disease associations, drug-gene markers and clinically relevant variants |
| `mhdna.yhaplo_input` | Your **paternal line (Y haplogroup)** via [yhaplo](https://github.com/23andMe/yhaplo). MyHeritage does not report it for autosomal tests, but the raw file contains about 3,500 Y SNPs. |
| `mhdna.pharmcat_vcf` | A VCF for [PharmCAT](https://pharmcat.org), which produces a drug-gene report based on CPIC and DPWG guidelines |
| `mhdna.clinvar` | Matches every chip position against [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/), with built-in flags for typical chip errors |
| `mhdna.synthetic` | Generates a **synthetic** test file in MyHeritage format, so you can try everything without real data |

> **Not medical advice.** A consumer genotyping chip reads about 0.02 % of the genome and is unreliable for rare variants. Treat every health-related output as a question for a doctor, not as an answer.

---

## Install

Python 3.9 or newer. The only required dependency is `numpy` (used by `roh`).

```bash
git clone https://github.com/suavi-yildirim/myheritage-dna-tools.git
cd myheritage-dna-tools
python3 -m pip install -e .
```

Optional external tools:

- **yhaplo**, for the Y haplogroup: `python3 -m pip install yhaplo`
- **Java 17+ and PharmCAT**, for the drug-gene report: download `pharmcat-<version>-all.jar` and `pharmcat_positions_<version>.vcf.bgz` from the [PharmCAT releases](https://github.com/PharmGKB/PharmCAT/releases)
- **ClinVar VCF** (GRCh37, about 200 MB): `curl -O https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/clinvar.vcf.gz`

## Try it on synthetic data first

```bash
python3 -m mhdna.synthetic examples/synthetic_male.csv --sex male --seed 1
python3 -m mhdna.summary examples/synthetic_male.csv
python3 -m mhdna.roh     examples/synthetic_male.csv
python3 -m mhdna.panel   examples/synthetic_male.csv --panel traits
```

The synthetic file contains random genotypes and one artificial 12 Mb homozygous stretch on chromosome 5, so `roh` finds exactly one long segment. No real person's data is involved.

## Get your own file

On MyHeritage, open **DNA → Manage DNA kits** and choose **Download raw DNA data** for your kit. You receive a zip file containing a CSV. Keep that file **outside** this repository, or in `data/`, which is git-ignored.

### What the file contains (MyHeritage GSA chip, 2026)

- About 609,000 markers on the Illumina Global Screening Array: autosomes 1–22, X (~29,700) and Y (~3,500). **No mitochondrial DNA**, so no maternal haplogroup.
- Coordinates on **GRCh37 / hg19**, genotypes on the **forward (+) strand**.
- No-calls are written as `--`. Indels are reported only as `II` / `DD`, which cannot be matched safely to a specific allele.
- **MyHeritage removes many clinically important SNPs from the export**, for example APOE e4 (rs429358), HFE C282Y, MEFV M694V, HbS, CFTR F508del and BRCA founder variants. When the panel says *not on chip / removed by vendor*, that is expected. For APOE, `health.tsv` includes two e4 proxy SNPs.

---

## Tools

### `summary`: what is in the file

```bash
python3 -m mhdna.summary MyHeritage_raw_dna_data.csv          # table
python3 -m mhdna.summary MyHeritage_raw_dna_data.csv --json   # machine-readable
```

Output on the synthetic male sample:

```
markers      152,243
no-calls     1,605  (call rate 98.95 %)
call types   {'snv': 150638}
genetic sex  male  (non-PAR X het rate 0.00 %, 0 het calls; 488 Y calls)
```

The sex check uses the fact that males have only one X. Outside the pseudo-autosomal regions their X calls should be homozygous. A real male file still shows some "heterozygous" X calls (typically well under 1 %). Those are **genotyping errors**, a useful baseline for how often the chip is wrong.

### `roh`: are my parents related?

```bash
python3 -m mhdna.roh MyHeritage_raw_dna_data.csv --tsv roh_segments.tsv
```

```
chr       start         end     Mb  SNPs   (segments >= 4 Mb)
  5    59950000    72050000   12.1   606

>= 1.5 Mb:   1 segments, total    12.1 Mb, F_ROH = 0.0042

For comparison, expected average total ROH in offspring of:
  second cousins                       ~  45 Mb (F = 0.0156)
  first cousins                        ~ 180 Mb (F = 0.0625)
```

A sliding-window method modelled on PLINK `--homozyg`. Children of unrelated parents typically have a total of 0–20 Mb in segments ≥ 1.5 Mb, mostly short ones. A child of first cousins averages around 180 Mb, often in several segments longer than 10 Mb. The relationship has to be recent for this to show: cousin marriages several generations back are diluted out.

### `panel`: well-known SNPs

```bash
python3 -m mhdna.panel MyHeritage_raw_dna_data.csv                     # all panels
python3 -m mhdna.panel MyHeritage_raw_dna_data.csv --panel pharmacogenomics
python3 -m mhdna.panel MyHeritage_raw_dna_data.csv --tsv panel_results.tsv
```

Panels are plain TSV files in [`panels/`](panels/), so you can edit them or add your own:

| Panel | Examples |
|---|---|
| `traits.tsv` | Eye colour (HERC2), skin pigmentation (SLC24A5, SLC45A2), red hair (MC1R), lactase persistence, earwax type, bitter taste (TAS2R38), caffeine, alcohol flush, Duffy-null, ABO proxy |
| `health.tsv` | Type 2 diabetes, 9p21 and Lp(a), atrial fibrillation, HLA tags (coeliac DQ2/DQ8, HLA-B27, DRB1*15:01, HLA-C*06:02), Crohn's, 8q24, AMD, Alzheimer's (BIN1, CLU, APOE proxies) |
| `pharmacogenomics.tsv` | CYP2C19, CYP2C9, VKORC1, CYP4F2, CYP3A5, SLCO1B1, TPMT, DPYD, UGT1A1, HLA-B*57:01 tag |
| `clinical.tsv` | APOE, HFE, Factor V Leiden, prothrombin, HbS / HbC, SERPINA1 Z / S, MEFV (familial Mediterranean fever), G6PD |

Each row gives `other_allele` and `effect_allele` on the **+ strand**, and every row has been checked against Ensembl. If your genotype contains a base that matches neither, the row is marked `ALLELE MISMATCH` instead of being interpreted. Associations in `health.tsv` are mostly small (odds ratios around 1.1–1.5). Any single SNP moves risk only a little.

### Y haplogroup (paternal line)

```bash
python3 -m mhdna.yhaplo_input MyHeritage_raw_dna_data.csv out/sample.genos.txt
yhaplo -i out/sample.genos.txt -o out/yhaplo -hp -ds -as
cat out/yhaplo/haplogroups.sample.txt
```

Only homozygous Y calls are used, because Y has a single copy and heterozygous Y calls are chip errors. yhaplo uses the 2016 ISOGG tree. With ~3,400 usable SNPs you typically reach a branch a few levels below the major haplogroup (for example `R-M269` or `J-M172`). Use the `-ds` / `-as` lists (derived and ancestral SNPs) to check how far down the evidence goes. A female file has no Y chromosome, and the script says so.

### PharmCAT drug-gene report

```bash
gunzip pharmcat_positions_3.4.0.vcf.bgz   # or: bgzip -d
python3 -m mhdna.pharmcat_vcf MyHeritage_raw_dna_data.csv pharmcat_positions_3.4.0.vcf out/sample.vcf --male
java -jar pharmcat-3.4.0-all.jar -vcf out/sample.vcf -o out/pharmcat
```

The MyHeritage chip covers only a small fraction of PharmCAT's positions (about 200 out of 1,200), so read *"not tested"* entries in the report carefully. If a **rare** variant shows up as homozygous and produces an implausible star allele, drop it with `--exclude rsXXXX` and rerun: that pattern is typical of a chip error. Do not change any medication based on this report. Show it to a doctor or pharmacist and ask for a clinical pharmacogenetic test.

### ClinVar scan

```bash
python3 -m mhdna.clinvar MyHeritage_raw_dna_data.csv clinvar.vcf.gz out/clinvar --male
```

The scan matches chip positions to ClinVar by chromosome, position and allele. It writes every match, plus a short list of (likely) pathogenic records where you carry the ALT allele, sorted by review stars. Two automatic flags:

- `impossible_in_male_chip_error`: a heterozygous call on X or Y outside the pseudo-autosomal regions in a male sample, which is biologically impossible
- `zero_star_record`: the ClinVar entry has no assertion criteria

Expect this list to be short and mostly wrong. In a large UK Biobank comparison, most rare pathogenic variants called by arrays were not confirmed by sequencing ([Weedon et al., BMJ 2021](https://www.bmj.com/content/372/bmj.n214)). A single copy of a recessive variant (carrier status) has no effect on the carrier.

---

## Privacy

- Run everything locally. The scripts make **no network requests**. Only the optional reference downloads above (ClinVar, PharmCAT, yhaplo via pip) use the internet, and those download public data. Nothing is sent from your side.
- `.gitignore` excludes `*.csv`, VCFs, `data/` and `out/`, so a raw file is not committed by accident. Still run `git status` before every commit.
- The panels contain only public reference information (rsIDs, alleles, notes). They contain no one's genotypes.
- Your DNA also says things about your relatives. Think twice before sharing outputs.

## Limitations

- Array data, GRCh37 only. Other vendors (23andMe, AncestryDNA, FTDNA) use different CSV formats. The reader is small ([`mhdna/reader.py`](mhdna/reader.py)), so adapting it should be easy, but it has only been tested on MyHeritage files.
- No imputation and no polygenic scores. Polygenic scores built mostly on European cohorts transfer poorly to other ancestries.
- Single-SNP associations explain little of a person's risk. Lifestyle, family history and clinical tests matter far more.

## Credits

- [yhaplo](https://github.com/23andMe/yhaplo) (Poznik, 23andMe) for Y haplogroup calling
- [PharmCAT](https://pharmcat.org) (PharmGKB / ClinPGx) for pharmacogenomics
- [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/) (NCBI)
- [Ensembl REST API](https://rest.ensembl.org) and 1000 Genomes, used to check panel alleles
- ROH logic modelled on [PLINK](https://www.cog-genomics.org/plink/) `--homozyg`

## License

MIT, see [LICENSE](LICENSE). This software is provided for education and curiosity. It is not a medical device and gives no diagnosis.
