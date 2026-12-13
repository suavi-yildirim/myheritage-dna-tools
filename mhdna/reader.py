"""Reader for MyHeritage raw DNA CSV exports.

Format (as of 2026, chip "GSA", build 37):

    ##fileformat=MyHeritage
    ##format=MHv1.0
    ##chip=GSA
    ##reference=build37
    # ... free-text comment lines ...
    RSID,CHROMOSOME,POSITION,RESULT
    "rs547237130","1","72526","AA"

* Coordinates are GRCh37 (hg19), genotypes are on the forward (+) strand.
* Chromosomes are 1-22, X, Y (and occasionally MT / XY on other chips).
* A no-call is "--". Indels on this chip are reported as II / DD / ID.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass
from typing import Iterator

NO_CALL = {"--", "00", ""}
BASES = set("ACGT")

# GRCh37 pseudo-autosomal regions on X (diploid in males)
PAR_X = ((60001, 2699520), (154931044, 155260560))


@dataclass(frozen=True)
class Call:
    rsid: str
    chrom: str
    pos: int
    gt: str

    @property
    def missing(self) -> bool:
        return self.gt in NO_CALL

    @property
    def is_snv(self) -> bool:
        return len(self.gt) == 2 and set(self.gt) <= BASES

    @property
    def is_het(self) -> bool:
        return len(self.gt) == 2 and self.gt[0] != self.gt[1]

    @property
    def in_par(self) -> bool:
        return self.chrom == "X" and any(a <= self.pos <= b for a, b in PAR_X)


def read_calls(path: str) -> Iterator[Call]:
    """Yield every row of a MyHeritage CSV as a Call."""
    with open(path, encoding="utf-8", newline="") as fh:
        rows = csv.reader(line for line in fh if not line.startswith("#"))
        for row in rows:
            if not row or row[0].upper() == "RSID":
                continue
            rsid, chrom, pos, gt = (x.strip() for x in row[:4])
            yield Call(rsid, chrom, int(pos), gt.upper())


def read_header(path: str) -> dict:
    """Return the '##key=value' metadata at the top of the file."""
    meta: dict = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith("#"):
                break
            if line.startswith("##") and "=" in line:
                k, v = line[2:].rstrip("\n").split("=", 1)
                meta.setdefault(k, v)
    return meta


def by_rsid(path: str) -> dict[str, Call]:
    return {c.rsid: c for c in read_calls(path)}
