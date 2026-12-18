"""Genoma completo, paso 1: lista de SNV de ClinVar (GRCh38, autosomas) tomada directamente del VCF oficial.

Sustituye la dependencia de EVEE: posición (1-based, estándar VCF), VariationID, clasificación agregada, estado de
revisión, gen y consecuencia molecular (campo MC, la más grave entre transcritos).

Uso: python -m src.genoma_variantes
"""
from __future__ import annotations

import gzip
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
VCF = ROOT / "cache" / "clinvar" / "clinvar_20261101.vcf.gz"
OUT = ROOT / "cache" / "genoma"
AUTOSOMAS = {str(i) for i in range(1, 23)}
BASES = set("ACGT")
# de más a menos grave
PRIORIDAD = [
    ("LoF", ("nonsense", "stop_lost", "initiator_codon_variant", "frameshift_variant")),
    ("splicing", ("splice_donor_variant", "splice_acceptor_variant")),
    ("missense", ("missense_variant",)),
    ("sinonima", ("synonymous_variant",)),
    ("UTR", ("5_prime_UTR_variant", "3_prime_UTR_variant")),
    ("intron", ("intron_variant",)),
]


def consecuencia(mc: str) -> str:
    terminos = {t.split("|")[-1] for t in mc.split(",")} if mc else set()
    for nombre, lista in PRIORIDAD:
        if terminos & set(lista):
            return nombre
    return "otra"


def clase(clnsig: str) -> str:
    t = clnsig.split("|")[0].split(",")[0].lower()
    if t in ("benign", "likely_benign", "benign/likely_benign"):
        return "B_LB"
    if t == "uncertain_significance":
        return "VUS"
    if t in ("pathogenic", "likely_pathogenic", "pathogenic/likely_pathogenic"):
        return "P_LP"
    if t.startswith("conflicting"):
        return "conflictiva"
    return "otra"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    filas = []
    with gzip.open(VCF, "rt", encoding="utf-8") as f:
        for line in f:
            if line[0] == "#":
                continue
            c, pos, vid, ref, alt, _, _, info = line.rstrip("\n").split("\t")[:8]
            if c not in AUTOSOMAS or ref not in BASES or alt not in BASES:
                continue
            d = dict(kv.split("=", 1) for kv in info.split(";") if "=" in kv)
            if d.get("CLNVC") != "single_nucleotide_variant":
                continue
            filas.append(("chr" + c, int(pos), ref, alt, vid, d.get("CLNSIG", ""), clase(d.get("CLNSIG", "")),
                          d.get("CLNREVSTAT", ""), d.get("GENEINFO", "").split(":")[0], consecuencia(d.get("MC", ""))))
    df = pd.DataFrame(filas, columns=["chrom", "pos", "ref", "alt", "variation_id", "clnsig", "cv_class",
                                      "review_status", "gene_name", "cons"])
    df = df.drop_duplicates(["chrom", "pos", "ref", "alt"])
    df.to_parquet(OUT / "clinvar_snv.parquet", index=False)
    print(f"SNV autosómicas en ClinVar: {len(df):,}")
    print(df["cv_class"].value_counts().to_dict())
    print(df["cons"].value_counts().to_dict())
    print(df.groupby("chrom").size().sort_values(ascending=False).head(5).to_dict())


if __name__ == "__main__":
    main()
