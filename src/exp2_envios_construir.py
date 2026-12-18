"""Exp 2 ampliado, análisis por envío (paso 1): tabla variante x laboratorio.

Une results/exp2_cruce_ampliado.parquet con ClinVar (variant_summary -> VariationID; submission_summary -> un
registro por envío SCV con laboratorio, clasificación y fecha). También guarda el perfil global de cada
laboratorio (cuántos envíos de cada clase hace en todo ClinVar).

Uso: python -m src.exp2_envios_construir
"""
from __future__ import annotations

import gzip
import re
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
CV = ROOT / "cache" / "clinvar"
VS = CV / "variant_summary_2026-11.txt.gz"
SS = CV / "submission_summary_2026-11.txt.gz"
MESES = {m: i for i, m in enumerate("jan feb mar apr may jun jul aug sep oct nov dec".split(), 1)}


def clase(txt: str) -> str:
    t = txt.strip().lower()
    if t in ("uncertain significance", "vus-high", "vus-mid", "vus-low"):
        return "VUS"
    if t in ("benign", "likely benign", "benign/likely benign"):
        return "B_LB"
    if t in ("pathogenic", "likely pathogenic", "pathogenic/likely pathogenic",
             "pathogenic, low penetrance", "likely pathogenic, low penetrance"):
        return "P_LP"
    return "otra"


def anio(txt: str):
    m = re.fullmatch(r"([A-Za-z]{3}) (\d{1,2}), (\d{4})", txt.strip())
    return int(m[3]) if m and m[1].lower() in MESES else None


def main():
    cr = pd.read_parquet(ROOT / "results" / "exp2_cruce_ampliado.parquet")
    claves = {(c[3:], int(p), r, a): i for i, (c, p, r, a) in
              enumerate(zip(cr["chrom"], cr["pos_1based"], cr["ref"], cr["alt"]))}
    # 1) clave -> VariationID
    vid_de = {}
    with gzip.open(VS, "rt", encoding="utf-8") as f:
        hdr = f.readline().lstrip("#").rstrip("\n").split("\t")
        ix = {n: i for i, n in enumerate(hdr)}
        for line in f:
            x = line.rstrip("\n").split("\t")
            if x[ix["Assembly"]] != "GRCh38":
                continue
            pos = x[ix["PositionVCF"]]
            if not pos.isdigit():
                continue
            k = (x[ix["Chromosome"]], int(pos), x[ix["ReferenceAlleleVCF"]], x[ix["AlternateAlleleVCF"]])
            i = claves.get(k)
            if i is not None:
                vid_de.setdefault(x[ix["VariationID"]], set()).add(i)
    # VariationID con una sola variante de la tabla (se descartan los ambiguos)
    vid_ok = {v: next(iter(s)) for v, s in vid_de.items() if len(s) == 1}
    print(f"variantes de la tabla: {len(claves):,}; con VariationID único: {len(vid_ok):,}", flush=True)

    # 2) envíos + perfil global por laboratorio
    filas = []
    perfil = defaultdict(Counter)
    with gzip.open(SS, "rt", encoding="utf-8") as f:
        for line in f:
            if line.startswith("#VariationID\t"):
                hdr = line.lstrip("#").rstrip("\n").split("\t")
                break
        ix = {n: i for i, n in enumerate(hdr)}
        for line in f:
            x = line.rstrip("\n").split("\t")
            lab = " ".join(x[ix["Submitter"]].split())
            cl = clase(x[ix["ClinicalSignificance"]])
            perfil[lab][cl] += 1
            i = vid_ok.get(x[ix["VariationID"]])
            if i is None:
                continue
            filas.append((i, x[ix["VariationID"]], lab, cl, anio(x[ix["DateLastEvaluated"]]),
                          x[ix["ReviewStatus"]], x[ix["CollectionMethod"]], x[ix["SCV"]],
                          x[ix["ContributesToAggregateClassification"]]))
    env = pd.DataFrame(filas, columns=["i", "variation_id", "lab", "clase_envio", "anio", "review_status",
                                       "metodo", "scv", "contribuye"])
    cols = ["chrom", "pos_1based", "ref", "alt", "gene_name", "cons", "cv_class", "dom5_pop", "max5_af", "grpmax", "faf95_max"]
    env = env.merge(cr[cols].reset_index(drop=True).rename_axis("i").reset_index(), on="i").drop(columns=["i"])
    # AF global de gnomAD exomas (todas las muestras), guardada en los cruces por cromosoma
    af = pd.concat([pd.read_parquet(f, columns=["chrom", "pos_1based", "ref", "alt", "AF_exomes_total"])
                    for f in sorted((ROOT / "cache" / "ampliado").glob("cruce_chr*.parquet"))])
    env = env.merge(af, on=["chrom", "pos_1based", "ref", "alt"], how="left")
    env.to_parquet(CV / "envios_cruce.parquet", index=False)
    pf = pd.DataFrame([{"lab": l, **c} for l, c in perfil.items()]).fillna(0)
    for c in ("VUS", "B_LB", "P_LP", "otra"):
        if c not in pf:
            pf[c] = 0
    pf["total"] = pf[["VUS", "B_LB", "P_LP", "otra"]].sum(axis=1)
    pf.sort_values("total", ascending=False).to_csv(ROOT / "results" / "exp2_perfil_laboratorios_ampliado.csv", index=False)
    print(f"envíos de variantes de la tabla: {len(env):,}; laboratorios: {env['lab'].nunique():,}", flush=True)
    print(env["clase_envio"].value_counts().to_dict())


if __name__ == "__main__":
    main()
