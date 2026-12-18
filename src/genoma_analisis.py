"""Genoma completo, paso 3: cruce ClinVar x gnomAD (22 autosomas), envíos por laboratorio y análisis.

Entradas: cache/genoma/clinvar_snv.parquet, cache/genoma/gnomad_exomes_chr*.parquet,
          cache/clinvar/submission_summary_2026-11.txt.gz
Salidas (results/): genoma_cruce.parquet, genoma_conteos.csv, genoma_validacion.json, genoma_rezago_directo.csv,
          genoma_perfil_laboratorios.csv, genoma_envios_laboratorio.json, genoma_envios_frecuencia.json

Uso: python -m src.genoma_analisis            (todo lo descargado; grupo de AF máxima entre NFE, AMR, AFR, EAS y SAS)
     python -m src.genoma_analisis max8       (excluye las variantes con AF mayor en FIN, ASJ o MID que en esos cinco
                                               grupos: el máximo entre los 8 grupos de gnomAD está en uno de los cinco;
                                               salidas con el sufijo _max8)
     python -m src.genoma_analisis prueba     (solo chr21 y pocas réplicas, para comprobar que corre)
"""
from __future__ import annotations

import gzip
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import src.exp2_ampliado_analisis as V  # noqa: E402  prueba directa por variante (parte_c, bh)
import src.exp2_envios_analisis as A  # noqa: E402  OR dentro de laboratorio
import src.exp2_envios_frecuencia as F  # noqa: E402  modelo AF máxima frente a AF global
from src.exp2_envios_construir import anio, clase  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
GEN = ROOT / "cache" / "genoma"
SS = ROOT / "cache" / "clinvar" / "submission_summary_2026-11.txt.gz"
OUT = ROOT / "results"
POPS = ("nfe", "amr", "afr", "eas", "sas")
DISCO_MINIMO_GB = 2.5


def exigir_disco():
    """Aborta antes de escribir si el disco del proyecto tiene poco espacio libre."""
    import shutil
    libre = shutil.disk_usage(str(ROOT)).free / 1e9
    if libre < DISCO_MINIMO_GB:
        raise SystemExit(f"ABORTADO: quedan {libre:.1f} GB libres en el disco (mínimo {DISCO_MINIMO_GB} GB)")


def cruce(solo=None, max8=False):
    cv = pd.read_parquet(GEN / "clinvar_snv.parquet")
    archivos = sorted(GEN.glob("gnomad_exomes_chr*.parquet"))
    if solo:
        archivos = [a for a in archivos if a.stem.split("_")[-1] in solo]
    g = pd.concat([pd.read_parquet(a) for a in archivos], ignore_index=True)
    chroms = sorted(g["chrom"].unique(), key=lambda c: int(c[3:]))
    cv = cv[cv["chrom"].isin(chroms)]
    # validación de coordenadas: concordancia del alelo de referencia por cromosoma
    val = {}
    for c in chroms:
        gc, cc = g[g["chrom"] == c], cv[cv["chrom"] == c]
        r = cc["pos"].map(gc.drop_duplicates("pos").set_index("pos")["ref"])
        val[c] = {"snv_clinvar": int(len(cc)), "posiciones_en_gnomad": int(r.notna().sum()),
                  "concordancia_ref": round(float((r.dropna() == cc.loc[r.notna(), "ref"]).mean()), 5)}
    d = cv.merge(g, on=["chrom", "pos", "ref", "alt"], how="inner")
    af = d[[f"AF_{p}" for p in POPS]].to_numpy()
    d["max5_af"] = af.max(axis=1)
    d["dom5_pop"] = np.array(POPS)[af.argmax(axis=1)]
    for c in chroms:
        val[c]["cruzadas_PASS"] = int((d["chrom"] == c).sum())
    if max8:  # la AF máxima entre los 8 grupos de gnomAD tiene que estar en uno de los cinco grupos comparados
        d = d[d[["AF_fin", "AF_asj", "AF_mid"]].max(axis=1) <= d["max5_af"]]
    d = d[(d["max5_af"] > 0) & (d["AN_nfe"] >= 500_000) & (d["AN_amr"] >= 20_000)].reset_index(drop=True)
    d["AF_exomes_total"] = d["AF"]
    d["pos_1based"] = d["pos"]
    cont = d.groupby("chrom")["cv_class"].value_counts().unstack(fill_value=0).reindex(chroms)
    cont.insert(0, "tras_filtros_AN", d.groupby("chrom").size().reindex(chroms))
    cont.insert(0, "cruzadas_PASS", [val[c]["cruzadas_PASS"] for c in chroms])
    cont.loc["total"] = cont.sum()
    return d, cont, val


def envios(d):
    """Un registro por envío (SCV) de las variantes con AF máxima entre 0,005 % y 5 %; y perfil global por laboratorio."""
    sel = d[(d["max5_af"] >= 5e-5) & (d["max5_af"] < 5e-2)]
    idx = dict(zip(sel["variation_id"].astype(str), sel.index))
    filas, perfil = [], defaultdict(Counter)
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
            i = idx.get(x[ix["VariationID"]])
            if i is not None:
                filas.append((i, lab, cl, anio(x[ix["DateLastEvaluated"]]), x[ix["CollectionMethod"]]))
    env = pd.DataFrame(filas, columns=["i", "lab", "clase_envio", "anio", "metodo"])
    cols = ["chrom", "pos_1based", "ref", "alt", "gene_name", "cons", "cv_class", "dom5_pop", "max5_af",
            "AF_exomes_total", "AF_grpmax", "grpmax", "fafmax_faf95_max", "fafmax_faf95_max_gen_anc"]
    env = env.merge(d[cols], left_on="i", right_index=True).drop(columns=["i"]).reset_index(drop=True)
    pf = pd.DataFrame([{"lab": l, **c} for l, c in perfil.items()]).fillna(0)
    for c in ("VUS", "B_LB", "P_LP", "otra"):
        if c not in pf:
            pf[c] = 0
    pf["total"] = pf[["VUS", "B_LB", "P_LP", "otra"]].sum(axis=1)
    return env, pf.sort_values("total", ascending=False)


def directo(d):
    """Prueba directa por variante: VUS / (VUS + B/LB) por grupo de AF máxima, con control por gen."""
    v = d[d["cv_class"].isin(["VUS", "B_LB"])].copy()
    v["is_missense"] = v["cons"] == "missense"
    v["af_dom"] = v["max5_af"]
    c = V.parte_c(v, "genoma")
    c["q_fisher"] = V.bh(c["p_fisher"].to_numpy())
    c["q_cmh_gen"] = V.bh(c["p_cmh_gen"].to_numpy())
    c["q_cmh_cons"] = V.bh(c["p_cmh_cons_subbandaAF"].to_numpy())
    return c


def main(prueba=False, max8=False):
    exigir_disco()
    d, cont, val = cruce(solo={"chr21"} if prueba else None, max8=max8)
    suf = "_prueba" if prueba else ("_max8" if max8 else "")
    cont.to_csv(OUT / f"genoma_conteos{suf}.csv")
    (OUT / f"genoma_validacion{suf}.json").write_text(json.dumps(val, indent=2), encoding="utf-8")
    print(cont.tail(3).to_string(), flush=True)
    keep = ["chrom", "pos", "ref", "alt", "variation_id", "cv_class", "review_status", "gene_name", "cons", "dom5_pop",
            "max5_af", "AF", "AC", "AN", "AF_grpmax", "grpmax", "fafmax_faf95_max", "fafmax_faf95_max_gen_anc"] + \
           [f"{k}_{g}" for g in ("nfe", "afr", "amr", "eas", "sas", "fin", "asj", "mid") for k in ("AC", "AN", "AF")]
    if not max8:  # la tabla completa ya está en genoma_cruce.parquet; la versión max8 es un subconjunto
        d[keep].to_parquet(OUT / f"genoma_cruce{suf}.parquet", index=False)

    if prueba:
        V.B, A.B = 50, 50
    directo(d).to_csv(OUT / f"genoma_rezago_directo{suf}.csv", index=False)
    print("prueba directa lista", flush=True)

    env, pf = envios(d)
    pf.to_csv(OUT / f"genoma_perfil_laboratorios{suf}.csv", index=False)
    exigir_disco()
    env.to_parquet(GEN / f"envios{suf}.parquet", index=False)
    print(f"envíos: {len(env):,}; laboratorios: {env['lab'].nunique():,}", flush=True)

    res = A.analizar(env)
    (OUT / f"genoma_envios_laboratorio{suf}.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print("análisis dentro de laboratorio listo", flush=True)

    bm, bs = (5, 3) if prueba else (100, 40)
    fr = F.analizar(env, boot_main=bm, boot_sub=bs)
    # robustez: la misma regresión usando las frecuencias máximas que calcula gnomAD
    e = env[env["clase_envio"].isin(["VUS", "B_LB"])].copy()
    e["vus"] = (e["clase_envio"] == "VUS").astype(int)
    fr["robustez"] = {}
    for nombre, col in (("AF_grpmax_de_gnomAD", "AF_grpmax"), ("FAF95_maxima_de_gnomAD", "fafmax_faf95_max")):
        x = e[(e[col] >= 1e-4) & (e[col] < 1e-2)].assign(max5_af=lambda t: t[col]).reset_index(drop=True)
        fr["robustez"][nombre] = F.modelo(x, boot=bs)
    (OUT / f"genoma_envios_frecuencia{suf}.json").write_text(json.dumps(fr, indent=2, ensure_ascii=False), encoding="utf-8")
    print("TERMINADO", flush=True)


if __name__ == "__main__":
    main(prueba="prueba" in sys.argv[1:], max8="max8" in sys.argv[1:])
