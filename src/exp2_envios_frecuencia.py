"""Exp 2 ampliado, análisis por envío (paso 3): ¿qué frecuencia explica la clasificación, la del grupo de AF
máxima o la global?

Regresión logística por envío (VUS frente a B/LB) con efectos fijos de laboratorio y consecuencia:
    logit P(VUS) = lab + consecuencia + b_max * log10(AF máxima) + b_glob * log10(AF global)
alfa = b_max / (b_max + b_glob): peso de la AF máxima (1 = solo AF máxima; 0 = solo AF global).
IC95 por remuestreo de genes. Uso: python -m src.exp2_envios_frecuencia
"""
from __future__ import annotations

import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.linear_model import LogisticRegression

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parent.parent
CV = ROOT / "cache" / "clinvar"
B = 100
RNG = np.random.default_rng(2026)


def matriz(d, con_grupo):
    lab = d["lab"].where(d["lab"].map(d["lab"].value_counts()) >= 300, "otros")
    partes, nombres = [], []
    cats = [("lab", lab), ("cons", d["cons"])] + ([("grupo", d["dom5_pop"])] if con_grupo else [])
    for nom, s in cats:
        c = pd.Categorical(s)
        m = sparse.csr_matrix((np.ones(len(d)), (np.arange(len(d)), c.codes)), shape=(len(d), len(c.categories)))
        partes.append(m[:, 1:] if nom != "lab" else m)  # lab hace de intercepto
        nombres += [f"{nom}={x}" for x in (c.categories[1:] if nom != "lab" else c.categories)]
    x = np.column_stack([np.log10(d["max5_af"]) + 3, np.log10(d["AF_exomes_total"].clip(lower=1e-7)) + 3])  # centradas en AF = 0,1 %
    return sparse.hstack(partes + [sparse.csr_matrix(x)]).tocsr(), nombres + ["log10_AF_max", "log10_AF_global"]


def modelo(d, con_grupo=False, boot=B):
    X, nombres = matriz(d, con_grupo)
    y = d["vus"].to_numpy()
    m = LogisticRegression(C=1e4, fit_intercept=False, solver="lbfgs", max_iter=2000, tol=1e-5, warm_start=True)
    m.fit(X, y)
    co = m.coef_[0].copy()
    bm, bg = co[-2], co[-1]
    gen = pd.factorize(d["gene_name"])[0]
    G = gen.max() + 1
    reps = []
    for _ in range(boot):
        w = np.bincount(RNG.integers(0, G, G), minlength=G)[gen].astype(float)
        m.coef_ = co.reshape(1, -1).copy()  # arranque en caliente desde el ajuste completo
        m.fit(X, y, sample_weight=w)
        c = m.coef_[0]
        reps.append((c[-2], c[-1], c[-2] / (c[-2] + c[-1])))
    reps = np.array(reps)
    q = lambda v: [round(float(np.percentile(v, 2.5)), 2), round(float(np.percentile(v, 97.5)), 2)]
    out = {"n_envios": int(len(d)), "b_AF_max": round(float(bm), 2), "b_AF_max_IC95": q(reps[:, 0]),
           "b_AF_global": round(float(bg), 2), "b_AF_global_IC95": q(reps[:, 1]),
           "alfa_peso_AF_max": round(float(bm / (bm + bg)), 2), "alfa_IC95": q(reps[:, 2])}
    if con_grupo:
        out["coef_grupo_vs_AFR"] = {n.split("=")[1]: round(float(c), 2) for n, c in zip(nombres, co) if n.startswith("grupo=")}
    print(json.dumps(out, ensure_ascii=False), flush=True)
    return out


def analizar(e, boot_main=B, boot_sub=40):
    """e: tabla por envio. Devuelve el diccionario de resultados del modelo de frecuencias."""
    e = e[e["clase_envio"].isin(["VUS", "B_LB"])].copy()
    e["vus"] = (e["clase_envio"] == "VUS").astype(int)
    d = e[(e["max5_af"] >= 1e-4) & (e["max5_af"] < 1e-2)].reset_index(drop=True)
    res = {"conjunto": "envíos VUS o B/LB con AF máxima 0,01-1 %", "bootstrap_por_gen": {"modelo_completo": boot_main, "subconjuntos": boot_sub}}
    res["todos"] = modelo(d, boot=boot_main)
    res["todos_con_efecto_de_grupo"] = modelo(d, con_grupo=True, boot=boot_sub)
    res["por_periodo_de_evaluacion"] = {}
    for nom, lo, hi in [("hasta 2019", 0, 2019), ("2020-2022", 2020, 2022), ("2023-2026", 2023, 2026)]:
        res["por_periodo_de_evaluacion"][nom] = modelo(d[(d["anio"] >= lo) & (d["anio"] <= hi)].reset_index(drop=True), boot=boot_sub)
    res["por_laboratorio"] = {}
    for lab in d["lab"].value_counts().index[:7]:
        res["por_laboratorio"][lab] = modelo(d[d["lab"] == lab].reset_index(drop=True), boot=boot_sub)
    res["por_grupo"] = {}
    for pop in ("nfe", "afr", "eas", "amr", "sas"):
        res["por_grupo"][pop.upper()] = modelo(d[d["dom5_pop"] == pop].reset_index(drop=True), boot=boot_sub)
    return res


def main():
    res = analizar(pd.read_parquet(CV / "envios_cruce.parquet"))
    (ROOT / "results" / "exp2_envios_frecuencia_ampliado.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()
