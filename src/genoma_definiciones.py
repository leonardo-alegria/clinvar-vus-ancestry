"""Genoma completo, paso 7: sensibilidad del exceso de VUS a la definición del grupo de máxima frecuencia.

gnomAD v4.1 da frecuencias de 8 grupos. El análisis original solo miraba 5 (NFE, AMR, AFR, EAS, SAS). Muchas variantes
«de máximo NFE» son en realidad más frecuentes en finlandeses (FIN), asquenazíes (ASJ) u Oriente Medio (MID), y esas
variantes casi siempre están clasificadas como benignas. Aquí se repite el OR de Mantel-Haenszel dentro de laboratorio
(laboratorio x consecuencia x sub-banda de AF; banda de 0,1-1 %) con cinco definiciones.

Entradas: cache/genoma/envios.parquet, results/genoma_cruce.parquet
Salida:   results/genoma_definiciones.json
Uso: python -m src.genoma_definiciones
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import src.exp2_envios_analisis as A  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
GEN = ROOT / "cache" / "genoma"
OUT = ROOT / "results"
CINCO = ["nfe", "afr", "amr", "eas", "sas"]
OTRAS = ("amr", "afr", "eas", "sas")
B = 500


def comparar(x):
    out = {"n_envios": int(len(x)), "n_por_grupo": {k: int(v) for k, v in x.groupby("dom5_pop").size().items()},
           "frac_vus_cruda": x.groupby("dom5_pop")["vus"].mean().round(4).to_dict()}
    for pop in OTRAS:
        y = x[x["dom5_pop"].isin([pop, "nfe"])].assign(g=lambda t: (t["dom5_pop"] == pop).astype(int))
        out[f"{pop.upper()}_vs_NFE"] = A.mh_boot(y, ["lab", "cons", "sb"])
    return out


def main():
    A.B = B
    e = pd.read_parquet(GEN / "envios.parquet")
    e = e[e["clase_envio"].isin(["VUS", "B_LB"])].copy()
    e["vus"] = (e["clase_envio"] == "VUS").astype(int)
    e["vkey"] = e["chrom"] + ":" + e["pos_1based"].astype(str) + e["ref"] + ">" + e["alt"]
    cr = pd.read_parquet(OUT / "genoma_cruce.parquet", columns=["chrom", "pos", "ref", "alt", "AF_fin", "AF_asj", "AF_mid"])
    cr["vkey"] = cr["chrom"] + ":" + cr["pos"].astype(str) + cr["ref"] + ">" + cr["alt"]
    cr = cr.set_index("vkey")
    for g in ("fin", "asj", "mid"):
        e[f"AF_{g}"] = e["vkey"].map(cr[f"AF_{g}"]).to_numpy()
    e["otros3"] = e[["AF_fin", "AF_asj", "AF_mid"]].max(axis=1)
    e["cual"] = np.where(e["otros3"] > e["max5_af"], e[["AF_fin", "AF_asj", "AF_mid"]].idxmax(axis=1).str[3:], "ninguno")
    e["sb"] = np.floor(4 * np.log10(e["max5_af"].clip(lower=1e-9))).astype(int)
    b = e[(e["max5_af"] >= 1e-3) & (e["max5_af"] < 1e-2)]
    res = {"banda": "0,1-1 % en la frecuencia que usa cada definición", "bootstrap_por_gen": B, "definiciones": {}}
    # descripción del problema: envíos cuya variante es más frecuente en FIN, ASJ o MID que en los cinco grupos
    res["envios_con_AF_mayor_en_FIN_ASJ_MID"] = {
        "fraccion_por_grupo": b.groupby("dom5_pop").apply(lambda t: round(float((t["cual"] != "ninguno").mean()), 4)).to_dict(),
        "reparto_en_NFE": b[b["dom5_pop"] == "nfe"]["cual"].value_counts(normalize=True).round(4).to_dict(),
        "frac_vus_por_grupo_y_grupo_mayor": {p: t.groupby("cual")["vus"].mean().round(4).to_dict() for p, t in b.groupby("dom5_pop")},
        "n_por_grupo_y_grupo_mayor": {p: {k: int(v) for k, v in t.groupby("cual").size().items()} for p, t in b.groupby("dom5_pop")}}
    d = res["definiciones"]
    d["1_maximo_entre_5_grupos"] = comparar(b)
    d["2_maximo_entre_8_grupos"] = comparar(b[b["cual"] == "ninguno"])
    d["3_estricta_AF_menor_de_0,1%_en_FIN_ASJ_MID"] = comparar(b[b["otros3"] < 1e-3])
    g = e[e["grpmax"].isin(CINCO) & (e["AF_grpmax"] >= 1e-3) & (e["AF_grpmax"] < 1e-2)].copy()
    g["dom5_pop"], g["sb"] = g["grpmax"], np.floor(4 * np.log10(g["AF_grpmax"])).astype(int)
    d["4_grpmax_de_gnomAD"] = comparar(g)
    d["5_grpmax_de_gnomAD_y_maximo_entre_8"] = comparar(g[g["cual"] == "ninguno"])
    f = e[e["fafmax_faf95_max_gen_anc"].isin(CINCO) & (e["fafmax_faf95_max"] >= 1e-3) & (e["fafmax_faf95_max"] < 1e-2)].copy()
    f["dom5_pop"], f["sb"] = f["fafmax_faf95_max_gen_anc"], np.floor(4 * np.log10(f["fafmax_faf95_max"])).astype(int)
    d["6_FAF95_maxima_de_gnomAD"] = comparar(f)
    d["7_FAF95_maxima_de_gnomAD_y_maximo_entre_8"] = comparar(f[f["cual"] == "ninguno"])
    res["valores_de_grpmax_en_la_banda"] = {k: int(v) for k, v in b["grpmax"].value_counts().items()}
    (OUT / "genoma_definiciones.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    for k, v in d.items():
        print(k, v["n_envios"], {p: f"{v[p]['OR']} [{v[p]['IC95'][0]}-{v[p]['IC95'][1]}]" for p in v if p.endswith("_NFE")}, flush=True)
    print("TERMINADO", flush=True)


if __name__ == "__main__":
    main()
