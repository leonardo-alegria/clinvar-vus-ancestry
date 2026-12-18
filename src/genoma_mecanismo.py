"""Genoma completo, paso 6: ¿qué recuento absoluto absorbe el exceso de VUS dentro de laboratorio?

A igual AF en el grupo de máxima frecuencia, una variante de un grupo con pocas muestras en gnomAD tiene menos
alelos observados en total (AF global) y menos homocigotos esperados. Aquí se añade cada una de esas cantidades
a los estratos de Mantel-Haenszel (laboratorio x consecuencia x sub-banda de AF máxima), banda de 0,1-1 %.

- AF global: sub-bandas de un cuarto de década de la AF en todos los exomas (proporcional al recuento de alelos).
- Homocigotos esperados: suma sobre los 8 grupos de (AN_g / 2) x AF_g^2 (Hardy-Weinberg); NO es el recuento observado.

Entradas: cache/genoma/envios[_max8].parquet, results/genoma_cruce.parquet
Salida:   results/genoma_mecanismo[_max8].json
Uso: python -m src.genoma_mecanismo [max8]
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
SUF = "_max8" if "max8" in sys.argv[1:] else ""
GRUPOS = ("nfe", "afr", "amr", "eas", "sas", "fin", "asj", "mid")
OTRAS = ("amr", "afr", "eas", "sas")
B = 500


def main():
    A.B = B
    e = pd.read_parquet(GEN / f"envios{SUF}.parquet")
    e = e[e["clase_envio"].isin(["VUS", "B_LB"]) & (e["max5_af"] >= 1e-3) & (e["max5_af"] < 1e-2)].copy()
    e["vus"] = (e["clase_envio"] == "VUS").astype(int)
    e["sb"] = np.floor(4 * np.log10(e["max5_af"])).astype(int)
    e["sbg"] = np.floor(4 * np.log10(e["AF_exomes_total"].clip(lower=1e-9))).astype(int)
    e["vkey"] = e["chrom"] + ":" + e["pos_1based"].astype(str) + e["ref"] + ">" + e["alt"]
    cols = ["chrom", "pos", "ref", "alt", "AC"] + [f"{k}_{g}" for g in GRUPOS for k in ("AN", "AF")]
    cr = pd.read_parquet(OUT / "genoma_cruce.parquet", columns=cols)
    cr["ehom"] = sum(cr[f"AN_{g}"] / 2 * cr[f"AF_{g}"] ** 2 for g in GRUPOS)
    cr["vkey"] = cr["chrom"] + ":" + cr["pos"].astype(str) + cr["ref"] + ">" + cr["alt"]
    cr = cr.set_index("vkey")
    e["ehom"] = e["vkey"].map(cr["ehom"]).to_numpy()
    e["AC"] = e["vkey"].map(cr["AC"]).to_numpy()
    e["ehom_g"] = pd.cut(e["ehom"], [-1, 0.1, 0.5, 2, 10, 1e12], labels=["<0,1", "0,1-0,5", "0,5-2", "2-10", ">=10"]).astype(str)
    res = {"banda": "AF máxima 0,1-1 %", "definicion": "máximo entre 8 grupos" if SUF else "máximo entre 5 grupos", "bootstrap_por_gen": B,
           "n_envios": int(len(e)),
           "mediana_por_grupo": {p: {"AF_global": float(t["AF_exomes_total"].median()), "alelos_en_gnomAD": float(t["AC"].median()),
                                     "homocigotos_esperados": round(float(t["ehom"].median()), 3),
                                     "fraccion_con_1_o_mas_homocigotos_esperados": round(float((t["ehom"] >= 1).mean()), 3)}
                                 for p, t in e.groupby("dom5_pop")},
           "comparaciones": {}}
    for pop in OTRAS:
        x = e[e["dom5_pop"].isin([pop, "nfe"])].assign(g=lambda t: (t["dom5_pop"] == pop).astype(int))
        res["comparaciones"][f"{pop.upper()}_vs_NFE"] = {
            "laboratorio_x_cons_x_subbanda": A.mh_boot(x, ["lab", "cons", "sb"]),
            "mas_homocigotos_esperados": A.mh_boot(x, ["lab", "cons", "sb", "ehom_g"]),
            "mas_AF_global": A.mh_boot(x, ["lab", "cons", "sb", "sbg"]),
            "mas_AF_global_y_homocigotos_esperados": A.mh_boot(x, ["lab", "cons", "sb", "sbg", "ehom_g"]),
        }
        print(pop, json.dumps(res["comparaciones"][f"{pop.upper()}_vs_NFE"], ensure_ascii=False), flush=True)
    # Homocigotos OBSERVADOS (segunda pasada de gnomAD: GENOMA_CAMPOS=nhom python -m src.genoma_gnomad todos)
    arch = sorted(GEN.glob("gnomad_exomes_nhom_chr*.parquet"))
    if len(arch) == 22:
        nh = pd.concat([pd.read_parquet(a, columns=["chrom", "pos", "ref", "alt", "nhomalt"]) for a in arch], ignore_index=True)
        nh["vkey"] = nh["chrom"] + ":" + nh["pos"].astype(str) + nh["ref"] + ">" + nh["alt"]
        e["nhom"] = e["vkey"].map(nh.drop_duplicates("vkey").set_index("vkey")["nhomalt"]).to_numpy()
        res["homocigotos_observados"] = {"envios_sin_dato": int(e["nhom"].isna().sum()), "por_grupo": {}}
        e = e[e["nhom"].notna()].copy()
        e["nhom_g"] = pd.cut(e["nhom"], [-1, 0, 2, 9, 1e12], labels=["0", "1-2", "3-9", ">=10"]).astype(str)
        for p, t in e.groupby("dom5_pop"):
            res["homocigotos_observados"]["por_grupo"][p] = {
                "mediana": float(t["nhom"].median()), "fraccion_con_1_o_mas": round(float((t["nhom"] >= 1).mean()), 3),
                "frac_vus_sin_homocigotos": round(float(t.loc[t["nhom"] == 0, "vus"].mean()), 4),
                "frac_vus_con_1_o_mas": round(float(t.loc[t["nhom"] >= 1, "vus"].mean()), 4),
                "correlacion_con_esperados_log": round(float(np.corrcoef(np.log10(t["nhom"] + 0.1), np.log10(t["ehom"] + 0.1))[0, 1]), 3)}
        for pop in OTRAS:
            x = e[e["dom5_pop"].isin([pop, "nfe"])].assign(g=lambda t: (t["dom5_pop"] == pop).astype(int))
            c = res["comparaciones"][f"{pop.upper()}_vs_NFE"]
            c["mas_homocigotos_observados"] = A.mh_boot(x, ["lab", "cons", "sb", "nhom_g"])
            c["solo_variantes_sin_homocigotos_observados"] = A.mh_boot(x[x["nhom"] == 0], ["lab", "cons", "sb"])
            c["solo_variantes_con_homocigotos_observados"] = A.mh_boot(x[x["nhom"] >= 1], ["lab", "cons", "sb"])
            print(pop, "observados", json.dumps({k: c[k] for k in list(c)[-3:]}, ensure_ascii=False), flush=True)
    (OUT / f"genoma_mecanismo{SUF}.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print("TERMINADO", flush=True)


if __name__ == "__main__":
    main()
