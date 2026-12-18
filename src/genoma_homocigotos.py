"""Genoma completo, paso 7: homocigotos OBSERVADOS en gnomAD (nhomalt) y exceso de VUS dentro de laboratorio.

Complementa a src.genoma_mecanismo (que ya añade el recuento observado en 4 tramos) con tres comprobaciones,
todas en la banda de AF máxima de 0,1-1 %:

1. Coherencia del dato leído: suma por grupo <= total, y 2 x homocigotos <= alelos.
2. Sensibilidad de la comparación entre grupos a cómo se agrupa el recuento: 4 tramos, 7 tramos, tramos de una
   década del número de alelos en gnomAD (misma finura que los 4 tramos), y ambos a la vez.
3. Dentro de cada grupo: a igual laboratorio, consecuencia, sub-banda de AF máxima y sub-banda de AF global,
   ¿son VUS más a menudo las variantes SIN homocigotos observados? (OR > 1 = sí)

Entradas: cache/genoma/envios[_max8].parquet, cache/genoma/gnomad_exomes_nhom_chr*.parquet, results/genoma_cruce.parquet
Salida:   results/genoma_homocigotos[_max8].json
Uso: python -m src.genoma_homocigotos [max8]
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
BANDA = [("max5_af", ">=", 1e-3), ("max5_af", "<", 1e-2)]
B = 500


def cargar():
    cols = ["lab", "clase_envio", "chrom", "pos_1based", "ref", "alt", "gene_name", "cons", "dom5_pop", "max5_af", "AF_exomes_total"]
    e = pd.read_parquet(GEN / f"envios{SUF}.parquet", columns=cols, filters=BANDA)
    e = e[e["clase_envio"].isin(["VUS", "B_LB"])].copy()
    e["vus"] = (e["clase_envio"] == "VUS").astype(int)
    e["sb"] = np.floor(4 * np.log10(e["max5_af"])).astype(int)
    e["sbg"] = np.floor(4 * np.log10(e["AF_exomes_total"].clip(lower=1e-9))).astype(int)
    e["vkey"] = e["chrom"] + ":" + e["pos_1based"].astype(str) + e["ref"] + ">" + e["alt"]
    arch = sorted(GEN.glob("gnomad_exomes_nhom_chr*.parquet"))
    if len(arch) != 22:
        raise SystemExit(f"faltan archivos de homocigotos: hay {len(arch)} de 22")
    nh = pd.concat([pd.read_parquet(a) for a in arch], ignore_index=True)
    nh["vkey"] = nh["chrom"] + ":" + nh["pos"].astype(str) + nh["ref"] + ">" + nh["alt"]
    nh = nh.drop_duplicates("vkey").set_index("vkey")
    cr = pd.read_parquet(OUT / "genoma_cruce.parquet", columns=["chrom", "pos", "ref", "alt", "AC", "max5_af"], filters=BANDA)
    cr["vkey"] = cr["chrom"] + ":" + cr["pos"].astype(str) + cr["ref"] + ">" + cr["alt"]
    cr = cr.drop_duplicates("vkey").set_index("vkey")
    e["nhom"] = e["vkey"].map(nh["nhomalt"]).to_numpy()
    e["AC"] = e["vkey"].map(cr["AC"]).to_numpy()
    # homocigotos observados en el propio grupo de AF máxima
    propio = np.full(len(e), np.nan)
    for g in ("nfe", "afr", "amr", "eas", "sas"):
        m = (e["dom5_pop"] == g).to_numpy()
        propio[m] = e.loc[m, "vkey"].map(nh[f"nhomalt_{g}"]).to_numpy()
    e["nhom_propio"] = propio
    # coherencia del dato, sobre las variantes de la banda
    v = nh.loc[nh.index.intersection(pd.Index(e["vkey"].unique()))]
    suma = v[[f"nhomalt_{g}" for g in GRUPOS]].sum(axis=1)
    ac = cr["AC"].reindex(v.index)
    coherencia = {"variantes_en_banda": int(len(v)), "envios_sin_dato": int(e["nhom"].isna().sum()),
                  "suma_por_grupo_mayor_que_total": int((suma > v["nhomalt"]).sum()),
                  "dos_por_homocigotos_mayor_que_alelos": int((2 * v["nhomalt"] > ac).sum()),
                  "variantes_sin_recuento_de_alelos": int(ac.isna().sum())}
    e = e[e["nhom"].notna() & e["AC"].notna()].copy()
    e["nhom4"] = pd.cut(e["nhom"], [-1, 0, 2, 9, 1e12], labels=["0", "1-2", "3-9", ">=10"]).astype(str)
    e["nhom7"] = pd.cut(e["nhom"], [-1, 0, 1, 2, 4, 9, 19, 1e12], labels=["0", "1", "2", "3-4", "5-9", "10-19", ">=20"]).astype(str)
    e["ac_dec"] = np.floor(np.log10(e["AC"].clip(lower=1))).astype(int)
    return e, coherencia


def main():
    A.B = B
    e, coherencia = cargar()
    res = {"banda": "AF máxima 0,1-1 %", "definicion": "máximo entre 8 grupos" if SUF else "máximo entre 5 grupos",
           "bootstrap_por_gen": B, "n_envios": int(len(e)), "coherencia_del_dato": coherencia,
           "por_grupo": {}, "entre_grupos": {}, "dentro_de_grupo_sin_vs_con_homocigotos": {}}
    print(json.dumps(coherencia, ensure_ascii=False), flush=True)
    for p, t in e.groupby("dom5_pop"):
        res["por_grupo"][p] = {
            "envios": int(len(t)),
            "homocigotos_mediana": float(t["nhom"].median()), "homocigotos_media": round(float(t["nhom"].mean()), 2),
            "reparto_por_tramo": {k: round(float(x), 3) for k, x in t["nhom4"].value_counts(normalize=True).sort_index().items()},
            "frac_vus_por_tramo": {k: round(float(x), 4) for k, x in t.groupby("nhom4")["vus"].mean().sort_index().items()},
            "fraccion_con_homocigotos_en_el_propio_grupo": round(float((t["nhom_propio"] >= 1).mean()), 3)}
    for pop in OTRAS:
        x = e[e["dom5_pop"].isin([pop, "nfe"])].assign(g=lambda t: (t["dom5_pop"] == pop).astype(int))
        c = {"laboratorio_x_cons_x_subbanda": A.mh_boot(x, ["lab", "cons", "sb"]),
             "mas_homocigotos_4_tramos": A.mh_boot(x, ["lab", "cons", "sb", "nhom4"]),
             "mas_homocigotos_7_tramos": A.mh_boot(x, ["lab", "cons", "sb", "nhom7"]),
             "mas_decada_de_alelos": A.mh_boot(x, ["lab", "cons", "sb", "ac_dec"]),
             "mas_decada_de_alelos_y_homocigotos_4_tramos": A.mh_boot(x, ["lab", "cons", "sb", "ac_dec", "nhom4"])}
        res["entre_grupos"][f"{pop.upper()}_vs_NFE"] = c
        print(pop, json.dumps(c, ensure_ascii=False), flush=True)
    # g = 1 si la variante NO tiene homocigotos observados
    y = e.assign(g=lambda t: (t["nhom"] == 0).astype(int))
    estr = ["lab", "cons", "sb", "sbg"]
    for p in ("nfe", "afr", "amr", "eas", "sas"):
        res["dentro_de_grupo_sin_vs_con_homocigotos"][p] = A.mh_boot(y[y["dom5_pop"] == p], estr)
        print(p, "sin frente a con", json.dumps(res["dentro_de_grupo_sin_vs_con_homocigotos"][p], ensure_ascii=False), flush=True)
    res["dentro_de_grupo_sin_vs_con_homocigotos"]["todos_estratificando_por_grupo"] = A.mh_boot(y, estr + ["dom5_pop"])
    (OUT / f"genoma_homocigotos{SUF}.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print("TERMINADO", flush=True)


if __name__ == "__main__":
    main()
