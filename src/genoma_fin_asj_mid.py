"""Genoma completo: por qué las variantes «de máximo NFE» que son aún más frecuentes en FIN, ASJ o MID son casi
siempre benignas.

Con la definición anterior (grupo de AF máxima entre 5 grupos), el 41,3 % de los envíos de la banda asignados a NFE
eran de variantes aún más frecuentes en finlandeses (FIN), asquenazíes (ASJ) u Oriente Medio (MID), y eran VUS
el 8,5-12,5 % de esos envíos frente al 21,0 % del resto de NFE (sección 13.3 del informe). Aquí se describe en qué se
diferencian de las demás variantes de máximo NFE y se comprueba qué lo explica.

Población: envíos VUS o B/LB con AF máxima entre los 5 grupos en 0,1-1 % y ese máximo en NFE (definición anterior).
Categorías: «FIN», «ASJ», «MID» = el grupo, entre esos tres, con la AF más alta, si supera a la de NFE; «resto de NFE»
= las demás (son las de máximo NFE de la definición corregida).

1. Descripción por categoría: AF en NFE, AF máxima real (entre los 8 grupos), AF global, alelos y homocigotos
   observados (total, en NFE y en el grupo de máximo), consecuencia, envíos por variante, qué muestran el `grpmax` y la
   FAF95 máxima de gnomAD (que no cuentan FIN ni ASJ).
2. OR de Mantel-Haenszel de VUS frente al resto de NFE (IC95 por remuestreo de genes), con estratos:
   a. laboratorio x consecuencia x sub-banda de AF en NFE (a igual AF en NFE: la comparación de la definición anterior);
   b. laboratorio x consecuencia x sub-banda de AF máxima real (a igual frecuencia más alta);
   c. a + homocigotos observados (4 tramos);
   d. b + homocigotos observados (4 tramos).

Entradas: envios.parquet (definición anterior; en cache/genoma/ o en la carpeta de la variable de entorno
          ANCESTRIA_CACHE_GENOMA), results/genoma_cruce.parquet, cache/genoma/gnomad_exomes_nhom_chr*.parquet
Salida:   results/genoma_fin_asj_mid.json (valores sin redondear)
Uso:      python -m src.genoma_fin_asj_mid
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
GEN = ROOT / "cache" / "genoma"
# Cachés intermedias (gnomad_exomes_chr*.parquet, clinvar_snv.parquet, envios.parquet): por defecto en cache/genoma;
# si están en otra carpeta (p. ej., un disco externo), se indica con la variable de entorno ANCESTRIA_CACHE_GENOMA.
CACHE_GENOMA = Path(os.environ.get("ANCESTRIA_CACHE_GENOMA", ROOT / "cache" / "genoma"))
OUT = ROOT / "results"
TRES = ("fin", "asj", "mid")
B = 200
RNG = np.random.default_rng(2026)


def cargar():
    arch = GEN / "envios.parquet" if (GEN / "envios.parquet").exists() else CACHE_GENOMA / "envios.parquet"
    cols = ["lab", "clase_envio", "chrom", "pos_1based", "ref", "alt", "gene_name", "cons", "dom5_pop", "max5_af",
            "AF_exomes_total", "grpmax", "AF_grpmax", "fafmax_faf95_max", "fafmax_faf95_max_gen_anc"]
    e = pd.read_parquet(arch, columns=cols, filters=[("max5_af", ">=", 1e-3), ("max5_af", "<", 1e-2)])
    e = e[e["clase_envio"].isin(["VUS", "B_LB"]) & (e["dom5_pop"] == "nfe")].copy()
    e["vus"] = (e["clase_envio"] == "VUS").astype(int)
    e["vkey"] = e["chrom"] + ":" + e["pos_1based"].astype(str) + e["ref"] + ">" + e["alt"]
    e["nsub"] = e.groupby("vkey")["vus"].transform("size")  # envíos VUS o B/LB de la variante (todas están en la banda)

    cr = pd.read_parquet(OUT / "genoma_cruce.parquet",
                         columns=["chrom", "pos", "ref", "alt", "AC", "AN", "AF_nfe", "AF_fin", "AF_asj", "AF_mid", "AN_fin", "AN_asj", "AN_mid"])
    cr["vkey"] = cr["chrom"] + ":" + cr["pos"].astype(str) + cr["ref"] + ">" + cr["alt"]
    cr = cr.drop_duplicates("vkey").set_index("vkey")
    for c in ("AC", "AF_nfe", "AF_fin", "AF_asj", "AF_mid", "AN_fin", "AN_asj", "AN_mid"):
        e[c] = e["vkey"].map(cr[c]).to_numpy()

    arch_nh = sorted(GEN.glob("gnomad_exomes_nhom_chr*.parquet"))
    if len(arch_nh) != 22:
        raise SystemExit(f"faltan archivos de homocigotos: hay {len(arch_nh)} de 22")
    nh = pd.concat([pd.read_parquet(a, columns=["chrom", "pos", "ref", "alt", "nhomalt", "nhomalt_nfe", "nhomalt_fin", "nhomalt_asj", "nhomalt_mid"])
                    for a in arch_nh], ignore_index=True)
    nh["vkey"] = nh["chrom"] + ":" + nh["pos"].astype(str) + nh["ref"] + ">" + nh["alt"]
    nh = nh.drop_duplicates("vkey").set_index("vkey")
    for c in ("nhomalt", "nhomalt_nfe", "nhomalt_fin", "nhomalt_asj", "nhomalt_mid"):
        e[c] = e["vkey"].map(nh[c]).to_numpy()

    otros = e[["AF_fin", "AF_asj", "AF_mid"]]
    e["otros3"] = otros.max(axis=1)
    e["cat"] = np.where(e["otros3"] > e["max5_af"], otros.idxmax(axis=1).str[3:], "resto_nfe")  # mismo criterio que src.genoma_definiciones
    e["af_real"] = np.maximum(e["max5_af"], e["otros3"].fillna(0))
    e["sb_nfe"] = np.floor(4 * np.log10(e["max5_af"])).astype(int)
    e["sb_real"] = np.floor(4 * np.log10(e["af_real"])).astype(int)
    e["nhom4"] = pd.cut(e["nhomalt"], [-1, 0, 2, 9, 1e12], labels=["0", "1-2", "3-9", ">=10"]).astype(str)
    e["nhom_max"] = np.select([e["cat"] == g for g in TRES], [e[f"nhomalt_{g}"] for g in TRES], default=e["nhomalt_nfe"])
    sin = {c: int(e[c].isna().sum()) for c in ("AC", "AF_fin", "nhomalt")}
    return e.reset_index(drop=True), {"archivo_de_envios": arch.name, "envios_sin_dato": sin}


def mh(df, estratos):
    """OR de Mantel-Haenszel (g=1 frente a g=0; desenlace vus), IC95 por remuestreo de genes. Sin redondear."""
    k = df.groupby(estratos, observed=True).ngroup().to_numpy()
    gen = pd.factorize(df["gene_name"])[0]
    cel = pd.DataFrame({"k": k, "gen": gen,
                        "a": (df["g"] == 1) & (df["vus"] == 1), "b": (df["g"] == 1) & (df["vus"] == 0),
                        "c": (df["g"] == 0) & (df["vus"] == 1), "d": (df["g"] == 0) & (df["vus"] == 0)})
    cel = cel.groupby(["gen", "k"], as_index=False)[["a", "b", "c", "d"]].sum()
    K, G = int(k.max()) + 1, int(gen.max()) + 1
    kk, gg = cel["k"].to_numpy(), cel["gen"].to_numpy()
    M = cel[["a", "b", "c", "d"]].to_numpy(float)

    def calc(w):
        t = np.stack([np.bincount(kk, weights=M[:, j] * w, minlength=K) for j in range(4)], axis=1)
        a, b, c, d = t.T
        n = a + b + c + d
        ok = ((a + b) > 0) & ((c + d) > 0) & ((a + c) > 0) & ((b + d) > 0)
        num, den = (a[ok] * d[ok] / n[ok]).sum(), (b[ok] * c[ok] / n[ok]).sum()
        return (num / den if den > 0 else np.nan), n[ok].sum(), (a + b)[ok].sum(), (a + b).sum()

    est, n_env, n_g1, n_g1_tot = calc(np.ones(len(cel)))
    boots = np.array([calc(np.bincount(RNG.integers(0, G, G), minlength=G).astype(float)[gg])[0] for _ in range(B)])
    boots = boots[np.isfinite(boots)]
    return {"OR": float(est), "IC95": [float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))],
            "envios_en_estratos_con_los_dos_grupos": int(n_env),
            "fraccion_del_grupo_en_esos_estratos": float(n_g1 / n_g1_tot)}


def describir(t):
    q = lambda s: float(s.median())
    con = lambda s: float((s >= 1).mean())
    return {
        "envios": int(len(t)), "variantes": int(t["vkey"].nunique()), "genes": int(t["gene_name"].nunique()),
        "VUS_%": 100 * float(t["vus"].mean()),
        "mediana_AF_NFE_%": 100 * q(t["max5_af"]), "mediana_AF_maxima_real_%": 100 * q(t["af_real"]),
        "mediana_razon_AF_maxima_real_entre_AF_NFE": q(t["af_real"] / t["max5_af"]),
        "AF_maxima_real_>=1%_fraccion": float((t["af_real"] >= 1e-2).mean()),
        "AF_maxima_real_>=5%_fraccion": float((t["af_real"] >= 5e-2).mean()),
        "mediana_AF_global_%": 100 * q(t["AF_exomes_total"]),
        "mediana_alelos_observados": q(t["AC"]),
        "mediana_homocigotos_total": q(t["nhomalt"]), "con_algun_homocigoto": con(t["nhomalt"]),
        "mediana_homocigotos_NFE": q(t["nhomalt_nfe"]), "con_algun_homocigoto_NFE": con(t["nhomalt_nfe"]),
        "mediana_homocigotos_en_el_grupo_de_maximo": q(t["nhom_max"]), "con_algun_homocigoto_en_el_grupo_de_maximo": con(t["nhom_max"]),
        "mediana_envios_por_variante": q(t["nsub"]), "media_envios_por_variante": float(t["nsub"].mean()),
        "consecuencia_%": {str(k): 100 * float(x) for k, x in t["cons"].value_counts(normalize=True).items()},
        "VUS_%_por_consecuencia": {str(k): 100 * float(x) for k, x in t.groupby("cons")["vus"].mean().items()},
        "VUS_%_por_subbanda_AF_NFE": {str(k): 100 * float(x) for k, x in t.groupby("sb_nfe")["vus"].mean().items()},
        "reparto_por_subbanda_AF_NFE": {str(k): float(x) for k, x in t["sb_nfe"].value_counts(normalize=True).sort_index().items()},
        "grpmax_de_gnomAD": {str(k): float(x) for k, x in t["grpmax"].value_counts(normalize=True).items()},
        "grupo_de_FAF95_maxima_de_gnomAD": {str(k): float(x) for k, x in t["fafmax_faf95_max_gen_anc"].value_counts(normalize=True).items()},
        "mediana_AF_grpmax_%": 100 * q(t["AF_grpmax"]), "mediana_FAF95_maxima_%": 100 * q(t["fafmax_faf95_max"]),
    }


def main():
    e, info = cargar()
    res = {"poblacion": "envíos VUS o B/LB con AF máxima entre 5 grupos en 0,1-1 % y máximo en NFE (definición anterior)",
           "bootstrap_por_gen": B, "semilla": 2026, **info, "descripcion": {}, "OR_frente_al_resto_de_NFE": {}}
    res["reparto_%"] = {k: 100 * float(x) for k, x in e["cat"].value_counts(normalize=True).items()}
    for c, t in e.groupby("cat"):
        res["descripcion"][c] = describir(t)
    res["descripcion"]["fin_asj_mid_juntas"] = describir(e[e["cat"] != "resto_nfe"])
    print(json.dumps({c: {k: v for k, v in d.items() if not isinstance(v, dict)} for c, d in res["descripcion"].items()}, ensure_ascii=False, indent=1), flush=True)

    estratos = {"a_lab_x_cons_x_subbanda_AF_NFE": ["lab", "cons", "sb_nfe"],
                "b_lab_x_cons_x_subbanda_AF_maxima_real": ["lab", "cons", "sb_real"],
                "c_a_mas_homocigotos": ["lab", "cons", "sb_nfe", "nhom4"],
                "d_b_mas_homocigotos": ["lab", "cons", "sb_real", "nhom4"]}
    for c in TRES + ("fin_asj_mid_juntas",):
        sel = e[e["cat"].isin(TRES if c == "fin_asj_mid_juntas" else (c,)) | (e["cat"] == "resto_nfe")]
        sel = sel.assign(g=(sel["cat"] != "resto_nfe").astype(int))
        res["OR_frente_al_resto_de_NFE"][c] = {n: mh(sel, s) for n, s in estratos.items()}
        print(c, json.dumps({n: [round(r["OR"], 3), [round(x, 3) for x in r["IC95"]], round(r["fraccion_del_grupo_en_esos_estratos"], 3)]
                             for n, r in res["OR_frente_al_resto_de_NFE"][c].items()}), flush=True)
    (OUT / "genoma_fin_asj_mid.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print("TERMINADO", flush=True)


if __name__ == "__main__":
    main()
