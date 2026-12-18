"""Exp 2 ampliado, análisis por envío (paso 2): ¿persiste el exceso de VUS dentro de un mismo laboratorio?

Unidad: envío (variante x laboratorio) clasificado como VUS o B/LB. Grupo: ancestría de AF máxima (5 grupos).
- OR de Mantel-Haenszel frente a NFE con estratos cada vez más finos (consecuencia x sub-banda -> + laboratorio
  -> + quinquenio de evaluación). IC95 por remuestreo de genes (1 000 réplicas).
- OR dentro de cada laboratorio grande.
- Estandarización: fracción de VUS de cada grupo si tuviera la mezcla de laboratorios de NFE.
- Concordancia entre pares de laboratorios sobre las mismas variantes.

Uso: python -m src.exp2_envios_analisis
"""
from __future__ import annotations

import json
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
CV = ROOT / "cache" / "clinvar"
OUT = ROOT / "results"
OTRAS = ("amr", "afr", "eas", "sas")
B = 1000
RNG = np.random.default_rng(2026)
BANDAS = {"0,1-1 %": (1e-3, 1e-2), "0,01-0,1 %": (1e-4, 1e-3)}


def mh_boot(df, estratos):
    """OR MH (grupo g=1 frente a g=0; desenlace vus) con IC95 por remuestreo de genes."""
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
        return (num / den if den > 0 else np.nan), int(ok.sum()), int(n[ok].sum())

    est, n_estr, n_env = calc(np.ones(len(cel)))
    boots = []
    for _ in range(B):
        cuenta = np.bincount(RNG.integers(0, G, G), minlength=G).astype(float)
        boots.append(calc(cuenta[gg])[0])
    boots = np.array(boots)
    boots = boots[np.isfinite(boots)]
    return {"OR": round(float(est), 2), "IC95": [round(float(np.percentile(boots, 2.5)), 2), round(float(np.percentile(boots, 97.5)), 2)],
            "estratos_informativos": n_estr, "envios_en_estratos": n_env}


def analizar(e):
    """e: tabla por envio (variante x laboratorio). Devuelve el diccionario de resultados."""
    e = e[e["clase_envio"].isin(["VUS", "B_LB"])].copy()
    e["vus"] = (e["clase_envio"] == "VUS").astype(int)
    e["sb"] = np.floor(4 * np.log10(e["max5_af"].clip(lower=1e-9))).astype(int)
    e["y5"] = (e["anio"] // 5 * 5).astype("Int64")
    e["vkey"] = e["chrom"] + ":" + e["pos_1based"].astype(str) + e["ref"] + ">" + e["alt"]
    e["sbg"] = np.floor(4 * np.log10(e["AF_exomes_total"].clip(lower=1e-9))).astype(int)
    e["nsub"] = e.groupby("vkey")["vus"].transform("size")  # envíos VUS o B/LB de la variante
    res = {"bootstrap": B, "semilla": 2026, "bandas": {}}

    for banda, (lo, hi) in BANDAS.items():
        b = e[(e["max5_af"] >= lo) & (e["max5_af"] < hi)].copy()
        n_lab = b["lab"].value_counts()
        b["lab_g"] = b["lab"].where(b["lab"].map(n_lab) >= 200, "otros (<200 envíos)")
        r = {"n_envios": int(len(b)), "n_variantes": int(b["vkey"].nunique()), "n_laboratorios": int(b["lab"].nunique()),
             "frac_vus_cruda": b.groupby("dom5_pop")["vus"].mean().round(4).to_dict(),
             "n_por_grupo": b.groupby("dom5_pop").size().to_dict(), "comparaciones": {}, "por_laboratorio": {},
             "estandarizacion": {}}
        nfe = b[b["dom5_pop"] == "nfe"]
        w_nfe = nfe["lab_g"].value_counts(normalize=True)
        for pop in OTRAS:
            x = b[b["dom5_pop"].isin([pop, "nfe"])].assign(g=lambda t: (t["dom5_pop"] == pop).astype(int))
            xy = x.dropna(subset=["y5"])
            r["comparaciones"][f"{pop.upper()}_vs_NFE"] = {
                "cons_x_subbanda": mh_boot(x, ["cons", "sb"]),
                "laboratorio_x_cons_x_subbanda": mh_boot(x, ["lab", "cons", "sb"]),
                "laboratorio_x_cons_x_subbanda_x_quinquenio": mh_boot(xy, ["lab", "cons", "sb", "y5"]),
                "solo_pruebas_clinicas__laboratorio_x_cons_x_subbanda": mh_boot(x[x["metodo"] == "clinical testing"], ["lab", "cons", "sb"]),
                "variantes_con_un_solo_envio__laboratorio_x_cons_x_subbanda": mh_boot(x[x["nsub"] == 1], ["lab", "cons", "sb"]),
                "variantes_con_2_o_mas_envios__laboratorio_x_cons_x_subbanda": mh_boot(x[x["nsub"] >= 2], ["lab", "cons", "sb"]),
            }
            # estandarización directa a la mezcla de laboratorios de NFE
            g = b[b["dom5_pop"] == pop]
            f_lab = g.groupby("lab_g")["vus"].mean()
            comun = [l for l in w_nfe.index if l in f_lab.index]
            std = float((w_nfe[comun] * f_lab[comun]).sum() / w_nfe[comun].sum())
            obs, obs_nfe = float(g["vus"].mean()), float(nfe["vus"].mean())
            r["estandarizacion"][pop.upper()] = {
                "frac_vus_observada": round(obs, 4), "frac_vus_NFE": round(obs_nfe, 4),
                "frac_vus_con_mezcla_de_laboratorios_NFE": round(std, 4),
                "brecha_cruda_pp": round(100 * (obs - obs_nfe), 1), "brecha_estandarizada_pp": round(100 * (std - obs_nfe), 1),
                "porcentaje_de_brecha_explicado_por_mezcla": round(100 * (1 - (std - obs_nfe) / (obs - obs_nfe)), 0) if obs != obs_nfe else None,
            }
        if banda == "0,1-1 %":
            grandes = list(n_lab[n_lab >= 2000].index)
            for lab in grandes:
                bl = b[b["lab"] == lab]
                fila = {"n_envios": int(len(bl)), "frac_vus": round(float(bl["vus"].mean()), 3),
                        "frac_vus_por_grupo": bl.groupby("dom5_pop")["vus"].mean().round(3).to_dict(),
                        "cuota_de_envios_por_grupo": (bl.groupby("dom5_pop").size() / b.groupby("dom5_pop").size()).round(3).to_dict(),
                        "mediana_anio": float(bl["anio"].median()), "OR_frente_a_NFE": {}}
                for pop in OTRAS:
                    x = bl[bl["dom5_pop"].isin([pop, "nfe"])].assign(g=lambda t: (t["dom5_pop"] == pop).astype(int))
                    fila["OR_frente_a_NFE"][pop.upper()] = mh_boot(x, ["cons", "sb"])
                r["por_laboratorio"][lab] = fila
            # concordancia entre pares de laboratorios sobre las mismas variantes
            pares = {}
            piv = b[b["lab"].isin(grandes[:6])].groupby(["vkey", "lab"])["vus"].max().unstack("lab")
            for l1, l2 in combinations(grandes[:6], 2):
                p = piv[[l1, l2]].dropna()
                if len(p) < 100:
                    continue
                pares[f"{l1} | {l2}"] = {
                    "variantes_en_comun": int(len(p)), "concordancia": round(float((p[l1] == p[l2]).mean()), 3),
                    "primero_VUS_segundo_BLB": round(float(((p[l1] == 1) & (p[l2] == 0)).mean()), 3),
                    "primero_BLB_segundo_VUS": round(float(((p[l1] == 0) & (p[l2] == 1)).mean()), 3)}
            r["concordancia_entre_laboratorios"] = pares
            # a nivel de variante: ¿algún laboratorio la da por benigna?
            v = b.groupby(["vkey", "dom5_pop"]).agg(n=("vus", "size"), n_vus=("vus", "sum")).reset_index()
            v["solo_VUS"] = v["n_vus"] == v["n"]
            v["VUS_y_BLB"] = (v["n_vus"] > 0) & (v["n_vus"] < v["n"])
            r["variantes"] = {p: {"n": int(len(s)), "envios_por_variante": round(float(s["n"].mean()), 2),
                                  "un_solo_envio": round(float((s["n"] == 1).mean()), 3),
                                  "todas_VUS": round(float(s["solo_VUS"].mean()), 3),
                                  "discordante_VUS_y_BLB": round(float(s["VUS_y_BLB"].mean()), 3)}
                              for p, s in v.groupby("dom5_pop")}
        res["bandas"][banda] = r
    # ¿AF máxima o AF global? Conjunto amplio (AF máxima 0,01-1 %), siempre dentro de laboratorio x consecuencia
    w = e[(e["max5_af"] >= 1e-4) & (e["max5_af"] < 1e-2)]
    res["af_maxima_frente_a_global"] = {"conjunto": "AF máxima 0,01-1 %", "razon_mediana_AF_global_sobre_AF_maxima":
                                        (w["AF_exomes_total"] / w["max5_af"]).groupby(w["dom5_pop"]).median().round(3).to_dict()}
    for pop in OTRAS:
        x = w[w["dom5_pop"].isin([pop, "nfe"])].assign(g=lambda t: (t["dom5_pop"] == pop).astype(int))
        res["af_maxima_frente_a_global"][f"{pop.upper()}_vs_NFE"] = {
            "a_igual_AF_maxima": mh_boot(x, ["lab", "cons", "sb"]), "a_igual_AF_global": mh_boot(x, ["lab", "cons", "sbg"])}
    return res


def main():
    res = analizar(pd.read_parquet(CV / "envios_cruce.parquet"))
    (OUT / "exp2_envios_laboratorio_ampliado.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    main()
