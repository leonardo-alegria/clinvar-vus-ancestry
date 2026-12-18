"""Genoma completo, paso 4: controles adicionales y magnitud del efecto.

Entradas: cache/genoma/envios.parquet, cache/genoma/clinvar_snv.parquet, results/genoma_cruce.parquet
Salida:   results/genoma_controles.json

1. Controles pedidos por la revisión de literatura (banda 0,1-1 %, OR de Mantel-Haenszel frente a NFE):
   gen, número de envíos de la variante, genes con muchas variantes patogénicas, sin paneles de expertos.
2. Magnitud: envíos VUS «de más» si cada grupo tuviera la tasa de VUS de NFE a igual laboratorio,
   consecuencia y AF máxima (estandarización directa; IC95 por remuestreo de genes).
3. Carga esperada por persona: suma de 2 x AF del grupo sobre las variantes que ClinVar da como VUS.

Uso: python -m src.genoma_controles          (grupo de AF máxima entre cinco grupos)
     python -m src.genoma_controles max8     (envíos de `python -m src.genoma_analisis max8`; sin la carga por persona)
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
POPS = ("nfe", "amr", "afr", "eas", "sas")
OTRAS = ("amr", "afr", "eas", "sas")
B = 500
RNG = np.random.default_rng(2026)
SUF = "_max8" if "max8" in sys.argv[1:] else ""
MIN_PLP = 10  # gen "clínico": al menos 10 SNV patogénicas o probablemente patogénicas en ClinVar


def ic(v):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    return [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]


def preparar():
    e = pd.read_parquet(GEN / f"envios{SUF}.parquet")
    e = e[e["clase_envio"].isin(["VUS", "B_LB"])].copy()
    e["vus"] = (e["clase_envio"] == "VUS").astype(int)
    e["sb"] = np.floor(4 * np.log10(e["max5_af"].clip(lower=1e-9))).astype(int)
    e["vkey"] = e["chrom"] + ":" + e["pos_1based"].astype(str) + e["ref"] + ">" + e["alt"]
    e["nsub"] = e.groupby("vkey")["vus"].transform("size")
    e["nsub_g"] = pd.cut(e["nsub"], [0, 1, 3, 7, 10**9], labels=["1", "2-3", "4-7", "8+"]).astype(str)
    cv = pd.read_parquet(GEN / "clinvar_snv.parquet", columns=["gene_name", "cv_class"])
    plp = cv[cv["cv_class"] == "P_LP"].groupby("gene_name").size()
    e["gen_clinico"] = e["gene_name"].map(plp).fillna(0).to_numpy() >= MIN_PLP
    cr = pd.read_parquet(OUT / "genoma_cruce.parquet", columns=["chrom", "pos", "ref", "alt", "review_status", "gene_name"] if SUF else None)
    rs = cr.assign(vkey=cr["chrom"] + ":" + cr["pos"].astype(str) + cr["ref"] + ">" + cr["alt"]).set_index("vkey")["review_status"]
    e["panel"] = e["vkey"].map(rs).isin(["reviewed_by_expert_panel", "practice_guideline"]).to_numpy()
    cr["gen_clinico"] = cr["gene_name"].map(plp).fillna(0).to_numpy() >= MIN_PLP
    return e, cr


def controles(e):
    A.B = B
    b = e[(e["max5_af"] >= 1e-3) & (e["max5_af"] < 1e-2)]
    res = {"banda": "AF máxima 0,1-1 %", "bootstrap_por_gen": B, "n_envios": int(len(b)),
           "fraccion_en_genes_clinicos": round(float(b["gen_clinico"].mean()), 3),
           "fraccion_con_panel_de_expertos": round(float(b["panel"].mean()), 4), "comparaciones": {}}
    for pop in OTRAS:
        x = b[b["dom5_pop"].isin([pop, "nfe"])].assign(g=lambda t: (t["dom5_pop"] == pop).astype(int))
        res["comparaciones"][f"{pop.upper()}_vs_NFE"] = {
            "laboratorio_x_cons_x_subbanda": A.mh_boot(x, ["lab", "cons", "sb"]),
            "mas_gen": A.mh_boot(x, ["lab", "gene_name", "cons", "sb"]),
            "mas_numero_de_envios": A.mh_boot(x, ["lab", "cons", "sb", "nsub_g"]),
            "mas_gen_y_numero_de_envios": A.mh_boot(x, ["lab", "gene_name", "cons", "sb", "nsub_g"]),
            "solo_genes_clinicos": A.mh_boot(x[x["gen_clinico"]], ["lab", "cons", "sb"]),
            "resto_de_genes": A.mh_boot(x[~x["gen_clinico"]], ["lab", "cons", "sb"]),
            "sin_variantes_con_panel_de_expertos": A.mh_boot(x[~x["panel"]], ["lab", "cons", "sb"]),
        }
        print(pop, json.dumps(res["comparaciones"][f"{pop.upper()}_vs_NFE"], ensure_ascii=False), flush=True)
    return res


def contrafactual(e, lo, hi, estratos, min_nfe=5):
    """VUS observadas frente a esperadas con la tasa de NFE del mismo estrato."""
    w = e[(e["max5_af"] >= lo) & (e["max5_af"] < hi)]
    k = w.groupby(estratos, observed=True).ngroup().to_numpy()
    gen = pd.factorize(w["gene_name"])[0]
    K, G = int(k.max()) + 1, int(gen.max()) + 1
    cols = {}
    for p in POPS:
        m = (w["dom5_pop"] == p).to_numpy()
        cols[f"n_{p}"] = m.astype(float)
        cols[f"v_{p}"] = (m & (w["vus"] == 1).to_numpy()).astype(float)
    cel = pd.DataFrame({"k": k, "gen": gen, **cols}).groupby(["gen", "k"], as_index=False).sum()
    kk, gg = cel["k"].to_numpy(), cel["gen"].to_numpy()

    ok = np.bincount(kk, weights=cel["n_nfe"].to_numpy(), minlength=K) >= min_nfe  # estratos cubiertos, fijados con los datos

    def calc(wt):
        t = {c: np.bincount(kk, weights=cel[c].to_numpy() * wt, minlength=K) for c in cols}
        tasa = np.divide(t["v_nfe"], t["n_nfe"], out=np.zeros(K), where=t["n_nfe"] > 0)
        o = {}
        for p in OTRAS:
            n, v = t[f"n_{p}"], t[f"v_{p}"]
            o[p] = (n.sum(), n[ok].sum(), v.sum(), v[ok].sum(), (n[ok] * tasa[ok]).sum())
        return o

    est = calc(np.ones(len(cel)))
    reps = {p: [] for p in OTRAS + ("total",)}
    for _ in range(B):
        r = calc(np.bincount(RNG.integers(0, G, G), minlength=G).astype(float)[gg])
        for p in OTRAS:
            reps[p].append(r[p][3] - r[p][4])
        reps["total"].append(sum(r[p][3] - r[p][4] for p in OTRAS))
    out = {"conjunto": f"envíos VUS o B/LB con AF máxima en [{lo:g}, {hi:g})", "estratos": estratos,
           "minimo_de_envios_NFE_por_estrato": min_nfe, "bootstrap_por_gen": B, "por_grupo": {}}
    for p in OTRAS:
        n, nok, v, vok, esp = est[p]
        out["por_grupo"][p.upper()] = {
            "envios": int(n), "cobertura_estratos_con_NFE": round(float(nok / n), 3), "envios_VUS": int(v),
            "VUS_observadas_en_estratos_cubiertos": int(vok), "VUS_esperadas_con_tasa_NFE": round(float(esp)),
            "VUS_de_mas": round(float(vok - esp)), "VUS_de_mas_IC95": [round(x) for x in ic(reps[p])],
            "porcentaje_de_las_VUS_observadas": round(100 * float((vok - esp) / vok), 1)}
    tot = sum(est[p][3] - est[p][4] for p in OTRAS)
    out["total_cuatro_grupos"] = {"VUS_de_mas": round(float(tot)), "IC95": [round(x) for x in ic(reps["total"])],
                                  "porcentaje_de_las_VUS_observadas": round(100 * float(tot / sum(est[p][3] for p in OTRAS)), 1)}
    # variantes distintas con algún envío VUS, por grupo (contexto)
    out["variantes_distintas_con_envio_VUS"] = w[w["vus"] == 1].groupby("dom5_pop")["vkey"].nunique().to_dict()
    return out


def carga(cr):
    """Alelos VUS esperados por persona (2 x AF del grupo, sumado sobre las variantes VUS de ClinVar)."""
    v = cr[cr["cv_class"] == "VUS"]
    gen = pd.factorize(v["gene_name"])[0]
    G = int(gen.max()) + 1
    tramos = [("AF_propia_<0,01%", 0, 1e-4), ("AF_propia_0,01-0,1%", 1e-4, 1e-3), ("AF_propia_0,1-1%", 1e-3, 1e-2),
              ("AF_propia_>=1%", 1e-2, 2)]
    res = {"variantes_VUS": int(len(v)), "variantes_VUS_en_genes_clinicos": int(v["gen_clinico"].sum()),
           "definicion_gen_clinico": f">= {MIN_PLP} SNV P/LP en ClinVar", "bootstrap_por_gen": B, "por_grupo": {}}
    sumas = {}
    for p in POPS:
        af = v[f"AF_{p}"].to_numpy()
        d = {"total": 2 * af}
        for nom, lo, hi in tramos:
            d[nom] = 2 * af * ((af >= lo) & (af < hi))
        d["AF_propia_>=0,1%"] = 2 * af * (af >= 1e-3)
        d["genes_clinicos_total"] = 2 * af * v["gen_clinico"].to_numpy()
        d["genes_clinicos_AF_propia_>=0,1%"] = 2 * af * (af >= 1e-3) * v["gen_clinico"].to_numpy()
        sumas[p] = {c: np.bincount(gen, weights=x, minlength=G) for c, x in d.items()}
        res["por_grupo"][p.upper()] = {c: round(float(s.sum()), 2) for c, s in sumas[p].items()}
        res["por_grupo"][p.upper()]["n_variantes_VUS_con_AF_propia_>=0,1%"] = int((af >= 1e-3).sum())
        res["por_grupo"][p.upper()]["n_variantes_VUS_con_AF_propia_>=1%"] = int((af >= 1e-2).sum())
    # normalización por diversidad: de los alelos en variantes clasificadas (VUS o B/LB), qué fracción es VUS
    w = cr[cr["cv_class"].isin(["VUS", "B_LB"])]
    es_vus = (w["cv_class"] == "VUS").to_numpy()
    gen_w = pd.factorize(w["gene_name"])[0]
    Gw = int(gen_w.max()) + 1
    idx_w = [RNG.integers(0, Gw, Gw) for _ in range(B)]
    res["fraccion_VUS_de_los_alelos_clasificados"] = {}
    fr = {}
    for p in POPS:
        af = w[f"AF_{p}"].to_numpy()
        fr[p] = {}
        for nom, lo, hi in tramos + [("AF_propia_>=0,1%", 1e-3, 2), ("todas", 0, 2)]:
            m = (af >= lo) & (af < hi)
            fr[p][nom] = (np.bincount(gen_w, weights=2 * af * m * es_vus, minlength=Gw), np.bincount(gen_w, weights=2 * af * m, minlength=Gw))
        res["fraccion_VUS_de_los_alelos_clasificados"][p.upper()] = {
            nom: {"fraccion": round(float(v.sum() / t.sum()), 4), "IC95": [round(x, 4) for x in ic([v[i].sum() / t[i].sum() for i in idx_w])],
                  "alelos_VUS_por_persona": round(float(v.sum()), 2), "alelos_VUS_o_BLB_por_persona": round(float(t.sum()), 2)}
            for nom, (v, t) in fr[p].items()}
    res["razon_frente_a_NFE"] = {}
    idx = [RNG.integers(0, G, G) for _ in range(B)]
    for p in OTRAS:
        res["razon_frente_a_NFE"][p.upper()] = {}
        for c in sumas[p]:
            a, b = sumas[p][c], sumas["nfe"][c]
            r = [a[i].sum() / b[i].sum() for i in idx]
            res["razon_frente_a_NFE"][p.upper()][c] = {"razon": round(float(a.sum() / b.sum()), 2), "IC95": [round(x, 2) for x in ic(r)]}
    return res


def main():
    e, cr = preparar()
    res = {"controles": controles(e)}
    res["contrafactual"] = {
        "AF_maxima_0,1-1%__lab_x_cons_x_subbanda": contrafactual(e, 1e-3, 1e-2, ["lab", "cons", "sb"]),
        "AF_maxima_0,01-1%__lab_x_cons_x_subbanda": contrafactual(e, 1e-4, 1e-2, ["lab", "cons", "sb"]),
        "AF_maxima_0,01-1%__lab_x_cons_x_subbanda__min20": contrafactual(e, 1e-4, 1e-2, ["lab", "cons", "sb"], min_nfe=20),
        "AF_maxima_0,01-1%__lab_x_gen_x_cons_x_subbanda": contrafactual(e, 1e-4, 1e-2, ["lab", "gene_name", "cons", "sb"]),
    }
    print("contrafactual listo", flush=True)
    if not SUF:
        res["carga_esperada_por_persona"] = carga(cr)
    (OUT / f"genoma_controles{SUF}.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print("TERMINADO", flush=True)


if __name__ == "__main__":
    main()
