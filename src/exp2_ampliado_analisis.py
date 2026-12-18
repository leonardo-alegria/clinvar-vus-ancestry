"""Exp 2 ampliado, paso 4: análisis estadístico.

A. FPR en B/LB por ancestría con umbral al 10 % de FPR en NFE (IC bootstrap que incluye la incertidumbre del umbral).
B. Tasa de llamada en VUS por ancestría frente a NFE (IC bootstrap, Mann-Whitney y Fisher, BH).
C. Prueba directa del rezago sin modelos: fracción VUS / (VUS + B/LB) por ancestría dominante y banda de AF,
   estratificada por consecuencia, con control por gen (Mantel-Haenszel, bootstrap por gen, exclusión de genes top).

Uso: python -m src.exp2_ampliado_analisis chr21 chr16 chr19 ...
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
AMP = ROOT / "cache" / "ampliado"
OUT = ROOT / "results"
POPS = ("nfe", "amr", "afr", "eas", "sas")
OTRAS = ("amr", "afr", "eas", "sas")
MODELOS = {
    "EVEE": "pathogenicity",
    "AVI": "avi_phred",
    "GPN-Star-M": "gpn_m_neg_llr",
    "CADD": "gt_cadd_c",
    "AlphaMissense": "gt_alphamissense_c",
    "REVEL": "gt_revel_c",
}
B = 1000
RNG = np.random.default_rng(2026)


def bh(p):
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    pv = p[ok]
    if len(pv) == 0:
        return q
    o = np.argsort(pv)
    r = pv[o] * len(pv) / np.arange(1, len(pv) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]
    qq = np.empty_like(pv)
    qq[o] = np.minimum(r, 1)
    q[ok] = qq
    return q


def ci(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return (np.nan, np.nan)
    return (float(np.percentile(x, 2.5)), float(np.percentile(x, 97.5)))


def cons_cat(c: str) -> str:
    c = (c or "").lower()
    if "missense" in c:
        return "missense"
    if "synonymous" in c:
        return "sinonima"
    if "stop_gained" in c or "frameshift" in c or "start_lost" in c or "stop_lost" in c:
        return "LoF"
    if "splice" in c:
        return "splicing"
    if "utr" in c:
        return "UTR"
    if "intron" in c:
        return "intron"
    return "otra"


def preparar(chroms):
    df = pd.concat([pd.read_parquet(AMP / f"cruce_{c}.parquet") for c in chroms], ignore_index=True)
    lbl = df["label"].fillna("").str.lower()
    df["cv_class"] = "otra"
    df.loc[lbl.isin(["benign", "likely_benign"]), "cv_class"] = "B_LB"
    df.loc[lbl.isin(["pathogenic", "likely_pathogenic"]), "cv_class"] = "P_LP"
    df.loc[lbl == "vus", "cv_class"] = "VUS"
    df["cons"] = df["consequence"].map(cons_cat)
    df["is_missense"] = df["cons"] == "missense"
    af = np.column_stack([df[f"AF_{p}"].to_numpy() for p in POPS])
    df["max5_af"] = af.max(axis=1)
    df["dom5_pop"] = np.array(POPS)[af.argmax(axis=1)]
    df["af_dom"] = af.max(axis=1)
    for c in MODELOS.values():
        df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


def conteos(df_all, chroms):
    filas = []
    for c in chroms:
        d = df_all[df_all["chrom"] == c]
        f = d[(d["max5_af"] > 0) & (d["AN_nfe"] >= 500_000) & (d["AN_amr"] >= 20_000)]
        fila = {"chrom": c, "cruzadas_gnomAD_PASS": len(d), "tras_filtros_AN": len(f)}
        for k in ("B_LB", "VUS", "P_LP", "otra"):
            fila[k] = int((f["cv_class"] == k).sum())
        rel = f[(f["max5_af"] >= 5e-5) & (f["max5_af"] < 1e-2)]
        for k in ("B_LB", "VUS"):
            fila[f"{k}_AF_5e-5_a_1e-2"] = int((rel["cv_class"] == k).sum())
        fila["con_AVI_en_rango"] = int(rel["avi_phred"].notna().sum())
        fila["con_GPN_en_rango"] = int(rel["gpn_m_neg_llr"].notna().sum())
        filas.append(fila)
    return pd.DataFrame(filas)


def filtrar(df):
    return df[(df["max5_af"] > 0) & (df["AN_nfe"] >= 500_000) & (df["AN_amr"] >= 20_000)].copy()


def en_banda(d, pop, lo, hi):
    return d[(d["dom5_pop"] == pop) & (d[f"AF_{pop}"] >= lo) & (d[f"AF_{pop}"] < hi)]


# ---------------- A. FPR en B/LB ----------------
def parte_a(df, conjunto):
    blb = df[df["cv_class"] == "B_LB"]
    filas = []
    for banda, lo, hi in [("0,01-0,1 %", 1e-4, 1e-3), ("0,1-1 %", 1e-3, 1e-2)]:
        nfe = en_banda(blb, "nfe", lo, hi)
        for m, col in MODELOS.items():
            ns = nfe[col].dropna().to_numpy()
            if len(ns) < 30:
                continue
            thr = float(np.quantile(ns, 0.90))
            boot_idx = RNG.integers(0, len(ns), size=(B, len(ns)))
            thr_b = np.quantile(ns[boot_idx], 0.90, axis=1)
            fpr_nfe_b = (ns[None, :] >= thr_b[:, None]).mean(axis=1)
            filas.append({"conjunto": conjunto, "banda": banda, "modelo": m, "ancestria": "nfe", "n_nfe_umbral": len(ns),
                          "umbral": thr, "n": len(ns), "fpr": float((ns >= thr).mean()),
                          "ic_lo": ci(fpr_nfe_b)[0], "ic_hi": ci(fpr_nfe_b)[1], "razon": np.nan, "p_mw": np.nan})
            for pop in OTRAS:
                gs = en_banda(blb, pop, lo, hi)[col].dropna().to_numpy()
                if len(gs) < 15:
                    continue
                fpr = float((gs >= thr).mean())
                gi = RNG.integers(0, len(gs), size=(B, len(gs)))
                fpr_b = (gs[gi] >= thr_b[:, None]).mean(axis=1)
                p = float(stats.mannwhitneyu(gs, ns, alternative="two-sided").pvalue)
                lo_, hi_ = ci(fpr_b)
                filas.append({"conjunto": conjunto, "banda": banda, "modelo": m, "ancestria": pop, "n_nfe_umbral": len(ns),
                              "umbral": thr, "n": len(gs), "fpr": fpr, "ic_lo": lo_, "ic_hi": hi_,
                              "razon": fpr / 0.10, "razon_ic_lo": lo_ / 0.10, "razon_ic_hi": hi_ / 0.10, "p_mw": p})
    return pd.DataFrame(filas)


# ---------------- B. VUS ----------------
def _gene_boot_diff(g_genes, g_calls, n_genes, n_calls):
    """IC bootstrap por gen (remuestreo de genes) para la diferencia de tasas grupo - NFE."""
    def agg(genes, calls):
        s = pd.DataFrame({"g": genes, "c": calls}).groupby("g")["c"].agg(["sum", "count"])
        return s["sum"].to_numpy(), s["count"].to_numpy()
    gs, gc = agg(g_genes, g_calls)
    ns, nc = agg(n_genes, n_calls)
    gi = RNG.integers(0, len(gs), size=(B, len(gs)))
    ni = RNG.integers(0, len(ns), size=(B, len(ns)))
    rg = gs[gi].sum(1) / gc[gi].sum(1)
    rn = ns[ni].sum(1) / nc[ni].sum(1)
    return ci(rg - rn)


def parte_b(df, conjunto):
    blb = df[df["cv_class"] == "B_LB"]
    vus = df[df["cv_class"] == "VUS"]
    nfe_blb = blb[blb["dom5_pop"] == "nfe"]
    thr95 = {m: (float(nfe_blb[c].dropna().quantile(0.95)), int(nfe_blb[c].notna().sum()))
             for m, c in MODELOS.items() if nfe_blb[c].notna().sum() >= 30}
    filas = []
    subs = [("todas", vus, blb), ("missense", vus[vus["is_missense"]], blb[blb["is_missense"]]),
            ("no_missense", vus[~vus["is_missense"]], blb[~blb["is_missense"]])]
    for sname, vs, bs in subs:
        for banda, lo, hi in [("0,005-0,05 %", 5e-5, 5e-4), ("0,05-0,5 %", 5e-4, 5e-3), ("0,1-1 %", 1e-3, 1e-2)]:
            nfe = en_banda(vs, "nfe", lo, hi)
            nfe_b = en_banda(bs, "nfe", lo, hi)
            for m, col in MODELOS.items():
                if m not in thr95:
                    continue
                thr, n_thr = thr95[m]
                nd = nfe.dropna(subset=[col])
                if len(nd) < 40:
                    continue
                ncalls = (nd[col] >= thr).to_numpy()
                nrate = ncalls.mean()
                # tasa NFE ponderada a la mezcla de consecuencias del grupo (estandarización directa)
                nrate_cat = nd.assign(c=ncalls).groupby("cons")["c"].mean()
                for pop in OTRAS:
                    gd = en_banda(vs, pop, lo, hi).dropna(subset=[col])
                    if len(gd) < 25:
                        continue
                    gcalls = (gd[col] >= thr).to_numpy()
                    rate = gcalls.mean()
                    rb = RNG.binomial(len(gcalls), rate, B) / len(gcalls)
                    nb = RNG.binomial(len(ncalls), nrate, B) / len(ncalls)
                    w = gd["cons"].value_counts(normalize=True)
                    comun = [c for c in w.index if c in nrate_cat.index]
                    nstd = float((w[comun] * nrate_cat[comun]).sum() / w[comun].sum()) if comun else np.nan
                    a, b_ = int(gcalls.sum()), int(len(gcalls) - gcalls.sum())
                    c_, d_ = int(ncalls.sum()), int(len(ncalls) - ncalls.sum())
                    filas.append({
                        "conjunto": conjunto, "subconjunto": sname, "banda": banda, "modelo": m, "ancestria": pop,
                        "umbral95": thr, "n_nfe_blb_umbral": n_thr, "n": len(gcalls), "n_nfe": len(ncalls),
                        "tasa": rate, "tasa_ic_lo": ci(rb)[0], "tasa_ic_hi": ci(rb)[1],
                        "tasa_nfe": nrate, "tasa_nfe_ic_lo": ci(nb)[0], "tasa_nfe_ic_hi": ci(nb)[1],
                        "dif": rate - nrate, "dif_ic_lo": ci(rb - nb)[0], "dif_ic_hi": ci(rb - nb)[1],
                        "dif_ic_gen_lo": np.nan, "dif_ic_gen_hi": np.nan,
                        "razon": rate / nrate if nrate > 0 else np.nan,
                        "tasa_nfe_estandarizada_cons": nstd,
                        "razon_estandarizada": rate / nstd if nstd and nstd > 0 else np.nan,
                        "p_mw": float(stats.mannwhitneyu(gd[col], nd[col], alternative="two-sided").pvalue),
                        "p_fisher": float(stats.fisher_exact([[a, b_], [c_, d_]])[1]),
                    })
                    # control: misma comparación en B/LB (si la brecha también aparece en B/LB, no es específica de VUS)
                    gb = en_banda(bs, pop, lo, hi)[col].dropna()
                    nbv = nfe_b[col].dropna()
                    if len(gb) >= 15 and len(nbv) >= 15:
                        tb, tbn = float((gb >= thr).mean()), float((nbv >= thr).mean())
                        filas[-1].update({"n_blb": len(gb), "n_blb_nfe": len(nbv), "tasa_blb": tb, "tasa_blb_nfe": tbn,
                                          "dif_blb": tb - tbn, "dif_en_dif": (rate - nrate) - (tb - tbn)})
                        bb = RNG.binomial(len(gb), tb, B) / len(gb)
                        bbn = RNG.binomial(len(nbv), tbn, B) / len(nbv)
                        dd_lo, dd_hi = ci((rb - nb) - (bb - bbn))
                        filas[-1].update({"dif_en_dif_ic_lo": dd_lo, "dif_en_dif_ic_hi": dd_hi})
                    lo_g, hi_g = _gene_boot_diff(gd["gene_name"].to_numpy(), gcalls, nd["gene_name"].to_numpy(), ncalls)
                    filas[-1]["dif_ic_gen_lo"], filas[-1]["dif_ic_gen_hi"] = lo_g, hi_g
    return pd.DataFrame(filas), thr95


# ---------------- C. Prueba directa del rezago ----------------
def _tablas(both, por):
    t = both.groupby(por + ["grp"])["es_vus"].agg(["sum", "count"]).unstack("grp", fill_value=0)
    a = t[("sum", 1)].to_numpy(float) if ("sum", 1) in t else np.zeros(len(t))
    n1 = t[("count", 1)].to_numpy(float) if ("count", 1) in t else np.zeros(len(t))
    c = t[("sum", 0)].to_numpy(float) if ("sum", 0) in t else np.zeros(len(t))
    n0 = t[("count", 0)].to_numpy(float) if ("count", 0) in t else np.zeros(len(t))
    return a, n1 - a, c, n0 - c


def mh(a, b, c, d):
    """Mantel-Haenszel OR y prueba CMH (con corrección de continuidad) sobre estratos (vectores a, b, c, d)."""
    n = a + b + c + d
    ok = (n >= 2) & ((a + b) > 0) & ((c + d) > 0) & ((a + c) > 0) & ((b + d) > 0)
    a, b, c, d, n = a[ok], b[ok], c[ok], d[ok], n[ok]
    den = (b * c / n).sum()
    sva = ((a + b) * (c + d) * (a + c) * (b + d) / (n * n * (n - 1))).sum()
    if den == 0 or sva == 0:
        return np.nan, np.nan, int(ok.sum())
    chi = (abs(a.sum() - ((a + b) * (a + c) / n).sum()) - 0.5) ** 2 / sva
    return float((a * d / n).sum() / den), float(stats.chi2.sf(chi, 1)), int(ok.sum())


def parte_c(df, conjunto):
    d = df[df["cv_class"].isin(["VUS", "B_LB"])].copy()
    d["es_vus"] = (d["cv_class"] == "VUS").astype(int)
    d["subbanda"] = np.floor(np.log10(d["af_dom"].clip(lower=1e-7)) * 4) / 4  # sub-bandas de 0,25 log10
    filas = []
    subs = [("todas", d), ("missense", d[d["is_missense"]]), ("no_missense", d[~d["is_missense"]])]
    for sname, ds in subs:
        for banda, lo, hi in [("0,005-0,01 %", 5e-5, 1e-4), ("0,01-0,1 %", 1e-4, 1e-3), ("0,1-1 %", 1e-3, 1e-2)]:
            nfe = en_banda(ds, "nfe", lo, hi)
            if len(nfe) < 40:
                continue
            for pop in OTRAS:
                g = en_banda(ds, pop, lo, hi)
                if len(g) < 25:
                    continue
                a, b_ = int(g["es_vus"].sum()), int(len(g) - g["es_vus"].sum())
                c_, d_ = int(nfe["es_vus"].sum()), int(len(nfe) - nfe["es_vus"].sum())
                frac, nfrac = a / len(g), c_ / len(nfe)
                or_crudo, p_f = stats.fisher_exact([[a, b_], [c_, d_]])
                # MH por gen y por consecuencia x sub-banda de AF
                both = pd.concat([g.assign(grp=1), nfe.assign(grp=0)])
                or_gen, p_gen, n_genes_inform = mh(*_tablas(both, ["gene_name"]))
                or_cs, p_cs, _ = mh(*_tablas(both, ["cons", "subbanda"]))
                # bootstrap por gen de la diferencia de fracciones
                lo_g, hi_g = _gene_boot_diff(g["gene_name"].to_numpy(), g["es_vus"].to_numpy(), nfe["gene_name"].to_numpy(), nfe["es_vus"].to_numpy())
                # concentración y exclusión de los 10 genes con más variantes del grupo
                vc = g["gene_name"].value_counts()
                top10 = set(vc.index[:10])
                g2, n2 = g[~g["gene_name"].isin(top10)], nfe[~nfe["gene_name"].isin(top10)]
                frac_sin = g2["es_vus"].mean() if len(g2) else np.nan
                nfrac_sin = n2["es_vus"].mean() if len(n2) else np.nan
                filas.append({
                    "conjunto": conjunto, "subconjunto": sname, "banda": banda, "ancestria": pop,
                    "n": len(g), "vus": a, "blb": b_, "frac_vus": frac,
                    "n_nfe": len(nfe), "vus_nfe": c_, "blb_nfe": d_, "frac_vus_nfe": nfrac,
                    "dif": frac - nfrac, "dif_ic_gen_lo": lo_g, "dif_ic_gen_hi": hi_g,
                    "or_crudo": float(or_crudo), "p_fisher": float(p_f),
                    "or_mh_gen": or_gen, "p_cmh_gen": p_gen, "genes_informativos": n_genes_inform,
                    "or_mh_cons_subbandaAF": or_cs, "p_cmh_cons_subbandaAF": p_cs,
                    "frac_top5_genes": float(vc.iloc[:5].sum() / len(g)),
                    "top3_genes": ";".join(vc.index[:3]),
                    "dif_sin_top10_genes": frac_sin - nfrac_sin,
                })
    return pd.DataFrame(filas)


def main(chroms):
    df_all = preparar(chroms)
    cont = conteos(df_all, chroms)
    df = filtrar(df_all)
    nuevos = [c for c in chroms if c != "chr21"]
    conjuntos = [("todos", df), ("solo_chr21", df[df["chrom"] == "chr21"]), ("replica_sin_chr21", df[df["chrom"].isin(nuevos)])]
    A, Bv, C, thr = [], [], [], {}
    for nombre, d in conjuntos:
        A.append(parte_a(d, nombre))
        b_, t_ = parte_b(d, nombre)
        Bv.append(b_)
        thr[nombre] = t_
        C.append(parte_c(d, nombre))
    A, Bv, C = pd.concat(A, ignore_index=True), pd.concat(Bv, ignore_index=True), pd.concat(C, ignore_index=True)
    # BH dentro de cada conjunto: familia = todas las comparaciones A + B (ancestría x banda x modelo [x subconjunto])
    A["q_bh"] = np.nan
    Bv["q_bh_mw"] = np.nan
    Bv["q_bh_fisher"] = np.nan
    for nombre, _ in conjuntos:
        ia = A.index[(A["conjunto"] == nombre) & A["p_mw"].notna()]
        ib = Bv.index[Bv["conjunto"] == nombre]
        q = bh(np.r_[A.loc[ia, "p_mw"].to_numpy(), Bv.loc[ib, "p_mw"].to_numpy()])
        A.loc[ia, "q_bh"] = q[:len(ia)]
        Bv.loc[ib, "q_bh_mw"] = q[len(ia):]
        Bv.loc[ib, "q_bh_fisher"] = bh(Bv.loc[ib, "p_fisher"].to_numpy())
        ic = C.index[C["conjunto"] == nombre]
        C.loc[ic, "q_fisher"] = bh(C.loc[ic, "p_fisher"].to_numpy())
        C.loc[ic, "q_cmh_gen"] = bh(C.loc[ic, "p_cmh_gen"].to_numpy())
        C.loc[ic, "q_cmh_cons"] = bh(C.loc[ic, "p_cmh_cons_subbandaAF"].to_numpy())
    # heterogeneidad por cromosoma de la fracción VUS (prueba directa, todas las consecuencias, banda 0,01-0,1 %)
    het = []
    for c in chroms:
        dc = df[(df["chrom"] == c) & df["cv_class"].isin(["VUS", "B_LB"])]
        for pop in POPS:
            for banda, lo, hi in [("0,01-0,1 %", 1e-4, 1e-3), ("0,1-1 %", 1e-3, 1e-2)]:
                g = en_banda(dc, pop, lo, hi)
                if len(g):
                    het.append({"chrom": c, "banda": banda, "ancestria": pop, "n": len(g), "frac_vus": float((g["cv_class"] == "VUS").mean())})
    H = pd.DataFrame(het)
    sufijo = "_ampliado"
    cont.to_csv(OUT / f"exp2_conteos{sufijo}.csv", index=False)
    A.to_csv(OUT / f"exp2_fpr{sufijo}.csv", index=False)
    Bv.to_csv(OUT / f"exp2_vus{sufijo}.csv", index=False)
    C.to_csv(OUT / f"exp2_rezago_directo{sufijo}.csv", index=False)
    H.to_csv(OUT / f"exp2_rezago_por_cromosoma{sufijo}.csv", index=False)
    keep = ["chrom", "pos_1based", "ref", "alt", "gene_name", "consequence", "cons", "label", "cv_class", "stars",
            "dom5_pop", "max5_af", "faf95_max", "grpmax"] + [f"{k}_{p}" for p in POPS for k in ("AC", "AN", "AF")] + list(MODELOS.values())
    df[keep].to_parquet(OUT / f"exp2_cruce{sufijo}.parquet", index=False)
    resumen = {"cromosomas": chroms, "bootstrap": B, "semilla": 2026,
               "umbrales95_vus": {k: {m: {"umbral": v[0], "n_nfe_blb": v[1]} for m, v in t.items()} for k, t in thr.items()}}
    (OUT / f"exp2_resumen{sufijo}.json").write_text(json.dumps(resumen, indent=2, ensure_ascii=False), encoding="utf-8")
    print(cont.to_string())


if __name__ == "__main__":
    main(sys.argv[1:])
