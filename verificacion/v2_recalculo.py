"""Verificación 2: recálculo independiente de las cifras principales de la sección 13 del informe.

Código independiente: no importa nada de src/ ni usa columnas derivadas por el análisis original
(grupo de AF máxima, AF máxima, sub-bandas). Parte de:
  - la tabla de variantes de ClinVar (clinvar_snv.parquet),
  - los recuentos de gnomAD leídos de los VCF (AC y AN por grupo; las AF se recalculan como AC/AN),
  - la lista de envíos (laboratorio y clase de cada envío),
  - los homocigotos observados.
y rehace: cruce, filtros, grupo de AF máxima, definición corregida, bandas, Mantel-Haenszel (con IC analítico
de Robins-Breslow-Greenland y con remuestreo de genes propio), exceso de VUS, modelo de dos frecuencias
(Newton-Raphson propio, sin penalización) y carga esperada por persona.

Lo que NO verifica: la lectura de los archivos originales de ClinVar (variantes y envíos), que se borraron.

Salida: results/verificacion_recalculo.json
Uso: python verificacion/v2_recalculo.py
"""
import json
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import sparse
from scipy.special import expit

RAIZ = Path(__file__).resolve().parent.parent
# Cachés intermedias (gnomad_exomes_chr*.parquet, clinvar_snv.parquet, envios.parquet): por defecto en cache/genoma;
# si están en otra carpeta (p. ej., un disco externo), se indica con la variable de entorno ANCESTRIA_CACHE_GENOMA.
CACHE_GENOMA = Path(os.environ.get("ANCESTRIA_CACHE_GENOMA", RAIZ / "cache" / "genoma"))
OCHO = ["nfe", "afr", "amr", "eas", "sas", "fin", "asj", "mid"]
CINCO = ["afr", "amr", "eas", "nfe", "sas"]
OTROS = ["amr", "afr", "eas", "sas"]
BASES = {"A": 0, "C": 1, "G": 2, "T": 3}
T0 = time.time()


def aviso(*a):
    print(f"[{time.time() - T0:5.0f}s]", *a, flush=True)


def por_categoria(s, f):
    s = pd.Series(s).astype("category")
    m = np.array([f(c) for c in s.cat.categories], dtype="float64")
    cod = s.cat.codes.to_numpy()
    return np.where(cod >= 0, m[np.clip(cod, 0, None)], np.nan)


def clave(chrom, pos, ref, alt):
    """Entero único por variante (cromosoma, posición, referencia, alternativo); NaN si no es una SNV autosómica."""
    c = por_categoria(chrom, lambda x: float(x[3:]) if str(x)[3:].isdigit() else np.nan)
    r = por_categoria(ref, lambda x: BASES.get(x, np.nan))
    a = por_categoria(alt, lambda x: BASES.get(x, np.nan))
    return (c * 300_000_000 + np.asarray(pos, dtype="float64")) * 16 + r * 4 + a


def variantes():
    cols = ["chrom", "pos", "ref", "alt", "AC", "AN", "fafmax_faf95_max", "fafmax_faf95_max_gen_anc"] + [f"{k}_{g}" for g in OCHO for k in ("AC", "AN")]
    g = pd.concat([pq.read_table(a, columns=cols).to_pandas() for a in sorted(CACHE_GENOMA.glob("gnomad_exomes_chr*.parquet"))], ignore_index=True)
    g["k"] = clave(g["chrom"], g["pos"], g["ref"], g["alt"])
    g = g[g["k"].notna()]
    info = {"registros_gnomad": int(len(g)), "registros_gnomad_duplicados": int(g["k"].duplicated().sum())}
    g = g.drop_duplicates("k").drop(columns=["chrom", "pos", "ref", "alt"])
    for p in OCHO:
        g[f"af_{p}"] = np.where(g[f"AN_{p}"] > 0, g[f"AC_{p}"] / g[f"AN_{p}"].clip(lower=1), 0.0)
    g["af_global"] = np.where(g["AN"] > 0, g["AC"] / g["AN"].clip(lower=1), 0.0)
    m5 = g[[f"af_{p}" for p in CINCO]].to_numpy()
    g["afmax"] = m5.max(axis=1)
    g["grupo"] = np.array(CINCO)[m5.argmax(axis=1)]
    g["empate"] = (m5 == m5.max(axis=1, keepdims=True)).sum(axis=1) > 1
    g["otros3"] = g[["af_fin", "af_asj", "af_mid"]].max(axis=1)
    g["cual3"] = np.array(["fin", "asj", "mid"])[g[["af_fin", "af_asj", "af_mid"]].to_numpy().argmax(axis=1)]
    cv = pq.read_table(CACHE_GENOMA / "clinvar_snv.parquet", columns=["chrom", "pos", "ref", "alt", "cv_class"],
                       read_dictionary=["chrom", "ref", "alt", "cv_class"]).to_pandas()
    info["snv_clinvar"] = int(len(cv))
    cv["k"] = clave(cv["chrom"], cv["pos"], cv["ref"], cv["alt"])
    cv = cv[cv["k"].notna()]
    v = cv[["k", "cv_class"]].merge(g, on="k", how="inner")
    info["cruzadas_PASS"] = int(len(v))
    v = v[(v["afmax"] > 0) & (v["AN_nfe"] >= 500_000) & (v["AN_amr"] >= 20_000)].copy()
    info["tras_filtros_AN_definicion_anterior"] = int(len(v))
    v["ok8"] = v["otros3"] <= v["afmax"]
    info["tras_filtros_AN_definicion_corregida"] = int(v["ok8"].sum())
    info["por_clase_definicion_corregida"] = {str(k): int(x) for k, x in v.loc[v["ok8"], "cv_class"].value_counts().items()}
    return v, info


def mh(x, estratos):
    """OR de Mantel-Haenszel de VUS (g=1 frente a g=0) con IC95 de Robins-Breslow-Greenland."""
    cod = x.groupby(estratos, observed=True, sort=False).ngroup().to_numpy()
    K = int(cod.max()) + 1
    g, y = x["g"].to_numpy(float), x["vus"].to_numpy(float)
    a = np.bincount(cod, g * y, K)
    b = np.bincount(cod, g * (1 - y), K)
    c = np.bincount(cod, (1 - g) * y, K)
    d = np.bincount(cod, (1 - g) * (1 - y), K)
    n = a + b + c + d
    R, S, P, Q = a * d / n, b * c / n, (a + d) / n, (b + c) / n
    orr = R.sum() / S.sum()
    var = (P * R).sum() / (2 * R.sum() ** 2) + (P * S + Q * R).sum() / (2 * R.sum() * S.sum()) + (Q * S).sum() / (2 * S.sum() ** 2)
    ambos = ((a + b) > 0) & ((c + d) > 0)
    return {"OR": round(float(orr), 3), "IC95_analitico": [round(float(np.exp(np.log(orr) - 1.96 * var ** 0.5)), 3), round(float(np.exp(np.log(orr) + 1.96 * var ** 0.5)), 3)],
            "envios_en_estratos_con_los_dos_grupos": int(n[ambos].sum())}


def mh_genes(x, estratos, B=200, semilla=7):
    """IC95 del mismo OR remuestreando genes enteros (los envíos sin gen forman un único grupo)."""
    cod = x.groupby(estratos, observed=True, sort=False).ngroup().to_numpy().astype(np.int64)
    gen, _ = pd.factorize(x["gene_name"].astype(object).where(x["gene_name"].notna(), "sin_gen"))
    G, K = int(gen.max()) + 1, int(cod.max()) + 1
    celda, inv = np.unique(cod * G + gen, return_inverse=True)
    g, y = x["g"].to_numpy(float), x["vus"].to_numpy(float)
    M = np.stack([np.bincount(inv, w, len(celda)) for w in (g * y, g * (1 - y), (1 - g) * y, (1 - g) * (1 - y))])
    ck, cg = celda // G, celda % G
    rng = np.random.default_rng(semilla)
    out = []
    for _ in range(B):
        w = rng.multinomial(G, np.full(G, 1.0 / G)).astype(float)[cg]
        a, b, c, d = (np.bincount(ck, M[j] * w, K) for j in range(4))
        n = a + b + c + d
        ok = n > 0
        s = (b[ok] * c[ok] / n[ok]).sum()
        if s > 0:
            out.append((a[ok] * d[ok] / n[ok]).sum() / s)
    return [round(float(np.percentile(out, 2.5)), 3), round(float(np.percentile(out, 97.5)), 3)]


def comparar(x, estratos, col="grupo", con_genes=True):
    res = {}
    for p in OTROS:
        y = x[x[col].isin([p, "nfe"])].assign(g=lambda t: (t[col] == p).astype(int))
        r = mh(y, estratos)
        if con_genes:
            r["IC95_por_genes"] = mh_genes(y, estratos)
        res[p.upper()] = r
    return res


def modelo(x):
    """logit P(VUS) = laboratorio + consecuencia + b_max log10(AF máxima) + b_glob log10(AF global); máxima verosimilitud sin penalizar."""
    x = x.copy()
    lab = x["lab"].astype(object)
    lab = lab.where(lab.map(lab.value_counts()) >= 300, "otros")
    varia = x.groupby(lab)["vus"].transform("nunique") > 1  # un laboratorio con una sola clase no aporta información
    x, lab = x[varia.to_numpy()], lab[varia.to_numpy()]
    y = x["vus"].to_numpy(float)
    n = len(x)
    cl, _ = pd.factorize(lab)
    cc, _ = pd.factorize(x["cons"].astype(object))
    L = int(cl.max()) + 1
    partes = [sparse.csr_matrix((np.ones(n), (np.arange(n), cl)), shape=(n, L))]
    m = cc > 0
    if cc.max() > 0:
        partes.append(sparse.csr_matrix((np.ones(m.sum()), (np.arange(n)[m], cc[m] - 1)), shape=(n, int(cc.max()))))
    partes.append(sparse.csr_matrix(np.column_stack([np.log10(x["afmax"].to_numpy()), np.log10(x["af_global"].to_numpy())])))
    X = sparse.hstack(partes).tocsr()
    beta = np.zeros(X.shape[1])
    for it in range(60):
        p = expit(X @ beta)
        H = (X.T @ sparse.diags(p * (1 - p)) @ X).toarray()
        paso = np.linalg.solve(H + 1e-9 * np.eye(len(beta)), X.T @ (y - p))
        beta += paso
        if np.abs(paso).max() < 1e-8:
            break
    ee = np.sqrt(np.diag(np.linalg.inv(H + 1e-9 * np.eye(len(beta)))))
    bm, bg = float(beta[-2]), float(beta[-1])
    return {"n_envios": int(n), "iteraciones": it + 1, "b_AF_max": round(bm, 3), "b_AF_global": round(bg, 3), "alfa": round(bm / (bm + bg), 3),
            "error_estandar_b_AF_max": round(float(ee[-2]), 4), "error_estandar_b_AF_global": round(float(ee[-1]), 4)}


def main():
    res = {"fecha": time.strftime("%Y-%m-%d")}
    v, res["cruce"] = variantes()
    aviso("cruce", res["cruce"])
    banda_v = v[v["ok8"] & (v["afmax"] >= 1e-3) & (v["afmax"] < 1e-2)]
    res["por_variante_banda_0,1-1%"] = {}
    for p, t in banda_v.groupby("grupo"):
        vus, blb = int((t["cv_class"] == "VUS").sum()), int((t["cv_class"] == "B_LB").sum())
        res["por_variante_banda_0,1-1%"][p] = {"VUS": vus, "B_LB": blb, "todas_las_clases": int(len(t)), "frac_VUS_entre_VUS_y_B_LB": round(vus / (vus + blb), 4)}
    res["empates_de_grupo_en_la_banda"] = int(banda_v["empate"].sum())
    aviso("por variante", res["por_variante_banda_0,1-1%"])
    vus_v = v[v["cv_class"] == "VUS"]
    res["alelos_VUS_esperados_por_persona"] = {p: round(float(2 * vus_v[f"af_{p}"].sum()), 1) for p in CINCO}
    aviso("carga", res["alelos_VUS_esperados_por_persona"])

    e = pq.read_table(CACHE_GENOMA / "envios.parquet", columns=["lab", "clase_envio", "anio", "chrom", "pos_1based", "ref", "alt", "gene_name", "cons"],
                      read_dictionary=["lab", "clase_envio", "chrom", "ref", "alt", "gene_name", "cons"]).to_pandas()
    res["envios_leidos"] = int(len(e))
    e["k"] = clave(e["chrom"], e["pos_1based"], e["ref"], e["alt"])
    frec = v.drop_duplicates("k").set_index("k")[["afmax", "grupo", "ok8", "otros3", "cual3", "af_global", "AC", "fafmax_faf95_max", "fafmax_faf95_max_gen_anc"]]
    e = e.drop(columns=["chrom", "pos_1based", "ref", "alt"]).join(frec, on="k", how="inner")
    res["envios_con_frecuencia"] = int(len(e))
    e = e[e["clase_envio"].isin(["VUS", "B_LB"])].copy()
    e["vus"] = (e["clase_envio"] == "VUS").astype(int)
    e["sb"] = np.floor(4 * np.log10(e["afmax"])).astype(int)
    res["envios_sin_gen"] = int(e["gene_name"].isna().sum())
    nh = pd.concat([pq.read_table(a, columns=["chrom", "pos", "ref", "alt", "nhomalt"]).to_pandas() for a in sorted((RAIZ / "cache" / "genoma").glob("gnomad_exomes_nhom_chr*.parquet"))], ignore_index=True)
    nh["k"] = clave(nh["chrom"], nh["pos"], nh["ref"], nh["alt"])
    e["nhom"] = e["k"].map(nh.drop_duplicates("k").set_index("k")["nhomalt"])
    en_banda = (e["afmax"] >= 1e-3) & (e["afmax"] < 1e-2)
    b5, b8 = e[en_banda], e[en_banda & e["ok8"]]
    res["banda_definicion_corregida"] = {"envios": int(len(b8)), "variantes": int(b8["k"].nunique()), "laboratorios": int(b8["lab"].nunique()),
                                         "envios_por_grupo": {str(k): int(x) for k, x in b8["grupo"].value_counts().items()}}
    aviso("banda", res["banda_definicion_corregida"])
    nfe5 = b5[b5["grupo"] == "nfe"]
    mayor = nfe5["otros3"] > nfe5["afmax"]
    res["envios_NFE_con_AF_mayor_en_FIN_ASJ_MID"] = {"fraccion": round(float(mayor.mean()), 4),
                                                    "reparto": {k: round(float(x), 4) for k, x in (nfe5.loc[mayor, "cual3"].value_counts() / len(nfe5)).items()},
                                                    "frac_VUS_si_mayor_en_otro": round(float(nfe5.loc[mayor, "vus"].mean()), 4),
                                                    "frac_VUS_si_no": round(float(nfe5.loc[~mayor, "vus"].mean()), 4)}
    aviso("confusor", res["envios_NFE_con_AF_mayor_en_FIN_ASJ_MID"])
    base = ["lab", "cons", "sb"]
    res["OR_dentro_de_laboratorio"] = {"definicion_anterior_max5": comparar(b5, base), "definicion_corregida_max8": comparar(b8, base)}
    aviso("MH", json.dumps(res["OR_dentro_de_laboratorio"], ensure_ascii=False))
    f = e[e["fafmax_faf95_max_gen_anc"].isin(CINCO) & (e["fafmax_faf95_max"] >= 1e-3) & (e["fafmax_faf95_max"] < 1e-2) & e["ok8"]].copy()
    f["sbf"] = np.floor(4 * np.log10(f["fafmax_faf95_max"])).astype(int)
    res["OR_dentro_de_laboratorio"]["FAF95_y_max8"] = comparar(f, ["lab", "cons", "sbf"], col="fafmax_faf95_max_gen_anc")
    aviso("FAF95", json.dumps(res["OR_dentro_de_laboratorio"]["FAF95_y_max8"], ensure_ascii=False))
    h = b8[b8["nhom"].notna()].copy()
    h["tramo"] = np.digitize(h["nhom"].to_numpy(), [1, 3, 10])
    res["homocigotos_observados"] = {"envios_sin_dato": int(b8["nhom"].isna().sum()),
                                     "por_grupo": {p: {"mediana": float(t["nhom"].median()), "con_alguno": round(float((t["nhom"] >= 1).mean()), 3),
                                                       "mediana_AF_global": float(t["af_global"].median()), "mediana_alelos": float(t["AC"].median())} for p, t in h.groupby("grupo")},
                                     "OR_con_homocigotos_en_4_tramos": comparar(h, base + ["tramo"])}
    aviso("homocigotos", json.dumps(res["homocigotos_observados"], ensure_ascii=False))
    # exceso de VUS: observadas menos esperadas con la tasa de NFE del mismo laboratorio, consecuencia y sub-banda
    t = b8.groupby(base + ["grupo"], observed=True)["vus"].agg(["sum", "size"]).unstack("grupo", fill_value=0)
    ok = t[("size", "nfe")] >= 5
    tasa = t.loc[ok, ("sum", "nfe")] / t.loc[ok, ("size", "nfe")]
    res["exceso_de_VUS"] = {p.upper(): round(float((t.loc[ok, ("sum", p)] - t.loc[ok, ("size", p)] * tasa).sum()), 0) for p in OTROS}
    res["exceso_de_VUS"]["total"] = round(float(sum(res["exceso_de_VUS"].values())), 0)
    res["exceso_de_VUS"]["VUS_observadas_en_estratos_cubiertos"] = int(sum(t.loc[ok, ("sum", p)].sum() for p in OTROS))
    aviso("exceso", res["exceso_de_VUS"])
    # perfil por laboratorio: AFR frente a NFE dentro de cada laboratorio
    ya = b8[b8["grupo"].isin(["afr", "nfe"])].assign(g=lambda t: (t["grupo"] == "afr").astype(int))
    grandes = ya["lab"].value_counts().head(14).index
    res["OR_AFR_por_laboratorio"] = {str(l): {**mh(ya[ya["lab"] == l], ["cons", "sb"]), "envios": int((ya["lab"] == l).sum())} for l in grandes}
    aviso("laboratorios", json.dumps({k: x["OR"] for k, x in res["OR_AFR_por_laboratorio"].items()}, ensure_ascii=False))
    m8 = e[e["ok8"] & (e["afmax"] >= 1e-4) & (e["afmax"] < 1e-2)]
    res["modelo_dos_frecuencias"] = {"todos": modelo(m8)}
    aviso("modelo", res["modelo_dos_frecuencias"]["todos"])
    for p in OTROS:
        res["modelo_dos_frecuencias"][f"solo_{p.upper()}"] = modelo(m8[m8["grupo"] == p])
        aviso("modelo", p, res["modelo_dos_frecuencias"][f"solo_{p.upper()}"])
    (RAIZ / "results" / "verificacion_recalculo.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    aviso("TERMINADO")


if __name__ == "__main__":
    main()
