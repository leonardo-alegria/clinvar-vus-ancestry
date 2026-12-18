"""Verificación 7: ¿cuánto del exceso puede deberse al ruido de muestreo de la AF máxima?

Pedido por la revisión crítica (punto 6): la AF máxima es el máximo de estimaciones con ruido muy distinto entre
grupos (AN de NFE cercano a 1,2 millones; AFR, EAS y AMR entre 30 000 y 60 000). Un grupo pequeño gana el máximo
o entra en la banda por azar con más facilidad, y su AF real es entonces menor de lo que parece.

Dos simulaciones, las dos con los AN reales de cada variante y de cada grupo:

A. Ruido añadido y extrapolación (SIMEX). A los recuentos observados se les añade ruido binomial extra de tamaño
   conocido (lambda veces la varianza de muestreo: AC' ~ Binomial(AN/lambda, AC/AN)), se rehace todo (grupo de
   AF máxima, exclusión por FIN/ASJ/MID, banda, sub-banda) y se recalcula el OR con las clasificaciones reales.
   La curva del OR frente a lambda se extrapola a lambda = -1, que corresponde a frecuencias sin ruido.

B. Hipótesis nula. Se generan clasificaciones que dependen solo del laboratorio, la consecuencia y la AF máxima
   (misma función para todos los grupos, ajustada a los datos), tomando las AF observadas como verdaderas. Se
   calcula el OR sin ruido y tras volver a muestrear los recuentos con los AN reales. El OR que aparece es el
   que el ruido crea por sí solo.

Salida: results/verificacion_ruido_af.json
Uso: python verificacion/v7_ruido_af.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import sparse
from scipy.special import expit

sys.path.insert(0, str(Path(__file__).resolve().parent))
import v2_recalculo as V  # noqa: E402

OCHO, CINCO, OTROS = V.OCHO, V.CINCO, V.OTROS
I5 = [OCHO.index(g) for g in CINCO]
I3 = [OCHO.index(g) for g in ("fin", "asj", "mid")]
NFE = CINCO.index("nfe")
LAMBDAS = [0.5, 1.0, 1.5, 2.0]
R = 20
SEMILLA = 20261203


def definir(af):
    """A partir de las AF de los 8 grupos: AF máxima entre los 5, grupo, definición corregida, banda y sub-banda."""
    m5 = af[:, I5]
    afmax = m5.max(axis=1)
    grupo = m5.argmax(axis=1)
    ok = (af[:, I3].max(axis=1) <= afmax) & (afmax >= 1e-3) & (afmax < 1e-2)
    sb = np.floor(4 * np.log10(np.where(ok, afmax, 1e-3))).astype(np.int64)
    return afmax, grupo, ok, sb


def muestrear(rng, ac, an, lam):
    n = np.maximum(1, np.rint(an / lam)).astype(np.int64)
    p = np.where(an > 0, ac / np.maximum(an, 1), 0.0)
    return rng.binomial(n, p) / n


def or_mh(estrato, g, y):
    inv, _ = pd.factorize(estrato)
    K = int(inv.max()) + 1
    a, b = np.bincount(inv, g * y, K), np.bincount(inv, g * (1 - y), K)
    c, d = np.bincount(inv, (1 - g) * y, K), np.bincount(inv, (1 - g) * (1 - y), K)
    n = a + b + c + d
    return float((a * d / n).sum() / (b * c / n).sum())


def ors(iv, base, y, grupo_v, ok_v, sb_v):
    """OR dentro de laboratorio de cada grupo frente a NFE, con el grupo, la banda y la sub-banda dados por variante."""
    gr, ok, sb = grupo_v[iv], ok_v[iv], sb_v[iv]
    out = {}
    for p in OTROS:
        m = ok & ((gr == CINCO.index(p)) | (gr == NFE))
        out[p.upper()] = or_mh(base[m] * 8 + (sb[m] + 12), (gr[m] != NFE).astype(float), y[m])
    return out


def nulo(lab, cons, z, y):
    """P(VUS | laboratorio, consecuencia, AF máxima) sin término de grupo: logística con polinomio cúbico de log10 AF."""
    n = len(y)
    lab = pd.Series(lab).astype(object)
    lab = lab.where(lab.map(lab.value_counts()) >= 300, "otros")
    cl, _ = pd.factorize(lab)
    cc, _ = pd.factorize(pd.Series(cons).astype(object))
    zt = (z - z.mean()) / z.std()
    partes = [sparse.csr_matrix((np.ones(n), (np.arange(n), cl)), shape=(n, int(cl.max()) + 1))]
    m = cc > 0
    partes.append(sparse.csr_matrix((np.ones(m.sum()), (np.arange(n)[m], cc[m] - 1)), shape=(n, int(cc.max()))))
    partes.append(sparse.csr_matrix(np.column_stack([zt, zt ** 2, zt ** 3])))
    X = sparse.hstack(partes).tocsr()
    beta = np.zeros(X.shape[1])
    for it in range(100):
        p = expit(X @ beta)
        H = (X.T @ sparse.diags(p * (1 - p)) @ X).toarray() + 1e-4 * np.eye(len(beta))
        paso = np.linalg.solve(H, X.T @ (y - p) - 1e-4 * beta)
        beta += paso
        if np.abs(paso).max() < 1e-7:
            break
    return expit(X @ beta)


def main():
    v, _ = V.variantes()
    v = v[v["afmax"] >= 2e-4].drop_duplicates("k").reset_index(drop=True)
    e = pq.read_table(V.CACHE_GENOMA / "envios.parquet", columns=["lab", "clase_envio", "chrom", "pos_1based", "ref", "alt", "cons"],
                      read_dictionary=["lab", "clase_envio", "chrom", "ref", "alt", "cons"]).to_pandas()
    e = e[e["clase_envio"].isin(["VUS", "B_LB"])]
    e["k"] = V.clave(e["chrom"], e["pos_1based"], e["ref"], e["alt"])
    pos = pd.Series(np.arange(len(v)), index=v["k"].to_numpy())
    e["iv"] = e["k"].map(pos)
    e = e[e["iv"].notna()]
    usados = np.unique(e["iv"].to_numpy(np.int64))
    nuevo = np.full(len(v), -1)
    nuevo[usados] = np.arange(len(usados))
    v = v.iloc[usados].reset_index(drop=True)
    iv = nuevo[e["iv"].to_numpy(np.int64)]
    y = (e["clase_envio"] == "VUS").to_numpy(float)
    cl, _ = pd.factorize(e["lab"].astype(object))
    cc, _ = pd.factorize(e["cons"].astype(object))
    base = cl.astype(np.int64) * (int(cc.max()) + 1) + cc
    ac = v[[f"AC_{g}" for g in OCHO]].to_numpy(np.int64)
    an = v[[f"AN_{g}" for g in OCHO]].to_numpy(np.int64)
    af0 = np.where(an > 0, ac / np.maximum(an, 1), 0.0)
    afmax0, grupo0, ok0, sb0 = definir(af0)
    res = {"variantes_en_la_simulacion": int(len(v)), "envios_VUS_o_B/LB": int(len(e)), "replicas": R, "semilla": SEMILLA,
           "nota": "Variantes con AF máxima observada de 0,02-5 %; el ruido puede meterlas o sacarlas de la banda de 0,1-1 %."}
    obs = ors(iv, base, y, grupo0, ok0, sb0)
    res["OR_observado"] = {p: round(x, 3) for p, x in obs.items()}
    print("observado", res["OR_observado"], "envíos en la banda", int(ok0[iv].sum()), flush=True)

    # tamaño del ruido en la banda
    desc = {}
    for i, g in enumerate(CINCO):
        m = ok0 & (grupo0 == i)
        a = an[m, OCHO.index(g)].astype(float)
        desc[g] = {"variantes_en_la_banda": int(m.sum()), "AN_mediano": float(np.median(a)),
                   "error_relativo_mediano_de_la_AF_%": round(100 * float(np.median(np.sqrt((1 - afmax0[m]) / (afmax0[m] * a)))), 1)}
    res["ruido_por_grupo"] = desc
    print("ruido", json.dumps(desc), flush=True)

    # A. ruido añadido y extrapolación
    rng = np.random.default_rng(SEMILLA)
    curva = {p.upper(): {0.0: [obs[p.upper()]]} for p in OTROS}
    cambio = {g: [] for g in CINCO}
    for lam in LAMBDAS:
        for r in range(R):
            af = muestrear(rng, ac, an, lam)
            afmax, grupo, ok, sb = definir(af)
            o = ors(iv, base, y, grupo, ok, sb)
            for p in o:
                curva[p].setdefault(lam, []).append(o[p])
            if lam == 1.0:
                for i, g in enumerate(CINCO):
                    m = ok0 & (grupo0 == i)
                    cambio[g].append([float((ok[m] & (grupo[m] == i) & (sb[m] == sb0[m])).mean()), float((ok[m] & (grupo[m] == i)).mean()),
                                      float(np.mean(np.log10(afmax0[ok & (grupo == i)] / afmax[ok & (grupo == i)])))])
        print("lambda", lam, {p: round(float(np.mean(x[lam])), 3) for p, x in curva.items()}, flush=True)
    A = {}
    lams = np.array([0.0] + LAMBDAS)
    for p, c in curva.items():
        med = np.array([np.mean(np.log(c[l])) for l in lams])
        cuad, lin = np.polyfit(lams, med, 2), np.polyfit(lams, med, 1)
        A[p] = {"OR_por_lambda": {str(l): round(float(np.exp(m)), 3) for l, m in zip(lams, med)},
                "desviacion_entre_replicas_en_lambda_1": round(float(np.std(c[1.0])), 4),
                "OR_extrapolado_sin_ruido_cuadratica": round(float(np.exp(np.polyval(cuad, -1.0))), 3),
                "OR_extrapolado_sin_ruido_lineal": round(float(np.exp(np.polyval(lin, -1.0))), 3)}
    res["A_ruido_anadido_y_extrapolacion"] = A
    res["A_estabilidad_con_ruido_igual_al_real"] = {g: {"%_de_variantes_de_la_banda_que_conservan_grupo_y_sub-banda": round(100 * float(np.mean([x[0] for x in t])), 1),
                                                       "%_que_conservan_grupo_y_banda": round(100 * float(np.mean([x[1] for x in t])), 1),
                                                       "sobreestimacion_media_de_la_AF_de_las_que_entran_%": round(100 * float(1 - 10 ** np.mean([x[2] for x in t])), 2)}
                                                   for g, t in cambio.items()}
    print("A", json.dumps(A), flush=True)
    print("estabilidad", json.dumps(res["A_estabilidad_con_ruido_igual_al_real"]), flush=True)

    # B. hipótesis nula: clasificaciones que dependen solo de laboratorio, consecuencia y AF máxima
    pn = nulo(e["lab"].to_numpy(), e["cons"].to_numpy(), np.log10(afmax0[iv]), y)
    sin, con = {p.upper(): [] for p in OTROS}, {p.upper(): [] for p in OTROS}
    for r in range(R):
        yn = (rng.random(len(pn)) < pn).astype(float)
        o = ors(iv, base, yn, grupo0, ok0, sb0)
        af = muestrear(rng, ac, an, 1.0)
        _, grupo, ok, sb = definir(af)
        o2 = ors(iv, base, yn, grupo, ok, sb)
        for p in o:
            sin[p].append(o[p])
            con[p].append(o2[p])
    res["B_hipotesis_nula"] = {p: {"OR_sin_ruido": round(float(np.exp(np.mean(np.log(sin[p])))), 3), "OR_con_el_ruido_real": round(float(np.exp(np.mean(np.log(con[p])))), 3),
                                   "OR_atribuible_al_ruido": round(float(np.exp(np.mean(np.log(con[p])) - np.mean(np.log(sin[p])))), 3),
                                   "intervalo_entre_replicas_con_ruido": [round(float(np.percentile(con[p], 2.5)), 3), round(float(np.percentile(con[p], 97.5)), 3)]} for p in sin}
    print("B", json.dumps(res["B_hipotesis_nula"]), flush=True)
    (V.RAIZ / "results" / "verificacion_ruido_af.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print("TERMINADO", flush=True)


if __name__ == "__main__":
    main()
