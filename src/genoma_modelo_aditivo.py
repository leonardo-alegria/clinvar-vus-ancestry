"""Genoma completo: modelo logístico con el gen como efecto fijo aditivo.

Por qué: al añadir el gen a los estratos de Mantel-Haenszel (sección 13.5 del informe) solo el 6-8 % de los envíos
cae en estratos con los dos grupos. Un modelo logístico con efectos fijos aditivos usa todos los envíos cuyo gen y
cuyo estrato tienen a la vez envíos VUS y B/LB, sin exigir que cada combinación gen x estrato tenga los dos grupos.

Datos: banda de AF máxima 0,1-1 %, definición corregida (max8), envíos VUS o B/LB (todos tienen recuento de
homocigotos). OR de VUS frente a NFE = exp(coeficiente del grupo).

Análisis principal: POR PARES (cada grupo frente a NFE en un modelo aparte), como el Mantel-Haenszel. Los estratos
de cada fila de Mantel-Haenszel entran como un solo efecto fijo y el gen se añade de forma aditiva:
  P1 estratos                              EF(lab x cons x sub-banda)                 = fila principal del MH
  P2 estratos + gen                        P1 + EF(gen)                               principal de este análisis
  P3 aditivo                               EF(lab) + EF(cons x sub-banda) + EF(gen)
  P4 estratos x homocigotos                EF(lab x cons x sub-banda x homocigotos)   = fila de 13.6 del MH
  P5 estratos x homocigotos + gen          P4 + EF(gen)
  P6 estratos x número de envíos           EF(lab x cons x sub-banda x envíos)        = fila de 13.5 del MH
  P7 estratos x número de envíos + gen     P6 + EF(gen)
  P8 estratos + homocigotos (aditivo)      P1 + EF(homocigotos)                       sensibilidad a la forma
  P9 estratos + homocigotos + gen          P8 + EF(gen)                               sensibilidad a la forma
Homocigotos: observados en gnomAD v4.1, 4 tramos (0, 1-2, 3-9, >=10). Envíos de la variante: 1, 2-3, 4-7, 8+.
Sensibilidad: los mismos modelos con los cinco grupos a la vez (NFE de referencia).

Ajuste: Newton con matrices dispersas. Se quitan antes, de forma iterativa, los niveles de cada efecto fijo sin
variación en el desenlace (todos VUS o todos B/LB), que no informan sobre el coeficiente del grupo. Una penalización
de 1e-4 en los efectos fijos (no en los grupos) fija las direcciones no identificadas.
IC95: errores robustos agrupados por gen (sandwich, corrección G/(G-1)); para P1, P2 y P5, además, remuestreo de genes
(percentil). Comprobaciones: (a) el ajustador frente a scikit-learn en un subconjunto; (b) P2 solo en genes con >= 30
y >= 100 envíos (sesgo por parámetros incidentales); (c) P2 con penalización 1e-2.

Entradas: cache/genoma/envios_max8.parquet, cache/genoma/gnomad_exomes_nhom_chr*.parquet, results/genoma_cruce.parquet
Salida:   results/genoma_modelo_aditivo_max8.json (valores sin redondear)
Uso:      python -m src.genoma_modelo_aditivo [réplicas del remuestreo de genes; por defecto 200]
          python -m src.genoma_modelo_aditivo estandarizado   (riesgos estandarizados; ver estandarizado())
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.special import expit

ROOT = Path(__file__).resolve().parent.parent
GEN = ROOT / "cache" / "genoma"
OUT = ROOT / "results"
SALIDA = OUT / "genoma_modelo_aditivo_max8.json"
GRUPOS = ("amr", "afr", "eas", "sas")  # orden de los coeficientes en el modelo conjunto; NFE es la referencia
BANDA = [("max5_af", ">=", 1e-3), ("max5_af", "<", 1e-2)]
B = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 200
SEMILLA = 2026
LAM = 1e-4

MODELOS = {
    "P1_estratos": ["estrato"],
    "P2_estratos_mas_gen": ["estrato", "gene_name"],
    "P3_aditivo_lab_mas_consxsb_mas_gen": ["lab", "cons_sb", "gene_name"],
    "P4_estratos_x_homocigotos": ["estrato_nhom"],
    "P5_estratos_x_homocigotos_mas_gen": ["estrato_nhom", "gene_name"],
    "P6_estratos_x_numero_de_envios": ["estrato_nsub"],
    "P7_estratos_x_numero_de_envios_mas_gen": ["estrato_nsub", "gene_name"],
    "P8_estratos_mas_homocigotos_aditivo": ["estrato", "nhom4"],
    "P9_estratos_mas_homocigotos_aditivo_mas_gen": ["estrato", "nhom4", "gene_name"],
}
CON_REMUESTREO = ("P1_estratos", "P2_estratos_mas_gen", "P5_estratos_x_homocigotos_mas_gen")


# ----------------------------------------------------------------------------------------------- datos
def cargar():
    cols = ["lab", "clase_envio", "chrom", "pos_1based", "ref", "alt", "gene_name", "cons", "dom5_pop", "max5_af"]
    e = pd.read_parquet(GEN / "envios_max8.parquet", columns=cols, filters=BANDA)
    e = e[e["clase_envio"].isin(["VUS", "B_LB"])].copy()
    n_banda = len(e)
    e["vus"] = (e["clase_envio"] == "VUS").astype(int)
    e["sb"] = np.floor(4 * np.log10(e["max5_af"])).astype(int)
    e["vkey"] = e["chrom"] + ":" + e["pos_1based"].astype(str) + e["ref"] + ">" + e["alt"]
    e["nsub"] = e.groupby("vkey")["vus"].transform("size")
    e["nsub_g"] = pd.cut(e["nsub"], [0, 1, 3, 7, 10**9], labels=["1", "2-3", "4-7", "8+"]).astype(str)
    arch = sorted(GEN.glob("gnomad_exomes_nhom_chr*.parquet"))
    if len(arch) != 22:
        raise SystemExit(f"faltan archivos de homocigotos: hay {len(arch)} de 22")
    nh = pd.concat([pd.read_parquet(a, columns=["chrom", "pos", "ref", "alt", "nhomalt"]) for a in arch], ignore_index=True)
    nh["vkey"] = nh["chrom"] + ":" + nh["pos"].astype(str) + nh["ref"] + ">" + nh["alt"]
    nh = nh.drop_duplicates("vkey").set_index("vkey")
    cr = pd.read_parquet(OUT / "genoma_cruce.parquet", columns=["chrom", "pos", "ref", "alt", "AC", "max5_af"], filters=BANDA)
    cr["vkey"] = cr["chrom"] + ":" + cr["pos"].astype(str) + cr["ref"] + ">" + cr["alt"]
    cr = cr.drop_duplicates("vkey").set_index("vkey")
    e["nhom"] = e["vkey"].map(nh["nhomalt"]).to_numpy()
    e["AC"] = e["vkey"].map(cr["AC"]).to_numpy()
    sin_dato = int((e["nhom"].isna() | e["AC"].isna()).sum())
    e = e[e["nhom"].notna() & e["AC"].notna()].copy()  # mismo conjunto que src.genoma_homocigotos
    e["nhom4"] = pd.cut(e["nhom"], [-1, 0, 2, 9, 1e12], labels=["0", "1-2", "3-9", ">=10"]).astype(str)
    e["cons_sb"] = e["cons"].astype(str) + "|" + e["sb"].astype(str)
    e["estrato"] = e["lab"].astype(str) + "|" + e["cons_sb"]
    e["estrato_nhom"] = e["estrato"] + "|" + e["nhom4"]
    e["estrato_nsub"] = e["estrato"] + "|" + e["nsub_g"]
    e["g"] = e["dom5_pop"].map({"nfe": 0, **{p: i + 1 for i, p in enumerate(GRUPOS)}}).astype(int)
    e = e.reset_index(drop=True)
    info = {"envios_VUS_o_BLB_en_la_banda": n_banda, "sin_recuento_de_homocigotos_o_alelos": sin_dato,
            "envios_analizados": int(len(e)), "genes": int(e["gene_name"].nunique()), "laboratorios": int(e["lab"].nunique()),
            "estratos_lab_x_cons_x_subbanda": int(e["estrato"].nunique()),
            "envios_por_grupo": e["dom5_pop"].value_counts().to_dict()}
    return e, info


# ----------------------------------------------------------------------------------------------- ajuste
def quitar_sin_variacion(y, cods):
    """Quita de forma iterativa las filas de niveles (de cualquier efecto fijo) todos VUS o todos B/LB."""
    keep = np.ones(len(y), bool)
    while True:
        cambio = False
        for c in cods:
            L = int(c.max()) + 1
            n = np.bincount(c[keep], minlength=L)
            s = np.bincount(c[keep], weights=y[keep], minlength=L)
            malo = ((s == 0) | (s == n))[c] & keep
            if malo.any():
                keep &= ~malo
                cambio = True
        if not cambio:
            return keep


def disenio(G, cods):
    """X = [indicadores de grupo (G: n x kb, 0/1) | una columna por nivel de cada efecto fijo]."""
    n, kb = G.shape
    fi, co = np.nonzero(G)
    filas, cols = [fi], [co]
    off = kb
    for c in cods:
        _, inv = np.unique(c, return_inverse=True)
        filas.append(np.arange(n))
        cols.append(off + inv)
        off += int(inv.max()) + 1
    f, c = np.concatenate(filas), np.concatenate(cols)
    return sp.csr_matrix((np.ones(len(f)), (f, c)), shape=(n, off))


def ajustar(X, y, kb, wt=None, th0=None, lam=LAM, maxit=60):
    n, P = X.shape
    wt = np.ones(n) if wt is None else wt
    pen = np.full(P, lam)
    pen[:kb] = 0.0
    th = np.zeros(P) if th0 is None else th0.copy()
    Xt = X.T.tocsr()

    def ll(t):
        eta = X @ t
        return float((wt * (y * eta - np.logaddexp(0, eta))).sum() - 0.5 * (pen * t * t).sum())

    f = ll(th)
    conv = False
    for it in range(1, maxit + 1):
        p = expit(X @ th)
        grad = Xt @ (wt * (y - p)) - pen * th
        H = (Xt @ sp.diags(wt * p * (1 - p)) @ X + sp.diags(pen)).tocsc()
        d = splu(H).solve(grad)
        paso = 1.0
        while True:
            fn = ll(th + paso * d)
            if fn >= f - 1e-9 or paso < 1e-6:
                break
            paso /= 2
        th = th + paso * d
        mejora, f = fn - f, fn
        if np.max(np.abs(paso * d[:kb])) < 1e-8 and abs(mejora) < 1e-7:
            conv = True
            break
    return th, f, it, conv


def robusto(X, y, th, kb, cluster, lam=LAM):
    """Varianza de los coeficientes de grupo: del modelo y sandwich agrupado por gen."""
    P = X.shape[1]
    pen = np.full(P, lam)
    pen[:kb] = 0.0
    p = expit(X @ th)
    Xt = X.T.tocsr()
    H = (Xt @ sp.diags(p * (1 - p)) @ X + sp.diags(pen)).tocsc()
    E = np.zeros((P, kb))
    E[:kb, :kb] = np.eye(kb)
    Ainv = splu(H).solve(E)                     # columnas de H^-1 de los coeficientes de grupo
    Z = X @ Ainv                                # n x kb
    r = y - p
    G = int(cluster.max()) + 1
    U = np.column_stack([np.bincount(cluster, weights=Z[:, j] * r, minlength=G) for j in range(kb)])
    Gn = int((np.bincount(cluster, minlength=G) > 0).sum())
    V = U.T @ U * Gn / (Gn - 1)
    return V, Ainv[:kb, :kb]


def resumen(beta, V, nombres):
    se = np.sqrt(np.diag(V))
    return {n.upper(): {"OR": float(np.exp(b)), "IC95": [float(np.exp(b - 1.959964 * s)), float(np.exp(b + 1.959964 * s))],
                        "log_OR": float(b), "EE_log": float(s)} for n, b, s in zip(nombres, beta, se)}


def preparar(e, factores, nombres):
    """nombres: grupos cuyos coeficientes se estiman (uno = por pares; los cuatro = conjunto)."""
    G = np.column_stack([(e["dom5_pop"] == p).to_numpy() for p in nombres]).astype(float)
    y = e["vus"].to_numpy().astype(float)
    cods = [pd.factorize(e[f])[0] for f in factores]
    keep = quitar_sin_variacion(y, cods)
    X = disenio(G[keep], [c[keep] for c in cods])
    gen = pd.factorize(e["gene_name"].to_numpy()[keep])[0]
    return X, y[keep], len(nombres), gen, keep


def modelo(e, factores, nombres):
    t0 = time.time()
    X, y, kb, gen, keep = preparar(e, factores, nombres)
    th, f, it, conv = ajustar(X, y, kb)
    V, Vm = robusto(X, y, th, kb, gen)
    sub = e[keep]
    directo = {}
    for p in nombres:  # envíos del grupo o de NFE que están en genes con envíos de los dos
        s = sub[sub["dom5_pop"].isin([p, "nfe"])]
        n_grupos = s.groupby("gene_name")["dom5_pop"].nunique()
        directo[p.upper()] = float((s["gene_name"].map(n_grupos) == 2).mean())
    r = {"efectos_fijos": factores, "envios_de_partida": int(len(e)), "envios_usados": int(keep.sum()),
         "fraccion_usada": float(keep.mean()), "niveles": {f: int(sub[f].nunique()) for f in factores},
         "fraccion_en_genes_con_NFE_y_el_grupo": directo,
         "iteraciones": it, "convergio": conv, "log_verosimilitud": f, "segundos": round(time.time() - t0, 1),
         "OR_IC95_robusto_por_gen": resumen(th[:kb], V, nombres),
         "OR_IC95_del_modelo": resumen(th[:kb], Vm, nombres)}
    return r, (X, y, kb, gen, th)


def remuestreo(X, y, kb, gen, th, nombres, rng):
    G = int(gen.max()) + 1
    betas, no_conv = [], 0
    t0 = time.time()
    for b in range(B):
        cuenta = np.bincount(rng.integers(0, G, G), minlength=G).astype(float)
        tb, _, _, conv = ajustar(X, y, kb, wt=cuenta[gen], th0=th)
        no_conv += not conv
        betas.append(tb[:kb])
    betas = np.exp(np.array(betas))
    return {"replicas": B, "sin_converger": no_conv, "segundos": round(time.time() - t0, 1),
            "IC95_percentil": {p.upper(): [float(np.percentile(betas[:, i], 2.5)), float(np.percentile(betas[:, i], 97.5))]
                               for i, p in enumerate(nombres)}}


def pares(e, p):
    return e[e["dom5_pop"].isin([p, "nfe"])].reset_index(drop=True)


# ----------------------------------------------------------------------------------------------- comprobaciones
def frente_a_sklearn(e):
    """P2 conjunto en los genes de los cromosomas 21 y 22, con scikit-learn (C = 1/1e-4: la misma penalización,
    aunque scikit-learn la aplica también a los coeficientes de grupo)."""
    from sklearn.linear_model import LogisticRegression
    s = e[e["chrom"].isin(["21", "chr21", "22", "chr22"])].reset_index(drop=True)
    X, y, kb, gen, keep = preparar(s, MODELOS["P2_estratos_mas_gen"], GRUPOS)
    th, *_ = ajustar(X, y, kb)
    lr = LogisticRegression(C=1 / LAM, fit_intercept=False, solver="newton-cholesky", max_iter=500, tol=1e-10)
    lr.fit(X, y)
    return {"subconjunto": "cromosomas 21 y 22, modelo P2 con los cinco grupos", "envios": int(len(y)), "columnas": int(X.shape[1]),
            "OR_este_ajustador": {p.upper(): float(np.exp(th[i])) for i, p in enumerate(GRUPOS)},
            "OR_scikit_learn": {p.upper(): float(np.exp(lr.coef_[0][i])) for i, p in enumerate(GRUPOS)}}


def guardar(res):
    SALIDA.write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")


def estandarizado():
    """La OR no es colapsable: al condicionar por un predictor fuerte (el gen) la OR condicional se aleja de 1 aunque
    no haya confusión. Para comparar modelos, cada ajuste por pares se traduce a riesgos estandarizados en los envíos
    del grupo: % de VUS observado (p1) frente al esperado con el coeficiente de grupo a cero (p0, es decir, con la
    tasa de NFE de su estrato y su gen). Se dan p1 - p0 (puntos porcentuales) y la OR marginal odds(p1)/odds(p0),
    en los envíos que usa cada modelo y sobre todos los envíos del grupo (base común a todos los modelos: las filas
    descartadas, de niveles todos VUS o todos B/LB, tienen probabilidad ajustada igual a su desenlace, así que aportan
    0 a la diferencia y su desenlace observado a p1 y p0).
    Sin IC (estimaciones puntuales, para interpretar). Salida: results/genoma_modelo_aditivo_estandarizado_max8.json"""
    e, info = cargar()
    res = {"nota": estandarizado.__doc__, "datos": info, "por_pares": {}}
    for nombre in ("P1_estratos", "P2_estratos_mas_gen", "P3_aditivo_lab_mas_consxsb_mas_gen", "P4_estratos_x_homocigotos",
                   "P5_estratos_x_homocigotos_mas_gen", "P6_estratos_x_numero_de_envios", "P7_estratos_x_numero_de_envios_mas_gen"):
        res["por_pares"][nombre] = {}
        for p in GRUPOS:
            s = pares(e, p)
            X, y, kb, gen, keep = preparar(s, MODELOS[nombre], (p,))
            th, *_ = ajustar(X, y, kb)
            eta = X @ th
            g1 = X[:, 0].toarray().ravel() > 0
            p1, p0 = float(expit(eta[g1]).mean()), float(expit(eta[g1] - th[0]).mean())
            todos = (s["dom5_pop"] == p).to_numpy()
            n_todos, q1 = int(todos.sum()), float(s["vus"].to_numpy()[todos].mean())
            q0 = q1 - (p1 - p0) * g1.sum() / n_todos
            res["por_pares"][nombre][p.upper()] = {
                "envios_del_grupo_usados": int(g1.sum()), "VUS_observado_%": 100 * float(y[g1].mean()),
                "VUS_ajustado_%": 100 * p1, "VUS_esperado_con_tasa_NFE_%": 100 * p0, "diferencia_pp": 100 * (p1 - p0),
                "OR_marginal": (p1 / (1 - p1)) / (p0 / (1 - p0)), "OR_condicional": float(np.exp(th[0])),
                "sobre_todos_los_envios_del_grupo": {"envios": n_todos, "VUS_observado_%": 100 * q1, "VUS_esperado_con_tasa_NFE_%": 100 * q0,
                                                     "diferencia_pp": 100 * (q1 - q0), "OR_marginal": (q1 / (1 - q1)) / (q0 / (1 - q0))}}
        print(nombre, json.dumps({p: [round(v["diferencia_pp"], 2), round(v["OR_marginal"], 3), round(v["OR_condicional"], 3),
                                      round(v["sobre_todos_los_envios_del_grupo"]["diferencia_pp"], 2)]
                                  for p, v in res["por_pares"][nombre].items()}), flush=True)
    # composición: tasa de VUS del gen calculada en los OTROS grupos (sin el desenlace del propio), media por envío,
    # en bruto y centrada en la media del estrato lab x cons x sub-banda
    tot = e.groupby("gene_name")["vus"].agg(["sum", "size"])
    por = e.groupby(["gene_name", "dom5_pop"])["vus"].agg(["sum", "size"])
    idx = pd.MultiIndex.from_arrays([e["gene_name"], e["dom5_pop"]])
    s_otr = e["gene_name"].map(tot["sum"]).to_numpy() - por["sum"].reindex(idx).to_numpy()
    n_otr = e["gene_name"].map(tot["size"]).to_numpy() - por["size"].reindex(idx).to_numpy()
    tasa = pd.Series(np.where(n_otr > 0, s_otr / np.maximum(n_otr, 1), np.nan), index=e.index)
    centrada = tasa - tasa.groupby(e["estrato"]).transform("mean")
    res["composicion_por_gen"] = {
        "nota": "Tasa de VUS del gen calculada en los envíos de los otros grupos; media por envío de cada grupo (puntos porcentuales).",
        "bruta_%": {p.upper(): 100 * float(x) for p, x in tasa.groupby(e["dom5_pop"]).mean().items()},
        "centrada_en_el_estrato_pp": {p.upper(): 100 * float(x) for p, x in centrada.groupby(e["dom5_pop"]).mean().items()},
        "fraccion_NFE_entre_envios_sin_homocigotos": float((e.loc[e["nhom4"] == "0", "dom5_pop"] == "nfe").mean())}
    print("composición", json.dumps(res["composicion_por_gen"], ensure_ascii=False), flush=True)
    (OUT / "genoma_modelo_aditivo_estandarizado_max8.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print("TERMINADO", flush=True)


def main():
    e, info = cargar()
    print(json.dumps(info, ensure_ascii=False), flush=True)
    res = {"banda": "AF máxima 0,1-1 %, definición corregida (max8)", "datos": info,
           "nota": ("OR de VUS frente a NFE (envíos VUS o B/LB). 'por_pares': cada grupo frente a NFE en un modelo aparte "
                    "(análisis principal, como el Mantel-Haenszel); 'conjunto': los cinco grupos en un solo modelo. Valores sin redondear."),
           "penalizacion_efectos_fijos": LAM, "remuestreo_de_genes": {"replicas": B, "semilla": SEMILLA, "modelos": list(CON_REMUESTREO)},
           "por_pares": {}, "conjunto": {}}

    res["comprobacion_frente_a_scikit_learn"] = frente_a_sklearn(e)
    print("sklearn", json.dumps(res["comprobacion_frente_a_scikit_learn"], ensure_ascii=False), flush=True)

    guardado = {}
    for nombre, fac in MODELOS.items():
        res["por_pares"][nombre] = {}
        for p in GRUPOS:
            r, objs = modelo(pares(e, p), fac, (p,))
            res["por_pares"][nombre][p.upper()] = r
            guardado[(nombre, p)] = objs
        res["conjunto"][nombre], _ = modelo(e, fac, GRUPOS)
        print(nombre, "pares", json.dumps({p: round(r["OR_IC95_robusto_por_gen"][p]["OR"], 3) for p, r in res["por_pares"][nombre].items()}),
              "conjunto", json.dumps({p: round(v["OR"], 3) for p, v in res["conjunto"][nombre]["OR_IC95_robusto_por_gen"].items()}),
              f"{sum(r['segundos'] for r in res['por_pares'][nombre].values()):.0f} s", flush=True)
        guardar(res)

    # genes grandes y otra penalización (P2, por pares)
    otras = {}
    for minimo in (30, 100):
        otras[f"P2_solo_genes_con_al_menos_{minimo}_envios"] = {}
        for p in GRUPOS:
            s = pares(e, p)
            s = s[s.groupby("gene_name")["vus"].transform("size") >= minimo].reset_index(drop=True)
            r, _ = modelo(s, MODELOS["P2_estratos_mas_gen"], (p,))
            otras[f"P2_solo_genes_con_al_menos_{minimo}_envios"][p.upper()] = {k: r[k] for k in ("envios_usados", "niveles", "OR_IC95_robusto_por_gen")}
    otras["P2_con_penalizacion_1e-2"] = {}
    for p in GRUPOS:
        X, y, kb, gen, th = guardado[("P2_estratos_mas_gen", p)]
        th2, *_ = ajustar(X, y, kb, lam=1e-2, th0=th)
        otras["P2_con_penalizacion_1e-2"][p.upper()] = float(np.exp(th2[0]))
    res["sensibilidad"] = otras
    guardar(res)
    print("sensibilidad", json.dumps({k: {p: (round(v["OR_IC95_robusto_por_gen"][p]["OR"], 3) if isinstance(v, dict) else round(v, 4)) for p, v in d.items()}
                                      for k, d in otras.items()}), flush=True)

    if B > 0:
        for i, nombre in enumerate(CON_REMUESTREO):
            for j, p in enumerate(GRUPOS):
                X, y, kb, gen, th = guardado[(nombre, p)]
                rb = remuestreo(X, y, kb, gen, th, (p,), np.random.default_rng([SEMILLA, i, j]))
                res["por_pares"][nombre][p.upper()]["remuestreo_de_genes"] = rb
                guardar(res)
                print(f"remuestreo {nombre} {p}: {json.dumps(rb['IC95_percentil'])} ({rb['segundos']:.0f} s, sin converger {rb['sin_converger']})", flush=True)
    print("TERMINADO", flush=True)


if __name__ == "__main__":
    if "estandarizado" in sys.argv[1:]:
        estandarizado()
    else:
        main()
