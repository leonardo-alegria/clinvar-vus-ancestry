"""Verificación 6: emparejamiento y ponderación por frecuencia y recuento, con equilibrio de covariables y soporte común.

Pedido por la revisión crítica (punto 1): al igualar el recuento, el OR depende del recuento elegido (0,4-1,1).
Aquí se repite con dos métodos que permiten medir si los grupos quedan de verdad igualados:

1. Emparejamiento exacto en casillas finas: laboratorio x consecuencia x AF máxima en 16 tramos por década
   (en vez de 4) y, según el caso, homocigotos observados en 12 clases y número de alelos en cuartos de década.
2. Ponderación de solapamiento (overlap weights) con una puntuación de propensión: regresión logística del grupo
   sobre laboratorio, consecuencia y polinomios de las covariables. Con esos pesos las medias de las covariables
   del modelo quedan iguales en los dos grupos por construcción; el tamaño efectivo dice cuánto solapamiento hay.

Para cada especificación se da: el OR de VUS frente a NFE, la parte de cada grupo que queda en soporte común,
el tamaño efectivo y la diferencia estandarizada de medias (DEM) de cada covariable antes y después.

Banda de AF máxima de 0,1-1 %, definición corregida. Usa los cargadores de v2_recalculo.py y v5_revision.py.
Salida: results/verificacion_emparejamiento.json
Uso: python verificacion/v6_emparejar.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.special import expit

sys.path.insert(0, str(Path(__file__).resolve().parent))
import v2_recalculo as V  # noqa: E402
import v5_revision as R5  # noqa: E402

OTROS = V.OTROS
B = 500


def covariables(x):
    an = np.full(len(x), np.nan)
    for g in V.CINCO:
        m = (x["grupo"] == g).to_numpy()
        an[m] = x.loc[m, f"AN_{g}"].to_numpy(float)
    return pd.DataFrame({
        "log10 de la AF máxima": np.log10(x["afmax"].to_numpy(float)),
        "log(1 + homocigotos)": np.log1p(x["nhom"].to_numpy(float)),
        "sin homocigotos": (x["nhom"].to_numpy() == 0).astype(float),
        "log10 del número de alelos": np.log10(np.clip(x["AC"].to_numpy(float), 1, None)),
        "log10 de la AF global": np.log10(x["af_global"].to_numpy(float)),
        "log10 del AN del propio grupo": np.log10(np.clip(an, 1, None)),
        "log del número de envíos de la variante": np.log(x["nsub"].to_numpy(float)),
        "año de evaluación": pd.to_numeric(x["anio"], errors="coerce").to_numpy(float),
        "es missense": (x["cons"].astype(str) == "missense").to_numpy(float),
    }, index=x.index)


def dem(c, g, w):
    """Diferencia estandarizada de medias (grupo menos NFE) con pesos w; desviación típica sin pesos."""
    out = {}
    for k in c.columns:
        v = c[k].to_numpy(float)
        ok = ~np.isnan(v)
        a, b = ok & (g == 1), ok & (g == 0)
        s = np.sqrt((v[a].var() + v[b].var()) / 2)
        if w[a].sum() == 0 or w[b].sum() == 0 or s == 0:
            out[k] = None
            continue
        out[k] = round(float((np.average(v[a], weights=w[a]) - np.average(v[b], weights=w[b])) / s), 3)
    return out


def or_ponderado(y, g, w):
    p1, p0 = np.average(y[g == 1], weights=w[g == 1]), np.average(y[g == 0], weights=w[g == 0])
    return p1, p0, (p1 / (1 - p1)) / (p0 / (1 - p0))


def ic_genes(x, y, g, w, semilla=11):
    """IC95 del OR ponderado remuestreando genes enteros, con los pesos fijos."""
    gen, _ = pd.factorize(x["gene_name"].astype(object).where(x["gene_name"].notna(), "sin_gen"))
    G = int(gen.max()) + 1
    s = [np.bincount(gen, t, G) for t in (w * g * y, w * g, w * (1 - g) * y, w * (1 - g))]
    rng = np.random.default_rng(semilla)
    out = []
    for _ in range(B):
        m = rng.multinomial(G, np.full(G, 1.0 / G)).astype(float)
        a, na, c, nc = (float((t * m).sum()) for t in s)
        if na > 0 and nc > 0 and 0 < a < na and 0 < c < nc:
            p1, p0 = a / na, c / nc
            out.append((p1 / (1 - p1)) / (p0 / (1 - p0)))
    return [round(float(np.percentile(out, 2.5)), 3), round(float(np.percentile(out, 97.5)), 3)]


def tam_efectivo(w):
    return float(w.sum() ** 2 / (w ** 2).sum()) if w.sum() > 0 else 0.0


# ---------- 1. emparejamiento exacto en casillas finas ----------
def casillas(x, estratos, cov):
    cod = x.groupby(estratos, observed=True, sort=False).ngroup().to_numpy()
    K = int(cod.max()) + 1
    g, y = x["g"].to_numpy(), x["vus"].to_numpy(float)
    nt, nc = np.bincount(cod, g, K), np.bincount(cod, 1 - g, K)
    comun = (nt > 0) & (nc > 0)
    w = np.where(g == 1, comun[cod].astype(float), np.where(comun[cod], nt[cod] / np.clip(nc[cod], 1, None), 0.0))
    r = V.mh(x, estratos)
    p1, p0, orp = or_ponderado(y, g, w)
    return {"OR_Mantel-Haenszel": r["OR"], "IC95_analitico": r["IC95_analitico"], "IC95_por_genes": V.mh_genes(x, estratos),
            "casillas_con_los_dos_grupos": int(comun.sum()),
            "soporte_comun_%_de_los_envios_del_grupo": round(100 * float(w[g == 1].mean()), 1),
            "soporte_comun_%_de_los_envios_NFE": round(100 * float((w[g == 0] > 0).mean()), 1),
            "tamano_efectivo_NFE": round(tam_efectivo(w[g == 0])),
            "%VUS_grupo_emparejado": round(100 * p1, 1), "%VUS_NFE_emparejado": round(100 * p0, 1), "OR_de_las_tasas_emparejadas": round(float(orp), 3),
            "IC95_por_genes_de_las_tasas_emparejadas": ic_genes(x, y, g.astype(float), w),
            "DEM_despues": dem(cov, g, w)}


# ---------- 2. ponderación de solapamiento ----------
def tipificar(v):
    return (v - v.mean()) / v.std()


def polinomio(v, grado=3):
    z = tipificar(np.asarray(v, float))
    return np.column_stack([z ** k for k in range(1, grado + 1)])


def puntuacion(x, densas):
    """P(grupo | laboratorio, consecuencia, covariables): logística por Newton-Raphson con penalización mínima."""
    n = len(x)
    cl, _ = pd.factorize(x["lab"].astype(object))
    cc, _ = pd.factorize(x["cons"].astype(object))
    partes = [sparse.csr_matrix((np.ones(n), (np.arange(n), cl)), shape=(n, int(cl.max()) + 1))]
    m = cc > 0
    if cc.max() > 0:
        partes.append(sparse.csr_matrix((np.ones(m.sum()), (np.arange(n)[m], cc[m] - 1)), shape=(n, int(cc.max()))))
    partes.append(sparse.csr_matrix(np.column_stack(densas)))
    X = sparse.hstack(partes).tocsr()
    g = x["g"].to_numpy(float)
    beta = np.zeros(X.shape[1])
    pen = 1e-4 * np.eye(len(beta))
    for it in range(100):
        p = expit(X @ beta)
        H = (X.T @ sparse.diags(p * (1 - p)) @ X).toarray() + pen
        paso = np.linalg.solve(H, X.T @ (g - p) - 1e-4 * beta)
        beta += paso
        if np.abs(paso).max() < 1e-7:
            break
    return expit(X @ beta), it + 1


def solapamiento(x, densas, cov):
    e, it = puntuacion(x, densas)
    g, y = x["g"].to_numpy(), x["vus"].to_numpy(float)
    w = np.where(g == 1, 1 - e, e)
    p1, p0, orp = or_ponderado(y, g, w)
    return {"OR": round(float(orp), 3), "IC95_por_genes": ic_genes(x, y, g.astype(float), w),
            "%VUS_grupo_ponderado": round(100 * p1, 1), "%VUS_NFE_ponderado": round(100 * p0, 1),
            "tamano_efectivo_grupo": round(tam_efectivo(w[g == 1])), "tamano_efectivo_NFE": round(tam_efectivo(w[g == 0])),
            "%_del_grupo_con_puntuacion_entre_0,1_y_0,9": round(100 * float(((e > 0.1) & (e < 0.9))[g == 1].mean()), 1),
            "%_de_NFE_con_puntuacion_entre_0,1_y_0,9": round(100 * float(((e > 0.1) & (e < 0.9))[g == 0].mean()), 1),
            "puntuacion_mediana_grupo": round(float(np.median(e[g == 1])), 3), "puntuacion_mediana_NFE": round(float(np.median(e[g == 0])), 3),
            "iteraciones": it, "DEM_despues": dem(cov, g, w)}


def main():
    _, e = R5.cargar()
    b = e[(e["afmax"] >= 1e-3) & (e["afmax"] < 1e-2) & e["ok8"] & e["nhom"].notna()].copy()
    del e
    b["af16"] = np.floor(16 * np.log10(b["afmax"])).astype(int)
    b["hom12"] = np.digitize(b["nhom"].to_numpy(), [1, 2, 3, 4, 5, 6, 8, 11, 16, 26, 51])
    b["hom4"] = np.digitize(b["nhom"].to_numpy(), [1, 3, 10])
    b["ac4"] = np.floor(4 * np.log10(b["AC"].clip(lower=1))).astype(int)
    res = {"nota": "Banda de AF máxima de 0,1-1 %, definición corregida. DEM = diferencia estandarizada de medias (grupo menos NFE); "
                   "por debajo de 0,1 en valor absoluto se considera equilibrado.",
           "envios": int(len(b)), "AN_del_propio_grupo_cuantiles_5_50_95": {}}
    cv = covariables(b)
    for p, t in b.groupby("grupo"):
        res["AN_del_propio_grupo_cuantiles_5_50_95"][p] = [float(x) for x in np.percentile(10 ** cv.loc[t.index, "log10 del AN del propio grupo"], [5, 50, 95]).round(0)]
    print("AN propio", res["AN_del_propio_grupo_cuantiles_5_50_95"], flush=True)

    fino = ["lab", "cons", "af16"]
    emparejar = {"sub-banda habitual (4 tramos por década)": ["lab", "cons", "sb"],
                 "AF máxima en 16 tramos por década": fino,
                 "sub-banda + homocigotos en 4 tramos (fila del informe)": ["lab", "cons", "sb", "hom4"],
                 "AF fina + homocigotos en 12 clases": fino + ["hom12"],
                 "AF fina + alelos en cuartos de década": fino + ["ac4"],
                 "AF fina + homocigotos + alelos": fino + ["hom12", "ac4"]}
    for p in OTROS:
        x = b[b["grupo"].isin([p, "nfe"])].copy()
        x["g"] = (x["grupo"] == p).astype(int)
        c = cv.loc[x.index]
        g = x["g"].to_numpy()
        r = {"envios_grupo": int(g.sum()), "envios_NFE": int((1 - g).sum()), "DEM_antes": dem(c, g, np.ones(len(x))), "emparejamiento_exacto": {}, "ponderacion_de_solapamiento": {}}
        for nombre, estr in emparejar.items():
            r["emparejamiento_exacto"][nombre] = casillas(x, estr, c)
            q = r["emparejamiento_exacto"][nombre]
            print(p, "| casillas |", nombre, "| OR", q["OR_Mantel-Haenszel"], q["IC95_por_genes"], "| soporte", q["soporte_comun_%_de_los_envios_del_grupo"], q["soporte_comun_%_de_los_envios_NFE"],
                  "| DEM hom", q["DEM_despues"]["log(1 + homocigotos)"], "alelos", q["DEM_despues"]["log10 del número de alelos"], "AF", q["DEM_despues"]["log10 de la AF máxima"], flush=True)
        # el mismo emparejamiento fino, por separado según el número de homocigotos
        r["por_numero_de_homocigotos__AF_fina_y_clase_exacta"] = {}
        for nombre, m in {"sin homocigotos": x["nhom"] == 0, "1 o 2": (x["nhom"] >= 1) & (x["nhom"] <= 2), "3 o más": x["nhom"] >= 3}.items():
            t = x[m.to_numpy()]
            if t["g"].nunique() == 2:
                q = V.mh(t, fino + ["hom12"])
                r["por_numero_de_homocigotos__AF_fina_y_clase_exacta"][nombre] = {
                    "envios_grupo": int(t["g"].sum()), "envios_NFE": int((1 - t["g"]).sum()), "OR": q["OR"], "IC95_analitico": q["IC95_analitico"],
                    "IC95_por_genes": V.mh_genes(t, fino + ["hom12"]), "envios_en_casillas_con_los_dos_grupos": q["envios_en_estratos_con_los_dos_grupos"]}
                print(p, "| homocigotos", nombre, "|", json.dumps(r["por_numero_de_homocigotos__AF_fina_y_clase_exacta"][nombre]), flush=True)
        # ponderación: solo laboratorios con al menos 20 envíos de cada grupo
        n = x.groupby(["lab", "g"], observed=True).size().unstack("g", fill_value=0)
        labs = n.index[(n.get(0, 0) >= 20) & (n.get(1, 0) >= 20)]
        y = x[x["lab"].isin(labs)].copy()
        cy, gy = c.loc[y.index], y["g"].to_numpy()
        r["ponderacion_laboratorios"] = int(len(labs))
        r["ponderacion_%_de_envios_conservados"] = {"grupo": round(100 * float(gy.sum() / g.sum()), 1), "NFE": round(100 * float((1 - gy).sum() / (1 - g).sum()), 1)}
        af = [polinomio(np.log10(y["afmax"])), pd.get_dummies(y["sb"]).to_numpy(float)[:, 1:]]
        hom = [polinomio(np.log1p(y["nhom"])), np.column_stack([(y["nhom"] == k).to_numpy(float) for k in (0, 1, 2)])]
        ac = [polinomio(np.log10(y["AC"].clip(lower=1)))]
        for nombre, densas in {"laboratorio + consecuencia + AF máxima": af, "+ homocigotos observados": af + hom,
                               "+ número de alelos": af + ac, "+ homocigotos + número de alelos": af + hom + ac}.items():
            r["ponderacion_de_solapamiento"][nombre] = solapamiento(y, densas, cy)
            q = r["ponderacion_de_solapamiento"][nombre]
            print(p, "| pesos |", nombre, "| OR", q["OR"], q["IC95_por_genes"], "| n efectivo", q["tamano_efectivo_grupo"], q["tamano_efectivo_NFE"],
                  "| DEM hom", q["DEM_despues"]["log(1 + homocigotos)"], "alelos", q["DEM_despues"]["log10 del número de alelos"], "AFglob", q["DEM_despues"]["log10 de la AF global"], flush=True)
        res[p.upper()] = r
    (V.RAIZ / "results" / "verificacion_emparejamiento.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print("TERMINADO", flush=True)


if __name__ == "__main__":
    main()
