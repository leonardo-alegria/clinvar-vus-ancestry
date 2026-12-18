"""Verificación 8: el análisis de mecanismo con los recuentos de gnomAD que existían en cada época.

Pedido por la revisión crítica (punto 3): los homocigotos de gnomAD v4.1 (noviembre de 2023) absorben el exceso
también en clasificaciones anteriores, que no pudieron usarlos. Aquí se repite con gnomAD v2.1.1 (exomas, 2018-2019)
y v3.1 (genomas, 2020), que son los que tenía delante quien clasificó entre 2019 y 2023.

A. Cuántos homocigotos tenía cada variante de la banda en v2.1.1 y v3.1, por grupo, frente a v4.1.
B. Por periodo de evaluación: OR dentro de laboratorio sin recuento, con los homocigotos de v4.1, con los de
   v2.1.1 y con los de v2.1.1 + v3.1. Si el mecanismo fuera «se vieron pocos homocigotos», los recuentos de la
   época deberían absorber el exceso de las clasificaciones de la época al menos tan bien como los de hoy.
C. Lo mismo con emparejamiento fino (AF máxima en 16 tramos por década y clase exacta de homocigotos).
D. Definición de la época: grupo de AF máxima, banda y sub-banda calculados con gnomAD v2.1.1 (solo si la lectura
   de las variantes vecinas a la banda está completa).

Entradas: cache/genoma/gnomad_v2v3_recuentos.parquet (o el archivo parcial mientras dura la lectura)
Salida:   results/verificacion_gnomad_v2.json
Uso: python verificacion/v8_gnomad_v2.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import v2_recalculo as V  # noqa: E402
import v5_revision as R5  # noqa: E402
import v6_emparejar as E6  # noqa: E402

BASE = ["lab", "cons", "sb"]
pd.set_option("future.no_silent_downcasting", True)
FINAL = V.RAIZ / "cache" / "genoma" / "gnomad_v2v3_recuentos.parquet"
PARCIAL = V.RAIZ / "cache" / "genoma" / "gnomad_v2v3_parcial.jsonl"
G2 = ["afr", "amr", "eas", "nfe", "sas", "fin", "asj"]
PERIODOS = [("hasta_2018", None, 2018), ("2019-2020", 2019, 2020), ("2021-2023", 2021, 2023), ("desde_2024", 2024, None)]


def leer():
    if FINAL.exists():
        t = pd.read_parquet(FINAL)
    else:
        import v8_gnomad_v2_lectura as L8
        t = L8.leer_parciales()
    p = t["id"].str.extract(r"^(chr\w+):g\.(\d+)([ACGT])>([ACGT])$")
    t["k"] = V.clave(p[0], p[1].astype(float), p[2], p[3])
    for pref in ("v2e", "v3g"):
        if f"{pref}_ambiguo" not in t:
            t[f"{pref}_ambiguo"] = False
        t[f"{pref}_presente"] = t[f"{pref}_presente"].fillna(False).astype(bool)
    return t.drop_duplicates("k").set_index("k"), FINAL.exists()


def tramo(h):
    return np.digitize(np.asarray(h, float), [1, 3, 10])


def comparar(x, estratos):
    out = {}
    for p in V.OTROS:
        y = x[x["grupo"].isin([p, "nfe"])].assign(g=lambda z: (z["grupo"] == p).astype(int))
        r = V.mh(y, estratos)
        n_g = int(y["g"].sum())
        cod = y.groupby(estratos, observed=True, sort=False).ngroup().to_numpy()
        K = int(cod.max()) + 1
        g = y["g"].to_numpy()
        comun = (np.bincount(cod, g, K) > 0) & (np.bincount(cod, 1 - g, K) > 0)
        out[p.upper()] = {"OR": r["OR"], "IC95_analitico": r["IC95_analitico"], "IC95_por_genes": V.mh_genes(y, estratos),
                          "%_del_grupo_en_casillas_con_NFE": round(100 * float(comun[cod][g == 1].mean()), 1), "envios_grupo": n_g}
    return out


def main():
    np.seterr(divide="ignore", invalid="ignore")
    t, completo = leer()
    _, e = R5.cargar()
    cols = [c for c in t.columns if c.startswith(("v2e_", "v3g_"))]
    e = e.join(t[cols], on="k")
    e["consultada"] = e["v2e_presente"].notna()
    b = e[(e["afmax"] >= 1e-3) & (e["afmax"] < 1e-2) & e["ok8"] & e["nhom"].notna()].copy()
    res = {"lectura_completa": bool(completo), "fuente": "MyVariant.info (hg38): gnomAD v2.1.1 exomas y v3.1 genomas",
           "envios_de_la_banda": int(len(b)), "envios_de_la_banda_con_variante_consultada": int(b["consultada"].sum())}
    b = b[b["consultada"] & ~b["v2e_ambiguo"].fillna(False).astype(bool) & ~b["v3g_ambiguo"].fillna(False).astype(bool)].copy()
    b["hom_v2e"] = b["v2e_hom"].fillna(0)
    b["hom_v3g"] = b["v3g_hom"].fillna(0)
    b["hom_v2v3"] = b["hom_v2e"] + b["hom_v3g"]
    b["t_v4"], b["t_v2e"], b["t_v2v3"] = tramo(b["nhom"]), tramo(b["hom_v2e"]), tramo(b["hom_v2v3"])
    res["envios_analizados"] = int(len(b))
    print("envíos", res["envios_de_la_banda"], res["envios_de_la_banda_con_variante_consultada"], res["envios_analizados"], flush=True)

    # A. descripción por grupo
    A = {}
    for p, x in b.groupby("grupo"):
        own2 = x[f"v2e_hom_{p}"].fillna(0)
        A[p] = {"envios": int(len(x)), "%_con_la_variante_en_v2.1.1_exomas": round(100 * float(x["v2e_presente"].mean()), 1),
                "%_con_la_variante_en_v3.1_genomas": round(100 * float(x["v3g_presente"].mean()), 1),
                "mediana_de_alelos_v2.1.1": float(x["v2e_ac"].fillna(0).median()), "mediana_de_alelos_v4.1": float(x["AC"].median()),
                "mediana_de_homocigotos": {"v2.1.1": float(x["hom_v2e"].median()), "v2.1.1+v3.1": float(x["hom_v2v3"].median()), "v4.1": float(x["nhom"].median())},
                "%_con_algun_homocigoto": {"v2.1.1": round(100 * float((x["hom_v2e"] >= 1).mean()), 1), "v2.1.1+v3.1": round(100 * float((x["hom_v2v3"] >= 1).mean()), 1),
                                           "v4.1": round(100 * float((x["nhom"] >= 1).mean()), 1)},
                "%_con_3_o_mas_homocigotos": {"v2.1.1": round(100 * float((x["hom_v2e"] >= 3).mean()), 1), "v2.1.1+v3.1": round(100 * float((x["hom_v2v3"] >= 3).mean()), 1),
                                              "v4.1": round(100 * float((x["nhom"] >= 3).mean()), 1)},
                "%_con_algun_homocigoto_del_propio_grupo_en_v2.1.1": round(100 * float((own2 >= 1).mean()), 1),
                "AN_mediano_del_propio_grupo_en_v2.1.1": float(x[f"v2e_an_{p}"].median())}
    res["A_homocigotos_por_version"] = A
    print("A", json.dumps(A, ensure_ascii=False), flush=True)

    # B. por periodo de evaluación
    anio = pd.to_numeric(b["anio"], errors="coerce")
    B = {"envios_sin_fecha": int(anio.isna().sum())}
    esp = {"sin recuento": BASE, "+ homocigotos de v4.1": BASE + ["t_v4"], "+ homocigotos de v2.1.1": BASE + ["t_v2e"], "+ homocigotos de v2.1.1 y v3.1": BASE + ["t_v2v3"]}
    mascaras = {n: ((anio >= (a or 0)) & (anio <= (z or 9999))).to_numpy() for n, a, z in PERIODOS}
    mascaras["hasta_2023 (anteriores a v4)"] = (anio <= 2023).to_numpy()
    mascaras["todas"] = np.ones(len(b), bool)
    for nombre, m in mascaras.items():
        x = b[m]
        B[nombre] = {"envios": int(len(x)), **{k: comparar(x, estr) for k, estr in esp.items()}}
        print("B", nombre, len(x), {k: {p: (B[nombre][k][p]["OR"], B[nombre][k][p]["IC95_por_genes"]) for p in ("AFR", "EAS")} for k in esp}, flush=True)
    res["B_por_periodo"] = B

    # C. emparejamiento fino en las clasificaciones anteriores a v4 y en las posteriores
    b["af16"] = np.floor(16 * np.log10(b["afmax"])).astype(int)
    for c in ("nhom", "hom_v2e", "hom_v2v3"):
        b["c12_" + c] = np.digitize(b[c].to_numpy(float), [1, 2, 3, 4, 5, 6, 8, 11, 16, 26, 51])
    C = {}
    for nombre in ("hasta_2023 (anteriores a v4)", "desde_2024"):
        x = b[mascaras[nombre]]
        C[nombre] = {"sin recuento (AF fina)": comparar(x, ["lab", "cons", "af16"]),
                     "+ homocigotos de v4.1 (clase exacta)": comparar(x, ["lab", "cons", "af16", "c12_nhom"]),
                     "+ homocigotos de v2.1.1 (clase exacta)": comparar(x, ["lab", "cons", "af16", "c12_hom_v2e"]),
                     "+ homocigotos de v2.1.1 y v3.1 (clase exacta)": comparar(x, ["lab", "cons", "af16", "c12_hom_v2v3"])}
        print("C", nombre, {k: {p: (q[p]["OR"], q[p]["IC95_por_genes"], q[p]["%_del_grupo_en_casillas_con_NFE"]) for p in ("AFR", "EAS")} for k, q in C[nombre].items()}, flush=True)
    res["C_emparejamiento_fino"] = C

    # D. definición de la época: todo calculado con gnomAD v2.1.1 exomas
    if completo:
        x = e[e["consultada"] & e["v2e_presente"].fillna(False).astype(bool) & ~e["v2e_ambiguo"].fillna(False).astype(bool)].copy()
        af = {g: np.where(x[f"v2e_an_{g}"].fillna(0) > 0, x[f"v2e_ac_{g}"].fillna(0) / x[f"v2e_an_{g}"].fillna(0).clip(lower=1), 0.0) for g in G2}
        m5 = np.column_stack([af[g] for g in V.CINCO])
        x["afmax2"] = m5.max(axis=1)
        x["grupo2"] = np.array(V.CINCO)[m5.argmax(axis=1)]
        ok = (x["v2e_an_nfe"].fillna(0) >= 50_000) & (x["v2e_an_amr"].fillna(0) >= 12_000) & (np.maximum(af["fin"], af["asj"]) <= x["afmax2"])
        x = x[ok & (x["afmax2"] >= 1e-3) & (x["afmax2"] < 1e-2)].copy()
        x["sb2"] = np.floor(4 * np.log10(x["afmax2"])).astype(int)
        x["t_v2e"] = tramo(x["v2e_hom"].fillna(0))
        x["grupo_v4"] = x["grupo"]
        x["grupo"] = x["grupo2"]
        a2 = pd.to_numeric(x["anio"], errors="coerce")
        D = {"nota": "Grupo de AF máxima, exclusión por FIN/ASJ, banda de 0,1-1 % y sub-banda con gnomAD v2.1.1 exomas (AN_nfe >= 50 000 y AN_amr >= 12 000). "
                     "Solo variantes con AF máxima de 0,02-5 % en v4.1, que son las consultadas.",
             "envios": int(len(x)), "envios_por_grupo": {str(k): int(n) for k, n in x["grupo"].value_counts().items()},
             "%_que_conserva_el_grupo_de_v4.1": round(100 * float((x["grupo"] == x["grupo_v4"]).mean()), 1)}
        for nombre, a, z in PERIODOS + [("todas", None, None)]:
            y = x[((a2 >= (a or 0)) & (a2 <= (z or 9999))).to_numpy()] if nombre != "todas" else x
            # v2.1.1 no tiene el grupo MID: la variante «corregida» quita además las variantes que en v4.1 son más
            # frecuentes en FIN, ASJ o MID (la misma exclusión que la definición corregida del informe)
            y8 = y[y["ok8"].to_numpy()]
            D[nombre] = {"envios": int(len(y)), "sin recuento": comparar(y, ["lab", "cons", "sb2"]), "+ homocigotos de v2.1.1": comparar(y, ["lab", "cons", "sb2", "t_v2e"]),
                         "envios_con_la_exclusion_de_v4.1": int(len(y8)), "%_de_envios_NFE_excluidos_por_v4.1": round(100 * float(1 - y8["grupo"].eq("nfe").sum() / max(1, y["grupo"].eq("nfe").sum())), 1),
                         "corregida: sin recuento": comparar(y8, ["lab", "cons", "sb2"]), "corregida: + homocigotos de v2.1.1": comparar(y8, ["lab", "cons", "sb2", "t_v2e"])}
            print("D", nombre, len(y), {k: {p: (q[p]["OR"], q[p]["IC95_por_genes"]) for p in ("AFR", "EAS", "SAS", "AMR")} for k, q in D[nombre].items() if isinstance(q, dict)}, flush=True)
        res["D_definicion_de_la_epoca"] = D
    (V.RAIZ / "results" / ("verificacion_gnomad_v2.json" if completo else "verificacion_gnomad_v2_parcial.json")).write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print("TERMINADO", flush=True)


if __name__ == "__main__":
    main()
