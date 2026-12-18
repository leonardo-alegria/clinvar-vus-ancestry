"""Verificación 5: comprobaciones pedidas por la revisión crítica externa (banda de AF máxima de 0,1-1 %).

Usa el cargador y el Mantel-Haenszel de v2_recalculo.py (independientes de src/).

A. Cifras sin ajustar y qué aporta cada variable de ajuste (¿crea el ajuste el exceso?).
B. AN mínimo por grupo y sitios sin datos en FIN, ASJ o MID (ruido de la AF máxima).
C. Por periodo de evaluación: ¿absorben los homocigotos de gnomAD v4.1 el exceso también en clasificaciones antiguas?
D. Homocigotos del propio grupo frente al total, y variantes ausentes en NFE.
E. Clasificaciones en conflicto por grupo (análisis por variante).
F. Diferencias por cromosoma.
G. Variantes con un solo envío.

Salida: results/verificacion_revision.json
Uso: python verificacion/v5_revision.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parent))
import v2_recalculo as V  # noqa: E402

OCHO, CINCO, OTROS = V.OCHO, V.CINCO, V.OTROS
BASE = ["lab", "cons", "sb"]


def cargar():
    v, _ = V.variantes()
    v["crom"] = (v["k"] // 16 // 300_000_000).astype(int)
    e = pq.read_table(V.CACHE_GENOMA / "envios.parquet", columns=["lab", "clase_envio", "anio", "chrom", "pos_1based", "ref", "alt", "gene_name", "cons"],
                      read_dictionary=["lab", "clase_envio", "chrom", "ref", "alt", "gene_name", "cons"]).to_pandas()
    e["k"] = V.clave(e["chrom"], e["pos_1based"], e["ref"], e["alt"])
    e["nsub"] = e["k"].map(e.groupby("k").size())
    cols = ["afmax", "grupo", "ok8", "af_global", "AC", "AC_nfe", "af_nfe", "crom"] + [f"AN_{g}" for g in OCHO]
    e = e.drop(columns=["chrom", "pos_1based", "ref", "alt"]).join(v.drop_duplicates("k").set_index("k")[cols], on="k", how="inner")
    e = e[e["clase_envio"].isin(["VUS", "B_LB"])].copy()
    e["vus"] = (e["clase_envio"] == "VUS").astype(int)
    e["sb"] = np.floor(4 * np.log10(e["afmax"])).astype(int)
    e["uno"] = 0
    nh = pd.concat([pq.read_table(a).to_pandas() for a in sorted((V.RAIZ / "cache" / "genoma").glob("gnomad_exomes_nhom_chr*.parquet"))], ignore_index=True)
    nh["k"] = V.clave(nh["chrom"], nh["pos"], nh["ref"], nh["alt"])
    nh = nh.drop_duplicates("k").set_index("k")
    e["nhom"] = e["k"].map(nh["nhomalt"])
    propio = np.full(len(e), np.nan)
    for g in CINCO:
        m = (e["grupo"] == g).to_numpy()
        propio[m] = e.loc[m, "k"].map(nh[f"nhomalt_{g}"]).to_numpy()
    e["nhom_propio"] = propio
    return v, e


def ors(x, estratos, col="grupo"):
    out = {}
    for p in OTROS:
        y = x[x[col].isin([p, "nfe"])].assign(g=lambda t: (t[col] == p).astype(int))
        if y["g"].nunique() < 2:
            continue
        r = V.mh(y, estratos)
        out[p.upper()] = [r["OR"], r["IC95_analitico"][0], r["IC95_analitico"][1], r["envios_en_estratos_con_los_dos_grupos"]]
    return out


def main():
    v, e = cargar()
    banda = (e["afmax"] >= 1e-3) & (e["afmax"] < 1e-2)
    b5, b8 = e[banda].copy(), e[banda & e["ok8"]].copy()
    res = {"nota": "OR de Mantel-Haenszel de VUS frente a NFE: [OR, IC95 inferior, IC95 superior, envíos en estratos con los dos grupos]. IC analítico, sin remuestreo de genes."}

    # A. sin ajustar y por variable de ajuste
    A = {"porcentaje_VUS_por_envio_sin_ajustar": {p: round(100 * float(t["vus"].mean()), 1) for p, t in b8.groupby("grupo")}}
    for nombre, estr in [("sin_ajustar", ["uno"]), ("laboratorio", ["lab"]), ("consecuencia", ["cons"]), ("sub-banda", ["sb"]),
                         ("consecuencia_x_sub-banda", ["cons", "sb"]), ("laboratorio_x_consecuencia", ["lab", "cons"]),
                         ("laboratorio_x_sub-banda", ["lab", "sb"]), ("laboratorio_x_consecuencia_x_sub-banda", BASE)]:
        A[nombre] = ors(b8, estr)
    A["solo_missense__laboratorio_x_sub-banda"] = ors(b8[b8["cons"] == "missense"], ["lab", "sb"])
    A["reparto_por_sub-banda_%"] = {p: {str(k): round(100 * float(x), 1) for k, x in t["sb"].value_counts(normalize=True).sort_index().items()} for p, t in b8.groupby("grupo")}
    A["reparto_por_consecuencia_%"] = {p: {str(k): round(100 * float(x), 1) for k, x in t["cons"].astype(str).value_counts(normalize=True).items()} for p, t in b8.groupby("grupo")}
    A["porcentaje_VUS_por_sub-banda"] = {p: {str(k): round(100 * float(x), 1) for k, x in t.groupby("sb")["vus"].mean().items()} for p, t in b8.groupby("grupo")}
    A["definicion_anterior_sin_ajustar"] = ors(b5, ["uno"])
    res["A_ajuste"] = A
    print("A", json.dumps(A, ensure_ascii=False), flush=True)

    # B. AN mínimo
    maxan = {g: float(v[f"AN_{g}"].max()) for g in OCHO}
    ok5 = np.logical_and.reduce([b8[f"AN_{g}"] >= 0.8 * maxan[g] for g in CINCO])
    ok8g = np.logical_and.reduce([b8[f"AN_{g}"] >= 0.8 * maxan[g] for g in OCHO])
    vb = v[v["ok8"] & (v["afmax"] >= 1e-3) & (v["afmax"] < 1e-2)]
    res["B_AN_minimo"] = {
        "AN_maximo_por_grupo": maxan,
        "variantes_de_la_banda_con_AN_cero": {g: int((vb[f"AN_{g}"] == 0).sum()) for g in OCHO},
        "variantes_de_la_banda_con_AN_menor_del_80%_del_maximo": {g: int((vb[f"AN_{g}"] < 0.8 * maxan[g]).sum()) for g in OCHO},
        "variantes_en_la_banda": int(len(vb)),
        "todos_los_envios": ors(b8, BASE),
        "AN_>=80%_del_maximo_en_los_5_grupos": {"envios": int(ok5.sum()), **ors(b8[ok5], BASE)},
        "AN_>=80%_del_maximo_en_los_8_grupos": {"envios": int(ok8g.sum()), **ors(b8[ok8g], BASE)}}
    print("B", json.dumps(res["B_AN_minimo"], ensure_ascii=False), flush=True)

    # C. por periodo de evaluación
    h = b8[b8["nhom"].notna()].copy()
    h["tramo"] = np.digitize(h["nhom"].to_numpy(), [1, 3, 10])
    h["tramo_propio"] = np.digitize(h["nhom_propio"].to_numpy(), [1, 3, 10])
    anio = pd.to_numeric(h["anio"], errors="coerce")
    C = {"envios_sin_fecha": int(anio.isna().sum())}
    for nombre, m in [("hasta_2019", anio <= 2019), ("2020-2023", (anio >= 2020) & (anio <= 2023)), ("desde_2024", anio >= 2024)]:
        t = h[m.fillna(False).to_numpy()]
        C[nombre] = {"envios": int(len(t)), "laboratorio_x_consecuencia_x_sub-banda": ors(t, BASE), "mas_homocigotos_observados_v4": ors(t, BASE + ["tramo"])}
    res["C_por_periodo"] = C
    print("C", json.dumps(C, ensure_ascii=False), flush=True)

    # D. homocigotos del propio grupo y variantes ausentes en NFE
    D = {"mas_homocigotos_totales": ors(h, BASE + ["tramo"]), "mas_homocigotos_del_propio_grupo": ors(h, BASE + ["tramo_propio"]),
         "fraccion_con_homocigotos_en_el_propio_grupo": {p: round(float((t["nhom_propio"] >= 1).mean()), 3) for p, t in h.groupby("grupo")},
         "ausente_en_NFE_frente_a_presente": {}}
    for p in OTROS:
        t = h[h["grupo"] == p].assign(g=lambda z: (z["AC_nfe"] == 0).astype(int))
        r1, r2 = V.mh(t, BASE), V.mh(t, BASE + ["tramo_propio"])
        D["ausente_en_NFE_frente_a_presente"][p.upper()] = {
            "fraccion_de_envios_con_variante_ausente_en_NFE": round(float(t["g"].mean()), 3),
            "OR_VUS_ausente_vs_presente": [r1["OR"]] + r1["IC95_analitico"],
            "OR_VUS_ausente_vs_presente_a_igual_homocigotos_propios": [r2["OR"]] + r2["IC95_analitico"]}
    res["D_propio_grupo"] = D
    print("D", json.dumps(D, ensure_ascii=False), flush=True)

    # E. clasificaciones en conflicto por grupo (por variante)
    res["E_clases_por_variante_%"] = {p: {str(k): round(100 * float(x), 1) for k, x in t["cv_class"].astype(str).value_counts(normalize=True).items()} for p, t in vb.groupby("grupo")}
    print("E", json.dumps(res["E_clases_por_variante_%"], ensure_ascii=False), flush=True)

    # F. por cromosoma: diferencia por variante de % VUS con NFE, y OR dentro de laboratorio
    F = {}
    for nombre, vv, ee in [("definicion_corregida", vb, b8), ("definicion_anterior", v[(v["afmax"] >= 1e-3) & (v["afmax"] < 1e-2)], b5)]:
        t = vv[vv["cv_class"].isin(["VUS", "B_LB"])].assign(vus=lambda z: (z["cv_class"] == "VUS").astype(float))
        tasa = t.groupby(["crom", "grupo"])["vus"].mean().unstack("grupo")
        positivos = {p.upper(): int((tasa[p] > tasa["nfe"]).sum()) for p in OTROS}
        dentro = {p.upper(): 0 for p in OTROS}
        for c, x in ee.groupby("crom"):
            for p, r in ors(x, BASE).items():
                dentro[p] += int(r[0] > 1)
        F[nombre] = {"cromosomas": int(tasa.shape[0]), "por_variante_diferencia_positiva_en_n_cromosomas": positivos,
                     "dentro_de_laboratorio_OR_mayor_que_1_en_n_cromosomas": dentro}
    res["F_por_cromosoma"] = F
    print("F", json.dumps(F, ensure_ascii=False), flush=True)

    # G. variantes con un solo envío
    res["G_numero_de_envios"] = {"variantes_con_un_envio": {"envios": int((b8["nsub"] == 1).sum()), **ors(b8[b8["nsub"] == 1], BASE)},
                                 "variantes_con_dos_o_mas": {"envios": int((b8["nsub"] >= 2).sum()), **ors(b8[b8["nsub"] >= 2], BASE)},
                                 "media_de_envios_por_variante": {p: round(float(t.drop_duplicates("k")["nsub"].mean()), 2) for p, t in b8.groupby("grupo")}}
    print("G", json.dumps(res["G_numero_de_envios"], ensure_ascii=False), flush=True)
    (V.RAIZ / "results" / "verificacion_revision.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print("TERMINADO", flush=True)


if __name__ == "__main__":
    main()
