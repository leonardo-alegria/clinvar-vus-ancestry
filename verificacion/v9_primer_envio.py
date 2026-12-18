"""Verificación 9: solo el primer envío de cada variante (el de fecha de creación más antigua en ClinVar).

Pedido por la revisión crítica (punto 4): en las variantes con un solo envío no hay exceso en AFR, AMR ni SAS,
y el número de envíos depende en parte de la clasificación (los laboratorios ven lo que ya hay en ClinVar).
Aquí se mira la primera clasificación de cada variante, hecha cuando aún no había otras:

  1. primer envío de todas las variantes de la banda (las de un solo envío más el primero de las demás);
  2. primer envío de las variantes con varios envíos;
  3. lo mismo, solo si ese primer envío se evaluó por última vez antes de que se creara el segundo
     (clasificación «a ciegas»: seguro que no pudo ver las otras);
  4. envíos posteriores al primero, como contraste.

Las fechas de creación salen de la API de NCBI (v9_primer_envio_lectura.py). Para las variantes con un solo envío
se usa la tabla local. Banda de AF máxima de 0,1-1 %, definición corregida; OR dentro de laboratorio
(laboratorio x consecuencia x sub-banda) frente a NFE.

Salida: results/verificacion_primer_envio.json
Uso: python verificacion/v9_primer_envio.py
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parent))
import v2_recalculo as V  # noqa: E402
import v5_revision as R5  # noqa: E402

CORTE = "2026-11-01"
BASE = ["lab", "cons", "sb"]
FECHAS = V.RAIZ / "cache" / "genoma" / "clinvar_fechas_envios.parquet"
PARCIAL = V.RAIZ / "cache" / "genoma" / "clinvar_fechas_parcial.tsv"


def clase(texto):
    t = texto.lower() if isinstance(texto, str) else ""
    if "conflicting" in t:
        return "conflictiva"
    if "uncertain significance" in t:
        return "VUS"
    pat, ben = "pathogenic" in t.replace("likely benign", "").replace("benign", ""), "benign" in t
    if pat and not ben:
        return "P_LP"
    if ben and not pat:
        return "B_LB"
    return "otra"


def comparar(x, estratos=BASE):
    out = {}
    for p in V.OTROS:
        y = x[x["grupo"].isin([p, "nfe"])].assign(g=lambda t: (t["grupo"] == p).astype(int))
        if y["g"].nunique() < 2:
            continue
        r = V.mh(y, estratos)
        if not np.isfinite(r["OR"]) or r["envios_en_estratos_con_los_dos_grupos"] < 200:  # sin casillas comparables
            continue
        out[p.upper()] = {"OR": r["OR"], "IC95_analitico": r["IC95_analitico"], "IC95_por_genes": V.mh_genes(y, estratos),
                          "envios_grupo": int(y["g"].sum()), "envios_NFE": int((1 - y["g"]).sum()), "%VUS_grupo": round(100 * float(y.loc[y["g"] == 1, "vus"].mean()), 1),
                          "%VUS_NFE": round(100 * float(y.loc[y["g"] == 0, "vus"].mean()), 1)}
    return out


def main():
    np.seterr(divide="ignore", invalid="ignore")
    _, e = R5.cargar()
    b = e[(e["afmax"] >= 1e-3) & (e["afmax"] < 1e-2) & e["ok8"]].copy()
    del e
    completo = FECHAS.exists()
    t = pd.read_parquet(FECHAS) if completo else pd.read_csv(PARCIAL, sep="\t", dtype=str, quoting=csv.QUOTE_MINIMAL).drop_duplicates(["variation_id", "scv"])
    cv = pq.read_table(V.CACHE_GENOMA / "clinvar_snv.parquet", columns=["chrom", "pos", "ref", "alt", "variation_id"], read_dictionary=["chrom", "ref", "alt"]).to_pandas()
    cv["k"] = V.clave(cv["chrom"], cv["pos"], cv["ref"], cv["alt"])
    t["k"] = t["variation_id"].map(dict(zip(cv["variation_id"].astype(str), cv["k"])))
    del cv
    res = {"lectura_completa": bool(completo), "fecha_de_corte": CORTE, "envios_leidos_de_la_API": int(len(t)), "variantes_leidas_de_la_API": int(t["variation_id"].nunique())}
    t = t[t["k"].notna() & t["creado"].notna() & (t["creado"] <= CORTE)].copy()
    t["cls"] = t["texto"].map(clase)
    d1 = t.groupby("k")["creado"].transform("min")
    t["primero"] = t["creado"] == d1
    d2 = t[~t["primero"]].groupby("k")["creado"].min()
    t["d2"] = t["k"].map(d2)
    t["ciego"] = t["primero"] & t["evaluado"].notna() & (t["d2"].isna() | (t["evaluado"] < t["d2"]))
    t["vus"] = (t["cls"] == "VUS").astype(int)
    # covariables de la variante, de la tabla local
    vcov = b.drop_duplicates("k").set_index("k")[["grupo", "afmax", "sb", "cons", "gene_name", "nsub"]]
    t = t.join(vcov, on="k", how="inner")
    varios = b[b["nsub"] >= 2]
    # coherencia entre la API y la tabla local: envíos VUS o B/LB por variante
    n_api = t[t["cls"].isin(["VUS", "B_LB"])].groupby("k").size()
    n_loc = varios[varios["k"].isin(set(t["k"]))].groupby("k").size()
    junto = pd.concat([n_api.rename("api"), n_loc.rename("local")], axis=1).fillna(0)
    res["coherencia_con_la_tabla_local"] = {"variantes_comparadas": int(len(junto)), "con_el_mismo_numero_de_envios_VUS_o_B/LB": int((junto["api"] == junto["local"]).sum()),
                                            "envios_API": int(junto["api"].sum()), "envios_local": int(junto["local"].sum()),
                                            "laboratorios_de_la_API_que_no_estan_en_la_tabla_local_%": round(100 * float((~t["lab"].isin(set(b["lab"].astype(str)))).mean()), 2)}
    print("coherencia", res["coherencia_con_la_tabla_local"], flush=True)
    clasif = t[t["cls"].isin(["VUS", "B_LB"])]
    primeros = clasif[clasif["primero"]][["k", "lab", "vus", "grupo", "sb", "cons", "gene_name", "creado", "ciego"]]
    unicos = b[b["nsub"] == 1][["k", "lab", "vus", "grupo", "sb", "cons", "gene_name"]].assign(lab=lambda z: z["lab"].astype(str))
    if not completo:  # con lectura parcial, solo las variantes ya leídas
        print("AVISO: lectura parcial; resultados provisionales", flush=True)
    res["primer_envio_de_cada_variante"] = {
        "nota": "Variantes con un solo envío (tabla local) más el primer envío de las que tienen varios (API).",
        "variantes": int(unicos["k"].nunique() + primeros["k"].nunique()),
        "primer_envio_que_no_es_VUS_ni_B/LB_(excluido)": int((t["primero"] & ~t["cls"].isin(["VUS", "B_LB"])).sum()),
        **comparar(pd.concat([unicos, primeros[unicos.columns]], ignore_index=True))}
    print("1", json.dumps(res["primer_envio_de_cada_variante"], ensure_ascii=False), flush=True)
    res["variantes_con_un_solo_envio"] = comparar(unicos)
    res["primer_envio_de_las_variantes_con_varios"] = comparar(primeros)
    print("2", json.dumps(res["primer_envio_de_las_variantes_con_varios"], ensure_ascii=False), flush=True)
    res["primer_envio_evaluado_antes_de_que_existiera_el_segundo"] = {"fraccion_de_los_primeros_envios": round(float(primeros["ciego"].mean()), 3), **comparar(primeros[primeros["ciego"]])}
    print("3", json.dumps(res["primer_envio_evaluado_antes_de_que_existiera_el_segundo"], ensure_ascii=False), flush=True)
    res["primer_envio_reevaluado_despues_de_existir_otros"] = comparar(primeros[~primeros["ciego"]])
    print("3b", json.dumps(res["primer_envio_reevaluado_despues_de_existir_otros"], ensure_ascii=False), flush=True)
    res["envios_posteriores_al_primero"] = comparar(clasif[~clasif["primero"]])
    print("4", json.dumps(res["envios_posteriores_al_primero"], ensure_ascii=False), flush=True)
    # el primer envío por periodo de creación
    anio = primeros["creado"].str[:4].astype(int)
    res["primer_envio_por_periodo_de_creacion"] = {}
    for nombre, m in [("hasta_2018", anio <= 2018), ("2019-2021", (anio >= 2019) & (anio <= 2021)), ("desde_2022", anio >= 2022)]:
        res["primer_envio_por_periodo_de_creacion"][nombre] = {"envios": int(m.sum()), **comparar(primeros[m.to_numpy()])}
        print("periodo", nombre, json.dumps(res["primer_envio_por_periodo_de_creacion"][nombre], ensure_ascii=False), flush=True)
    res["anio_mediano_del_primer_envio_por_grupo"] = {p: float(np.median(anio[(primeros["grupo"] == p).to_numpy()])) for p in V.CINCO}
    res["envios_por_variante_con_varios_por_grupo"] = {p: round(float(x), 2) for p, x in clasif.groupby("grupo").size().div(clasif.groupby("grupo")["k"].nunique()).items()}
    # ¿coincide el segundo envío con el primero? (parte de los envíos posteriores que repiten la clase del primero)
    cl1 = primeros.drop_duplicates("k").set_index("k")["vus"]
    post = clasif[~clasif["primero"] & clasif["k"].isin(cl1.index)].copy()
    post["igual"] = (post["vus"].to_numpy() == post["k"].map(cl1).to_numpy()).astype(float)
    res["envios_posteriores_que_repiten_la_clase_del_primero_%"] = {p: round(100 * float(x), 1) for p, x in post.groupby("grupo")["igual"].mean().items()}
    print("resto", json.dumps({k: res[k] for k in ("anio_mediano_del_primer_envio_por_grupo", "envios_por_variante_con_varios_por_grupo", "envios_posteriores_que_repiten_la_clase_del_primero_%")}, ensure_ascii=False), flush=True)
    # por año de entrada de la variante en ClinVar: creación del primer envío (variantes con varios envíos) o,
    # como aproximación, año de evaluación del único envío (variantes con uno solo)
    ent = t.groupby("k")["creado"].min().str[:4].astype(int)
    clasif = clasif.assign(entrada=clasif["k"].map(ent).to_numpy(), anio_creacion=clasif["creado"].str[:4].astype(int).to_numpy())
    primeros = primeros.assign(entrada=primeros["k"].map(ent).to_numpy())
    un = b[b["nsub"] == 1]
    unicos = unicos.assign(entrada=pd.to_numeric(un["anio"], errors="coerce").to_numpy())
    cols = ["k", "lab", "vus", "grupo", "sb", "cons", "gene_name", "entrada"]
    prim_todos = pd.concat([unicos[cols], primeros[cols]], ignore_index=True)
    todos = pd.concat([unicos[cols], clasif[cols]], ignore_index=True)
    P4 = [("hasta_2018", 0, 2018), ("2019-2021", 2019, 2021), ("2022-2023", 2022, 2023), ("desde_2024", 2024, 9999)]
    E = {"variantes_con_un_solo_envio_sin_fecha_(excluidas)": int(unicos["entrada"].isna().sum())}
    for nombre, a, z in P4:
        m1 = ((prim_todos["entrada"] >= a) & (prim_todos["entrada"] <= z)).to_numpy()
        m2 = ((todos["entrada"] >= a) & (todos["entrada"] <= z)).to_numpy()
        m3 = ((unicos["entrada"] >= a) & (unicos["entrada"] <= z)).to_numpy()
        m4 = ((primeros["entrada"] >= a) & (primeros["entrada"] <= z)).to_numpy()
        E[nombre] = {"variantes": int(prim_todos.loc[m1, "k"].nunique()), "primer_envio": comparar(prim_todos[m1]), "todos_los_envios_de_esas_variantes": comparar(todos[m2]),
                     "solo_variantes_con_un_envio": comparar(unicos[m3]), "primer_envio_de_las_que_tienen_varios": comparar(primeros[m4]),
                     "primer_envio_a_ciegas_de_las_que_tienen_varios": comparar(primeros[m4 & primeros["ciego"].to_numpy()])}
        print("entrada", nombre, E[nombre]["variantes"], {k: {p: (q[p]["OR"], q[p]["IC95_por_genes"]) for p in q} for k, q in E[nombre].items() if isinstance(q, dict)}, flush=True)
    res["por_anio_de_entrada_de_la_variante_en_ClinVar"] = E
    # variantes que entraron hasta 2021: envíos posteriores al primero, según cuándo se crearon
    viejas = clasif[~clasif["primero"] & (clasif["entrada"] <= 2021)]
    F = {}
    for nombre, a, z in [("creados_hasta_2021", 0, 2021), ("creados_en_2022-2023", 2022, 2023), ("creados_desde_2024", 2024, 9999)]:
        m = ((viejas["anio_creacion"] >= a) & (viejas["anio_creacion"] <= z)).to_numpy()
        F[nombre] = {"envios": int(m.sum()), **comparar(viejas[m])}
        print("viejas", nombre, int(m.sum()), {p: (q["OR"], q["IC95_por_genes"]) for p, q in F[nombre].items() if isinstance(q, dict)}, flush=True)
    res["variantes_que_entraron_hasta_2021__envios_posteriores"] = F
    # las evaluaciones recientes (tabla local, año de la última evaluación), según cuándo entró la variante en ClinVar
    an = pd.to_numeric(b["anio"], errors="coerce")
    b["entrada"] = np.where(b["nsub"] == 1, an, b["k"].map(ent))
    G = {"envios_sin_anio_de_entrada": int(b["entrada"].isna().sum())}
    for per, a0, z0 in [("evaluados_en_2021-2023", 2021, 2023), ("evaluados_desde_2024", 2024, 9999)]:
        rec = b[((an >= a0) & (an <= z0)).to_numpy()]
        G[per] = {"envios": int(len(rec)), "todas_las_variantes": comparar(rec)}
        for nombre, a, z in [("variante_que_entro_hasta_2018", 0, 2018), ("variante_que_entro_en_2019-2021", 2019, 2021), ("variante_que_entro_en_2022-2023", 2022, 2023), ("variante_que_entro_desde_2024", 2024, 9999)]:
            y = rec[((rec["entrada"] >= a) & (rec["entrada"] <= z)).to_numpy()]
            if len(y) > 500:
                G[per][nombre] = {"envios": int(len(y)), **comparar(y)}
                print("recientes", per, nombre, len(y), {p: (q["OR"], q["IC95_por_genes"], q["envios_grupo"], q["envios_NFE"], q["%VUS_grupo"], q["%VUS_NFE"]) for p, q in G[per][nombre].items() if isinstance(q, dict)}, flush=True)
    res["evaluaciones_recientes_segun_la_entrada_de_la_variante"] = G
    if completo:
        (V.RAIZ / "results" / "verificacion_primer_envio.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print("TERMINADO", flush=True)


if __name__ == "__main__":
    main()
