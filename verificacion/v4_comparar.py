"""Verificación 4: tabla que enfrenta cada cifra del análisis original con la recalculada de forma independiente.

Lee los archivos de resultados originales (results/genoma_*) y results/verificacion_recalculo.json.
Salida: results/verificacion_comparacion.md
Uso: python verificacion/v4_comparar.py
"""
import csv
import json
from pathlib import Path

import pyarrow.parquet as pq

R = Path(__file__).resolve().parent.parent / "results"
POPS = ["AMR", "AFR", "EAS", "SAS"]


def leer(nombre):
    return json.loads((R / nombre).read_text(encoding="utf-8"))


def buscar(o, clave):
    """Primer valor cuyo nombre de clave contiene `clave`, a cualquier profundidad."""
    if isinstance(o, dict):
        for k, v in o.items():
            if clave in k:
                return v
        for v in o.values():
            r = buscar(v, clave)
            if r is not None:
                return r
    return None


def main():
    nuevo = leer("verificacion_recalculo.json")
    mec, defs, frec = leer("genoma_mecanismo_max8.json"), leer("genoma_definiciones.json"), leer("genoma_envios_frecuencia_max8.json")
    ctr, lab = leer("genoma_controles_max8.json"), leer("genoma_envios_laboratorio_max8.json")["bandas"]["0,1-1 %"]
    filas = []

    def fila(nombre, orig, rec, dec=None, nota=None):
        # estado: "sí" (idéntica), "redondeo" (difiere en la última cifra guardada) o "no"
        if dec is None:
            estado = "sí" if orig == rec else "no"
            filas.append((nombre, f"{orig:,}".replace(",", " "), f"{rec:,}".replace(",", " "), nota or estado))
        else:
            if round(float(orig), dec) == round(float(rec), dec):
                estado = "sí"
            elif abs(float(orig) - float(rec)) <= 1.01 * 10 ** -dec:
                estado = "redondeo"
            else:
                estado = "no"
            filas.append((nombre, f"{float(orig):.{dec}f}".replace(".", ","), f"{float(rec):.{dec + 1}f}".replace(".", ","), nota or estado))

    fila("Variantes cruzadas tras los filtros", pq.ParquetFile(R / "genoma_cruce.parquet").metadata.num_rows, nuevo["cruce"]["tras_filtros_AN_definicion_anterior"])
    b = nuevo["banda_definicion_corregida"]
    fila("Envíos en la banda de 0,1–1 %", lab["n_envios"], b["envios"])
    fila("Variantes en la banda", lab["n_variantes"], b["variantes"])
    fila("Laboratorios en la banda", lab["n_laboratorios"], b["laboratorios"])
    for p in ["nfe", "afr", "eas", "sas", "amr"]:
        fila(f"Envíos de máximo {p.upper()}", lab["n_por_grupo"][p], b["envios_por_grupo"][p])
    with open(R / "genoma_rezago_directo_max8.csv", encoding="utf-8") as f:
        rez = [x for x in csv.DictReader(f) if x["subconjunto"] == "todas" and x["banda"].replace(" ", "").startswith("0,1-1")]
    pv = nuevo["por_variante_banda_0,1-1%"]
    if rez:
        fila("Por variante: n de máximo NFE (VUS + B/LB)", int(float(rez[0]["n_nfe"])), pv["nfe"]["VUS"] + pv["nfe"]["B_LB"])
        fila("Por variante: % VUS en NFE", 100 * float(rez[0]["frac_vus_nfe"]), 100 * pv["nfe"]["frac_VUS_entre_VUS_y_B_LB"], 1)
        for x in rez:
            fila(f"Por variante: % VUS en {x['ancestria'].upper()}", 100 * float(x["frac_vus"]), 100 * pv[x["ancestria"]]["frac_VUS_entre_VUS_y_B_LB"], 1)
    rep = defs["envios_con_AF_mayor_en_FIN_ASJ_MID"]["reparto_en_NFE"]
    cf = nuevo["envios_NFE_con_AF_mayor_en_FIN_ASJ_MID"]
    fila("Envíos NFE con AF mayor en FIN, ASJ o MID (%)", 100 * (1 - rep["ninguno"]), 100 * cf["fraccion"], 1)
    for g in ["fin", "asj", "mid"]:
        fila(f"   de ellos, mayor en {g.upper()} (%)", 100 * rep[g], 100 * cf["reparto"][g], 1)
    o = nuevo["OR_dentro_de_laboratorio"]
    for p in POPS:
        fila(f"OR dentro de laboratorio, definición anterior, {p}", defs["definiciones"]["1_maximo_entre_5_grupos"][f"{p}_vs_NFE"]["OR"], o["definicion_anterior_max5"][p]["OR"], 2)
    for p in POPS:
        fila(f"OR dentro de laboratorio, definición corregida, {p}", mec["comparaciones"][f"{p}_vs_NFE"]["laboratorio_x_cons_x_subbanda"]["OR"], o["definicion_corregida_max8"][p]["OR"], 2)
    for p in POPS:
        fila(f"OR con FAF95 y definición corregida, {p}", defs["definiciones"]["7_FAF95_maxima_de_gnomAD_y_maximo_entre_8"][f"{p}_vs_NFE"]["OR"], o["FAF95_y_max8"][p]["OR"], 2)
    for p in POPS:
        fila(f"OR al añadir homocigotos observados, {p}", mec["comparaciones"][f"{p}_vs_NFE"]["mas_homocigotos_observados"]["OR"], nuevo["homocigotos_observados"]["OR_con_homocigotos_en_4_tramos"][p]["OR"], 2)
    for p in ["nfe", "afr", "eas", "sas", "amr"]:
        fila(f"Mediana de homocigotos observados, {p.upper()}", mec["homocigotos_observados"]["por_grupo"][p]["mediana"], nuevo["homocigotos_observados"]["por_grupo"][p]["mediana"], 0)
        fila(f"Mediana de alelos en gnomAD, {p.upper()}", mec["mediana_por_grupo"][p]["alelos_en_gnomAD"], nuevo["homocigotos_observados"]["por_grupo"][p]["mediana_alelos"], 0)
    cfa = ctr["contrafactual"]["AF_maxima_0,1-1%__lab_x_cons_x_subbanda"]
    for p in POPS:
        fila(f"Envíos VUS de más, {p}", cfa["por_grupo"][p]["VUS_de_mas"], int(nuevo["exceso_de_VUS"][p]))
    fila("Envíos VUS de más, total", cfa["total_cuatro_grupos"]["VUS_de_mas"], int(nuevo["exceso_de_VUS"]["total"]))
    for l, v in nuevo["OR_AFR_por_laboratorio"].items():
        if l in lab["por_laboratorio"] and "AFR" in lab["por_laboratorio"][l].get("OR_frente_a_NFE", {}):
            fila(f"OR de AFR en {l[:40]}", lab["por_laboratorio"][l]["OR_frente_a_NFE"]["AFR"]["OR"], v["OR"], 2)
    m = nuevo["modelo_dos_frecuencias"]
    fila("Modelo: envíos", frec["todos"]["n_envios"], m["todos"]["n_envios"],
         nota="distinto a propósito: el recálculo excluye los laboratorios con una sola clase")
    fila("Modelo: b de la AF máxima", frec["todos"]["b_AF_max"], m["todos"]["b_AF_max"], 2)
    fila("Modelo: b de la AF global", frec["todos"]["b_AF_global"], m["todos"]["b_AF_global"], 2)
    fila("Modelo: peso de la AF máxima (α)", frec["todos"]["alfa_peso_AF_max"], m["todos"]["alfa"], 2)
    for p in POPS:
        fila(f"Modelo solo {p}: b de la AF global", frec["por_grupo"][p]["b_AF_global"], m[f"solo_{p}"]["b_AF_global"], 2)
        fila(f"Modelo solo {p}: α", frec["por_grupo"][p]["alfa_peso_AF_max"], m[f"solo_{p}"]["alfa"], 2)
    carga = leer("genoma_controles.json")["carga_esperada_por_persona"]["por_grupo"]
    for p in ["nfe", "amr", "afr", "eas", "sas"]:
        fila(f"Alelos VUS esperados por persona, {p.upper()}", carga[p.upper()]["total"], nuevo["alelos_VUS_esperados_por_persona"][p], 1)
    n_ok = sum(1 for x in filas if x[3] == "sí")
    n_red = sum(1 for x in filas if x[3] == "redondeo")
    n_no = sum(1 for x in filas if x[3] == "no")
    lineas = ["# Cifras del análisis original frente al recálculo independiente", "",
              f"De {len(filas)} cifras: {n_ok} idénticas, {n_red} que difieren solo en la última cifra guardada, {n_no} distintas "
              f"y {len(filas) - n_ok - n_red - n_no} distintas a propósito. Generado por `verificacion/v4_comparar.py`.", "",
              "Los resultados originales están guardados con dos decimales; el recálculo se muestra con uno más.", "",
              "| Cifra | Análisis original | Recálculo independiente | ¿Coincide? |", "|---|---:|---:|---|"]
    lineas += [f"| {a} | {b_} | {c} | {d if d != 'no' else '**NO**'} |" for a, b_, c, d in filas]
    (R / "verificacion_comparacion.md").write_text("\n".join(lineas) + "\n", encoding="utf-8")
    print(f"total {len(filas)}: identicas {n_ok}, redondeo {n_red}, distintas {n_no}")
    for a, b_, c, d in filas:
        if d != "sí":
            print("  ", d, "|", a, "| original", b_, "| recalculo", c)


if __name__ == "__main__":
    main()
