"""Genoma completo, paso 5: tablas en Markdown a partir de los resultados (results/genoma_*).

Salida: results/genoma_tablas.md
Uso: python -m src.genoma_tablas
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results"
POPS = ("AMR", "AFR", "EAS", "SAS")
SUF = "_max8" if "max8" in sys.argv[1:] else ""  # python -m src.genoma_tablas max8


def n(x, d=2):
    return f"{x:.{d}f}".replace(".", ",")


def miles(x):
    return f"{int(round(x)):,}".replace(",", " ")


def orci(r):
    return f"{n(r['OR'])} [{n(r['IC95'][0])}–{n(r['IC95'][1])}]"


def coef(r, k):
    return f"{n(r[k]).replace('-', '−')} [{n(r[k + '_IC95'][0]).replace('-', '−')}; {n(r[k + '_IC95'][1]).replace('-', '−')}]"


def alfa(r):
    return f"{n(r['alfa_peso_AF_max'])} [{n(r['alfa_IC95'][0])}–{n(r['alfa_IC95'][1])}]"


def tabla(cab, filas):
    s = ["| " + " | ".join(cab) + " |", "|" + "|".join("---" for _ in cab) + "|"]
    s += ["| " + " | ".join(str(c) for c in f) + " |" for f in filas]
    return "\n".join(s)


def directo():
    c = pd.read_csv(OUT / f"genoma_rezago_directo{SUF}.csv")
    out = ["## Prueba directa por variante (VUS frente a B/LB, clasificación agregada de ClinVar)\n"]
    for sub in ("todas", "missense", "no_missense"):
        filas = []
        for _, r in c[c["subconjunto"] == sub].iterrows():
            filas.append([r["banda"], r["ancestria"].upper(), miles(r["n"]), n(100 * r["frac_vus"], 1), miles(r["n_nfe"]),
                          n(100 * r["frac_vus_nfe"], 1), f"{n(100 * r['dif'], 1)} [{n(100 * r['dif_ic_gen_lo'], 1)}; {n(100 * r['dif_ic_gen_hi'], 1)}]",
                          n(r["or_mh_gen"]), f"{r['q_cmh_gen']:.1e}", n(r["or_mh_cons_subbandaAF"]), f"{r['q_cmh_cons']:.1e}",
                          n(100 * r["dif_sin_top10_genes"], 1)])
        out.append(f"### {sub}\n")
        out.append(tabla(["Banda de AF máxima", "Grupo", "n", "% VUS", "n NFE", "% VUS NFE", "Diferencia, pp [IC95 por gen]",
                          "OR MH por gen", "q", "OR MH cons × sub-banda", "q", "Diferencia sin los 10 genes mayores, pp"], filas))
        out.append("")
    return "\n".join(out)


def laboratorio():
    r = json.loads((OUT / f"genoma_envios_laboratorio{SUF}.json").read_text(encoding="utf-8"))
    out = ["## Análisis por envío dentro de laboratorio\n"]
    nombres = {"cons_x_subbanda": "consecuencia × sub-banda", "laboratorio_x_cons_x_subbanda": "+ laboratorio",
               "laboratorio_x_cons_x_subbanda_x_quinquenio": "+ laboratorio + quinquenio",
               "solo_pruebas_clinicas__laboratorio_x_cons_x_subbanda": "+ laboratorio, solo pruebas clínicas",
               "variantes_con_un_solo_envio__laboratorio_x_cons_x_subbanda": "+ laboratorio, variantes con un envío",
               "variantes_con_2_o_mas_envios__laboratorio_x_cons_x_subbanda": "+ laboratorio, variantes con 2 o más envíos"}
    for banda, b in r["bandas"].items():
        out.append(f"### Banda {banda}: {miles(b['n_envios'])} envíos, {miles(b['n_variantes'])} variantes, {miles(b['n_laboratorios'])} laboratorios\n")
        out.append("Envíos por grupo: " + ", ".join(f"{k.upper()} {miles(v)}" for k, v in b["n_por_grupo"].items()) + ". "
                   "Fracción de VUS cruda: " + ", ".join(f"{k.upper()} {n(100 * v, 1)} %" for k, v in b["frac_vus_cruda"].items()) + ".\n")
        filas = [[nom] + [orci(b["comparaciones"][f"{p}_vs_NFE"][k]) for p in POPS] for k, nom in nombres.items()]
        out.append(tabla(["Estratificación (Mantel-Haenszel)"] + list(POPS), filas))
        out.append("")
        filas = [[nom] + [miles(b["comparaciones"][f"{p}_vs_NFE"][k]["envios_en_estratos"]) for p in POPS] for k, nom in nombres.items()]
        out.append("Envíos en estratos informativos:\n")
        out.append(tabla(["Estratificación"] + list(POPS), filas))
        out.append("")
        e = b["estandarizacion"]
        out.append(tabla(["Grupo", "% VUS", "% VUS NFE", "Brecha cruda (pp)", "Con la mezcla de laboratorios de NFE (pp)", "Parte explicada"],
                         [[p, n(100 * e[p]["frac_vus_observada"], 1), n(100 * e[p]["frac_vus_NFE"], 1), n(e[p]["brecha_cruda_pp"], 1),
                           n(e[p]["brecha_estandarizada_pp"], 1), f"{n(e[p]['porcentaje_de_brecha_explicado_por_mezcla'], 0)} %"] for p in POPS]))
        out.append("")
        if b["por_laboratorio"]:
            filas = [[lab, miles(x["n_envios"]), n(100 * x["frac_vus"], 1)] + [orci(x["OR_frente_a_NFE"][p]) for p in POPS]
                     for lab, x in b["por_laboratorio"].items()]
            out.append(f"Laboratorios con ≥ 2 000 envíos en la banda ({len(filas)}):\n")
            out.append(tabla(["Laboratorio", "Envíos", "% VUS"] + list(POPS), filas))
            out.append("")
            for p in POPS:
                ors = [x["OR_frente_a_NFE"][p] for x in b["por_laboratorio"].values()]
                out.append(f"- {p}: OR > 1 en {sum(o['OR'] > 1 for o in ors)} de {len(ors)}; IC95 por encima de 1 en {sum(o['IC95'][0] > 1 for o in ors)}; "
                           f"IC95 por debajo de 1 en {sum(o['IC95'][1] < 1 for o in ors)}.")
            out.append("")
            cc = b.get("concordancia_entre_laboratorios", {})
            if cc:
                out.append(tabla(["Par de laboratorios", "Variantes en común", "Concordancia", "1.º VUS, 2.º B/LB", "1.º B/LB, 2.º VUS"],
                                 [[k.replace(" | ", " / "), miles(v["variantes_en_comun"]), n(100 * v["concordancia"], 1), n(100 * v["primero_VUS_segundo_BLB"], 1),
                                   n(100 * v["primero_BLB_segundo_VUS"], 1)] for k, v in cc.items()]))
                out.append("")
            v = b.get("variantes", {})
            if v:
                out.append(tabla(["Grupo", "Variantes", "Envíos por variante", "% con un solo envío", "% todas VUS", "% discordante"],
                                 [[k.upper(), miles(x["n"]), n(x["envios_por_variante"]), n(100 * x["un_solo_envio"], 1), n(100 * x["todas_VUS"], 1),
                                   n(100 * x["discordante_VUS_y_BLB"], 1)] for k, x in v.items()]))
                out.append("")
    g = r["af_maxima_frente_a_global"]
    out.append("### AF máxima frente a AF global (envíos con AF máxima 0,01-1 %, dentro de laboratorio × consecuencia)\n")
    out.append("Mediana de AF global / AF máxima: " + ", ".join(f"{k.upper()} {n(v, 3)}" for k, v in g["razon_mediana_AF_global_sobre_AF_maxima"].items()) + ".\n")
    out.append(tabla(["OR de VUS frente a NFE"] + list(POPS),
                     [["A igual AF máxima"] + [orci(g[f"{p}_vs_NFE"]["a_igual_AF_maxima"]) for p in POPS],
                      ["A igual AF global"] + [orci(g[f"{p}_vs_NFE"]["a_igual_AF_global"]) for p in POPS]]))
    out.append("")
    return "\n".join(out)


def frecuencia():
    r = json.loads((OUT / f"genoma_envios_frecuencia{SUF}.json").read_text(encoding="utf-8"))
    filas = []

    def fila(nombre, x):
        filas.append([nombre, miles(x["n_envios"]), coef(x, "b_AF_max"), coef(x, "b_AF_global"), alfa(x)])

    fila("Todos", r["todos"])
    fila("Todos, con efecto de grupo", r["todos_con_efecto_de_grupo"])
    for k, x in r["por_periodo_de_evaluacion"].items():
        fila(f"Evaluados: {k}", x)
    for k, x in r["por_grupo"].items():
        fila(f"Solo {k}", x)
    for k, x in r["por_laboratorio"].items():
        fila(f"Laboratorio: {k}", x)
    for k, x in r.get("robustez", {}).items():
        fila(f"Robustez: {k}", x)
    out = ["## Modelo de frecuencias (AF máxima frente a AF global)\n", f"Conjunto: {r['conjunto']}. Réplicas: {r['bootstrap_por_gen']}.\n",
           tabla(["Conjunto", "Envíos", "b_max", "b_glob", "α"], filas), "",
           "Coeficientes de grupo (referencia AFR), modelo con efecto de grupo: " +
           ", ".join(f"{k.upper()} {n(v).replace('-', '−')}" for k, v in r["todos_con_efecto_de_grupo"].get("coef_grupo_vs_AFR", {}).items()) + ".", ""]
    return "\n".join(out)


def controles():
    f = OUT / f"genoma_controles{SUF}.json"
    if not f.is_file():
        return ""
    r = json.loads(f.read_text(encoding="utf-8"))
    c = r["controles"]
    nombres = {"laboratorio_x_cons_x_subbanda": "laboratorio × consecuencia × sub-banda", "mas_gen": "+ gen",
               "mas_numero_de_envios": "+ número de envíos de la variante", "mas_gen_y_numero_de_envios": "+ gen + número de envíos",
               "solo_genes_clinicos": "solo genes con ≥ 10 SNV P/LP", "resto_de_genes": "resto de genes",
               "sin_variantes_con_panel_de_expertos": "sin variantes revisadas por panel de expertos"}
    out = ["## Controles adicionales (banda 0,1-1 %)\n",
           f"{miles(c['n_envios'])} envíos; {n(100 * c['fraccion_en_genes_clinicos'], 1)} % en genes con ≥ 10 SNV P/LP; "
           f"{n(100 * c['fraccion_con_panel_de_expertos'], 2)} % de variantes con panel de expertos. Réplicas: {c['bootstrap_por_gen']}.\n",
           tabla(["Estratificación (Mantel-Haenszel)"] + list(POPS),
                 [[nom] + [orci(c["comparaciones"][f"{p}_vs_NFE"][k]) for p in POPS] for k, nom in nombres.items()]), "",
           "Envíos en estratos informativos:\n",
           tabla(["Estratificación"] + list(POPS),
                 [[nom] + [miles(c["comparaciones"][f"{p}_vs_NFE"][k]["envios_en_estratos"]) for p in POPS] for k, nom in nombres.items()]), ""]
    out.append("## VUS de más frente a la tasa de NFE del mismo estrato\n")
    for k, x in r["contrafactual"].items():
        out.append(f"### {k} (mínimo de envíos NFE por estrato: {x['minimo_de_envios_NFE_por_estrato']})\n")
        out.append(tabla(["Grupo", "Envíos", "Cobertura", "Envíos VUS", "VUS observadas (cubiertas)", "VUS esperadas", "VUS de más [IC95]", "% de las VUS observadas"],
                         [[p, miles(g["envios"]), n(100 * g["cobertura_estratos_con_NFE"], 1), miles(g["envios_VUS"]), miles(g["VUS_observadas_en_estratos_cubiertos"]),
                           miles(g["VUS_esperadas_con_tasa_NFE"]), f"{miles(g['VUS_de_mas'])} [{miles(g['VUS_de_mas_IC95'][0])}; {miles(g['VUS_de_mas_IC95'][1])}]",
                           n(g["porcentaje_de_las_VUS_observadas"], 1)] for p, g in x["por_grupo"].items()]))
        t = x["total_cuatro_grupos"]
        out.append(f"\nTotal de los cuatro grupos: {miles(t['VUS_de_mas'])} [{miles(t['IC95'][0])}; {miles(t['IC95'][1])}] envíos VUS de más "
                   f"({n(t['porcentaje_de_las_VUS_observadas'], 1)} % de las observadas). Variantes distintas con algún envío VUS: "
                   + ", ".join(f"{a.upper()} {miles(b)}" for a, b in x["variantes_distintas_con_envio_VUS"].items()) + ".\n")
    g = r.get("carga_esperada_por_persona")
    if g is None:
        return "\n".join(out)
    out.append("## Carga esperada de alelos VUS por persona (2 × AF del grupo)\n")
    out.append(f"{miles(g['variantes_VUS'])} variantes VUS; {miles(g['variantes_VUS_en_genes_clinicos'])} en genes clínicos ({g['definicion_gen_clinico']}).\n")
    claves = list(next(iter(g["por_grupo"].values())).keys())
    out.append(tabla(["Medida"] + list(g["por_grupo"].keys()), [[k] + [n(g["por_grupo"][p][k]) if isinstance(g["por_grupo"][p][k], float)
                                                                      else miles(g["por_grupo"][p][k]) for p in g["por_grupo"]] for k in claves]))
    out.append("\nRazón frente a NFE [IC95 por gen]:\n")
    claves = list(next(iter(g["razon_frente_a_NFE"].values())).keys())
    out.append(tabla(["Medida"] + list(g["razon_frente_a_NFE"].keys()),
                     [[k] + [f"{n(g['razon_frente_a_NFE'][p][k]['razon'])} [{n(g['razon_frente_a_NFE'][p][k]['IC95'][0])}–{n(g['razon_frente_a_NFE'][p][k]['IC95'][1])}]"
                             for p in g["razon_frente_a_NFE"]] for k in claves]))
    out.append("")
    f = g.get("fraccion_VUS_de_los_alelos_clasificados")
    if f:
        out.append("Fracción VUS de los alelos en variantes clasificadas (VUS o B/LB), por tramo de AF en el propio grupo [IC95 por gen]:\n")
        claves = list(next(iter(f.values())).keys())
        out.append(tabla(["Tramo"] + list(f.keys()),
                         [[k] + [f"{n(100 * f[p][k]['fraccion'], 1)} % [{n(100 * f[p][k]['IC95'][0], 1)}–{n(100 * f[p][k]['IC95'][1], 1)}]" for p in f] for k in claves]))
        out.append("\nAlelos por persona en variantes VUS / en variantes VUS o B/LB:\n")
        out.append(tabla(["Tramo"] + list(f.keys()),
                         [[k] + [f"{n(f[p][k]['alelos_VUS_por_persona'], 1)} / {n(f[p][k]['alelos_VUS_o_BLB_por_persona'], 1)}" for p in f] for k in claves]))
        out.append("")
    return "\n".join(out)


def main():
    partes = ["# Genoma completo (22 autosomas): tablas\n", directo()]
    for f in (laboratorio, frecuencia, controles):
        try:
            partes.append(f())
        except FileNotFoundError as ex:
            partes.append(f"*(falta {ex.filename})*\n")
    (OUT / f"genoma_tablas{SUF}.md").write_text("\n".join(partes), encoding="utf-8")
    print(f"escrito results/genoma_tablas{SUF}.md")


if __name__ == "__main__":
    main()
