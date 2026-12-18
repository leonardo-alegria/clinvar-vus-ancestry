"""Figuras del preprint: exceso de VUS en ClinVar según el grupo de gnomAD donde la variante es más frecuente.

No recalcula nada. Lee los resultados ya guardados y verificados en results/ y los dibuja. Si un resultado tiene versión
sin redondear en results/precision_completa/ (verificacion/v11_precision_completa.py), usa esa, para que las etiquetas
con dos decimales no dependan de un empate en el tercero.
Cada figura se guarda en PNG (300 ppp) y PDF, con un CSV de los valores dibujados.

Uso:    python src/figuras_preprint.py                 (español, en figuras/)
        python src/figuras_preprint.py --idioma en     (inglés, en figuras/en/)
        python src/figuras_preprint.py --salida DIR    (otra carpeta de salida)
Salida: figuras/fig1_definicion, fig2_emparejamiento, fig3_epoca, fig4_primer_envio, fig5_laboratorios, figS1_ruido
        (cada una en .png, .pdf y .csv). En inglés: figuras/en/fig1_definition, fig2_matching, fig3_era,
        fig4_first_submission, fig5_laboratories, figS1_noise.

Los textos de las figuras están en TEXTOS_ES y TEXTOS_EN; los nombres de laboratorio, en NOMBRES_LAB_ES y NOMBRES_LAB_EN;
las columnas del CSV en inglés, en COLUMNAS_EN. En inglés los números llevan punto decimal y coma de miles.
"""
import argparse
import json
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator  # noqa: E402
from matplotlib.transforms import blended_transform_factory  # noqa: E402

RAIZ = Path(__file__).resolve().parent.parent
RES = RAIZ / "results"
COMPLETA = RES / "precision_completa"
SAL = RAIZ / "figuras"

# Paleta: azul, naranja y aqua validados como serie categórica (separación con daltonismo ≥ 12,6 entre todos los pares).
# El gris no es una serie: marca la referencia o lo que se deja atrás. Cada serie lleva además su propia forma.
GRIS, AZUL, NARANJA, AQUA = "#7a7a7a", "#257de0", "#f47230", "#00b894"
TINTA, TINTA2, REJILLA, EJE, REF = "#191919", "#666666", "#e7e7e7", "#c2c2c2", "#8a8a8a"
GRUPOS = ["AMR", "AFR", "EAS", "SAS"]

TEXTOS_ES = {
    "decimal": ",",
    "miles": " ",
    "pct": "{} %",
    "log_corto": " (escala log.)",
    "eje_or": "OR de VUS frente a NFE, dentro de laboratorio (escala logarítmica)",
    "eje_or_corto": "OR de VUS frente a NFE",
    "ic": "OR [IC95]",
    # figura 1
    "f1_anterior": "Definición anterior: máximo entre 5 grupos",
    "f1_corregida": "Definición corregida: máximo entre 8 grupos (principal)",
    "f1_estricta": "Corregida y estricta: además, AF < 0,1 % en FIN, ASJ y MID",
    "f1_faf": "Corregida, con la FAF95 en lugar de la AF observada",
    "f1_col": "Definición corregida\nOR [IC95]",
    # figura 2
    "f2_base": "Laboratorio × consecuencia × sub-banda de AF",
    "f2_fino": "+ AF fina y homocigotos observados (emparejamiento exacto)",
    "f2_pond": "+ homocigotos observados (ponderación de solapamiento)",
    "f2_col": "Emparejamiento exacto\nOR [IC95] · envíos con pareja",
    # figura 3
    "f3_a": "a   Envíos con algún homocigoto observado",
    "f3_b": "b   Clasificaciones evaluadas hasta 2023",
    "f3_eje_a": "% de los envíos de la banda",
    "f3_sin": "Sin recuento de homocigotos",
    "f3_v2": "gnomAD v2.1.1 (2018–2019)",
    "f3_v23": "gnomAD v2.1.1 + v3.1 (2020)",
    "f3_v4": "gnomAD v4.1 (posterior; v4 de nov. 2023)",
    "f3_col": "Con v2.1.1 + v3.1\nOR [IC95]",
    # figura 4
    "f4_a": "a   Qué envíos se comparan",
    "f4_b": "b   OR según el año en que la variante entró en ClinVar",
    "f4_todos": "Todos los envíos",
    "f4_primero": "Primer envío de cada variante",
    "f4_ciegas": "Primer envío, evaluado antes de que existiera el segundo",
    "f4_col": "Primer envío\nOR [IC95]",
    "f4_periodos": ["hasta\n2018", "2019–\n2021", "2022–\n2023", "desde\n2024"],
    "f4_periodos_csv": ["hasta_2018", "2019-2021", "2022-2023", "desde_2024"],
    "f4_fila_csv": "{g}, entrada {per}",
    "f4_eje_b": "Año de entrada de la variante en ClinVar",
    "f4_todos_b": "Todos los envíos de esas variantes",
    # figura 5
    "f5_conjunto": "todos",
    "f5_eje": "OR de VUS frente a NFE (escala logarítmica)",
    "f5_serie_csv": "OR dentro del laboratorio (consecuencia × sub-banda)",
    # figura S1
    "fs_puntos": "OR con ruido añadido (media de 20 réplicas)",
    "fs_curva": "Ajuste cuadrático",
    "fs_cuad": "Extrapolación cuadrática a sin ruido",
    "fs_lin": "Extrapolación lineal a sin ruido",
    "fs_eje_x": "Ruido añadido, en múltiplos de la varianza de muestreo real (−1 = sin ruido; 0 = datos observados)",
    "fs_eje_y": "OR relativo al observado",
    "fs_titulo": "observado {o}\nsin ruido {a}–{b}",
}

TEXTOS_EN = {
    "decimal": ".",
    "miles": ",",
    "pct": "{}%",
    "log_corto": " (log scale)",
    "eje_or": "OR for VUS vs NFE, within laboratory (log scale)",
    "eje_or_corto": "OR for VUS vs NFE",
    "ic": "OR [95% CI]",
    # figure 1
    "f1_anterior": "Previous definition: maximum among 5 groups",
    "f1_corregida": "Corrected definition: maximum among 8 groups (main)",
    "f1_estricta": "Corrected and strict: also AF < 0.1% in FIN, ASJ and MID",
    "f1_faf": "Corrected, with FAF95 instead of the observed AF",
    "f1_col": "Corrected definition\nOR [95% CI]",
    # figure 2
    "f2_base": "Laboratory × consequence × AF sub-band",
    "f2_fino": "+ fine AF and observed homozygotes (exact matching)",
    "f2_pond": "+ observed homozygotes (overlap weighting)",
    "f2_col": "Exact matching\nOR [95% CI] · submissions matched",
    # figure 3
    "f3_a": "a   Any observed homozygote",
    "f3_b": "b   Classifications evaluated up to 2023",
    "f3_eje_a": "% of band submissions",
    "f3_sin": "No homozygote count",
    "f3_v2": "gnomAD v2.1.1 (2018–2019)",
    "f3_v23": "gnomAD v2.1.1 + v3.1 (2020)",
    "f3_v4": "gnomAD v4.1 (later; v4 Nov. 2023)",
    "f3_col": "With v2.1.1 + v3.1\nOR [95% CI]",
    # figure 4
    "f4_a": "a   Which submissions are compared",
    "f4_b": "b   OR by the year the variant entered ClinVar",
    "f4_todos": "All submissions",
    "f4_primero": "First submission of each variant",
    "f4_ciegas": "First submission, evaluated before the second existed",
    "f4_col": "First submission\nOR [95% CI]",
    "f4_periodos": ["up to\n2018", "2019–\n2021", "2022–\n2023", "from\n2024"],
    "f4_periodos_csv": ["up_to_2018", "2019-2021", "2022-2023", "from_2024"],
    "f4_fila_csv": "{g}, entry {per}",
    "f4_eje_b": "Year the variant entered ClinVar",
    "f4_todos_b": "All submissions of those variants",
    # figure 5
    "f5_conjunto": "all",
    "f5_eje": "OR for VUS vs NFE (log scale)",
    "f5_serie_csv": "OR within laboratory (consequence × sub-band)",
    # figure S1
    "fs_puntos": "OR with added noise (mean of 20 replicates)",
    "fs_curva": "Quadratic fit",
    "fs_cuad": "Quadratic extrapolation to no noise",
    "fs_lin": "Linear extrapolation to no noise",
    "fs_eje_x": "Added noise, in multiples of the real sampling variance (−1 = no noise; 0 = observed data)",
    "fs_eje_y": "OR relative to observed",
    "fs_titulo": "observed {o}\nno noise {a}–{b}",
}

# Nombres de archivo y columnas del CSV en inglés. En español se conservan los de siempre.
NOMBRES_FIG_EN = {"fig1_definicion": "fig1_definition", "fig2_emparejamiento": "fig2_matching", "fig3_epoca": "fig3_era",
                  "fig4_primer_envio": "fig4_first_submission", "fig5_laboratorios": "fig5_laboratories", "figS1_ruido": "figS1_noise"}
COLUMNAS_EN = {
    "figura": "figure", "panel": "panel", "fila": "row", "serie": "series", "OR": "OR",
    "IC95_inferior": "CI95_lower", "IC95_superior": "CI95_upper", "fuente": "source",
    "%_envios_del_grupo_con_pareja_NFE": "%_group_submissions_with_NFE_match",
    "tamano_efectivo_del_grupo": "effective_sample_size_of_group",
    "%_envios_con_algun_homocigoto": "%_submissions_with_any_homozygote",
    "%_del_grupo_en_casillas_con_NFE": "%_group_submissions_in_cells_with_NFE",
    "envios_del_grupo": "group_submissions", "envios_NFE": "NFE_submissions",
    "envios_del_laboratorio": "laboratory_submissions", "envios_en_estratos": "submissions_in_strata",
    "OR_relativo_al_observado": "OR_relative_to_observed",
}

IDIOMA = "es"
TEXTOS = TEXTOS_ES

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Segoe UI", "DejaVu Sans"],
    "font.size": 8, "axes.titlesize": 8.5, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "axes.labelsize": 7.5, "xtick.labelsize": 7.5, "ytick.labelsize": 8, "legend.fontsize": 7.5,
    "axes.edgecolor": EJE, "axes.linewidth": 0.8, "axes.labelcolor": TINTA2, "text.color": TINTA,
    "xtick.color": TINTA2, "ytick.color": TINTA, "xtick.major.size": 0, "ytick.major.size": 0,
    "xtick.major.pad": 3, "ytick.major.pad": 4, "pdf.fonttype": 42, "savefig.dpi": 300,
})
TAM = {"o": 6.0, "s": 5.6, "D": 4.8, "^": 6.4}


def cargar(nombre):
    """Lee un resultado; si existe su versión sin redondear (results/precision_completa/, verificacion/v11), usa esa."""
    p = COMPLETA / nombre
    return json.loads((p if p.exists() else RES / nombre).read_text(encoding="utf-8"))


def ruta_fuente(f):
    n = f.removeprefix("results/")
    return f"results/precision_completa/{n}" if (COMPLETA / n).exists() else f


def num(x, d=2):
    """Redondeo «mitad hacia arriba» (p. ej. 1,095 → 1,10). Con los valores sin redondear de results/precision_completa/
    no hay empates; con los guardados a tres decimales, un empate puede desviar la última cifra en 1."""
    r = Decimal(str(x)).quantize(Decimal(1).scaleb(-d), rounding=ROUND_HALF_UP)
    return f"{r:.{d}f}".replace(".", TEXTOS["decimal"])


def tick(v, _=None):
    return f"{v:g}".replace(".", TEXTOS["decimal"]).replace("-", "−")


def texto_ic(o, lo, hi):
    return f"{num(o)} [{num(lo)}–{num(hi)}]"


def eje_log(ax, valores, eje="x"):
    lo, hi = min(valores) / 1.1, max(valores) * 1.1
    candidatas = (0.25, 0.5, 1, 2, 4) if hi / lo > 6 else (0.5, 0.75, 1, 1.25, 1.5, 2, 3)
    marcas = [t for t in candidatas if lo <= t <= hi]
    if eje == "x":
        ax.set_xscale("log")
        ax.set_xlim(lo, hi)
        ejes = ax.xaxis
    else:
        ax.set_yscale("log")
        ax.set_ylim(lo, hi)
        ejes = ax.yaxis
    ejes.set_major_locator(FixedLocator(marcas))
    ejes.set_major_formatter(FuncFormatter(tick))
    ejes.set_minor_locator(NullLocator())
    ax.grid(axis=eje, color=REJILLA, lw=0.6)
    ax.set_axisbelow(True)


def limpiar(ax, izquierda=False):
    for s in ("top", "right") + (() if izquierda else ("left",)):
        ax.spines[s].set_visible(False)


def asa(nombre, color, marca):
    return Line2D([], [], color=color, marker=marca, ms=TAM[marca], mec="white", mew=0.9, lw=1.3, label=nombre)


def leyenda(fig, series, y=0.995, ncol=2):
    fig.legend(handles=[asa(n, c, m) for n, c, m, *_ in series], loc="upper center", bbox_to_anchor=(0.5, y), ncol=ncol,
               frameon=False, handlelength=2.0, columnspacing=1.6, labelcolor=TINTA2)


def bosque(ax, filas, series, destacar=None, columna=None, extra=None, sep=0.3):
    """Gráfico de bosque. series: (nombre, color, marca, {fila: (OR, inferior, superior)}). Primera fila y serie arriba.

    destacar: índice de la serie cuyo OR [IC95] se escribe a la derecha; extra: {fila: texto} que se añade a ese valor."""
    n = len(series)
    desp = np.linspace(sep, -sep, n) if n > 1 else np.zeros(1)
    ys = np.arange(len(filas))[::-1].astype(float)
    todos = []
    for i, ((nombre, color, marca, datos), d) in enumerate(zip(series, desp)):
        for f, y in zip(filas, ys):
            if f not in datos:
                continue
            o, lo, hi = datos[f]
            todos += [lo, hi]
            ax.plot([lo, hi], [y + d] * 2, color=color, lw=1.3, solid_capstyle="round", zorder=2)
            ax.plot([o], [y + d], marker=marca, ms=TAM[marca], color=color, mec="white", mew=0.9, ls="none", zorder=3)
            if destacar == i:
                t = texto_ic(o, lo, hi) + (f" · {extra[f]}" if extra and f in extra else "")
                ax.text(1.02, y + d, t, transform=blended_transform_factory(ax.transAxes, ax.transData), va="center", ha="left",
                        fontsize=7.5, color=TINTA)
    if destacar is not None and columna:
        ax.text(1.02, ys[0] + sep + 0.25, columna, transform=blended_transform_factory(ax.transAxes, ax.transData), va="bottom",
                ha="left", fontsize=7, color=TINTA2, linespacing=1.3)
    ax.axvline(1, color=REF, lw=0.8, zorder=1)
    eje_log(ax, todos + [1.0])
    ax.set_yticks(ys)
    ax.set_yticklabels(filas)
    ax.set_ylim(-0.6, len(filas) - 0.4)
    limpiar(ax)
    return todos


def filas_csv(figura, panel, series, extra_col=None):
    out = []
    for nombre, _, _, datos, *resto in series:
        for f, (o, lo, hi) in datos.items():
            fila = {"figura": figura, "panel": panel, "fila": f, "serie": nombre, "OR": o, "IC95_inferior": lo, "IC95_superior": hi}
            if extra_col and f in extra_col.get(nombre, {}):
                fila.update(extra_col[nombre][f])
            out.append(fila)
    return out


def guardar(fig, nombre, filas, fuentes):
    SAL.mkdir(parents=True, exist_ok=True)
    if IDIOMA == "en":
        nombre = NOMBRES_FIG_EN[nombre]
    fig.savefig(SAL / f"{nombre}.png", dpi=300, facecolor="white")
    fig.savefig(SAL / f"{nombre}.pdf", facecolor="white")
    plt.close(fig)
    t = pd.DataFrame(filas)
    t["fuente"] = ruta_fuente(fuentes) if isinstance(fuentes, str) else [ruta_fuente(f) for f in fuentes]
    for c in t.select_dtypes("float").columns:  # los valores sin redondear, con 4 decimales
        t[c] = t[c].round(4)
    if IDIOMA == "en":
        t = t.rename(columns=COLUMNAS_EN)
    t.to_csv(SAL / f"{nombre}.csv", index=False, encoding="utf-8-sig")
    print(f"  {nombre}: {len(t)} valores", flush=True)


# ---------------------------------------------------------------- figura 1: la definición del grupo
def principal():
    """Análisis principal (laboratorio × consecuencia × sub-banda) con los IC95 de 1 000 réplicas, como en la Tabla 3."""
    comp = cargar("genoma_envios_laboratorio_max8.json")["bandas"]["0,1-1 %"]["comparaciones"]
    return {g: (comp[f"{g}_vs_NFE"]["laboratorio_x_cons_x_subbanda"]["OR"], *comp[f"{g}_vs_NFE"]["laboratorio_x_cons_x_subbanda"]["IC95"]) for g in GRUPOS}


def figura1():
    defs = cargar("genoma_definiciones.json")["definiciones"]

    def de(k):
        return {g: (defs[k][f"{g}_vs_NFE"]["OR"], *defs[k][f"{g}_vs_NFE"]["IC95"]) for g in GRUPOS}

    corr = principal()
    series = [(TEXTOS["f1_anterior"], GRIS, "o", de("1_maximo_entre_5_grupos")),
              (TEXTOS["f1_corregida"], AZUL, "s", corr),
              (TEXTOS["f1_estricta"], NARANJA, "D", de("3_estricta_AF_menor_de_0,1%_en_FIN_ASJ_MID")),
              (TEXTOS["f1_faf"], AQUA, "^", de("7_FAF95_maxima_de_gnomAD_y_maximo_entre_8"))]
    fig, ax = plt.subplots(figsize=(6.9, 3.3))
    fig.subplots_adjust(left=0.07, right=0.74, top=0.80, bottom=0.14)
    bosque(ax, GRUPOS, series, destacar=1, columna=TEXTOS["f1_col"], sep=0.32)
    ax.set_xlabel(TEXTOS["eje_or"])
    leyenda(fig, series)
    fuentes = []
    filas = filas_csv("1", "", series)
    for f in filas:
        fuentes.append("results/genoma_envios_laboratorio_max8.json" if f["serie"] == TEXTOS["f1_corregida"] else "results/genoma_definiciones.json")
    guardar(fig, "fig1_definicion", filas, fuentes)


# ---------------------------------------------------------------- figura 2: emparejamiento por frecuencia y homocigotos
def figura2():
    e = cargar("verificacion_emparejamiento.json")

    def ex(g, k):
        d = e[g]["emparejamiento_exacto"][k]
        return (d["OR_Mantel-Haenszel"], *d["IC95_por_genes"])

    # La serie gris es el análisis principal: mismos OR que la fila «sub-banda habitual» de este archivo, con los IC95
    # de 1 000 réplicas de la Tabla 3 (aquí, con 200 réplicas, el de EAS sale 0,01 más bajo en cada extremo).
    base = principal()
    fino = {g: ex(g, "AF fina + homocigotos en 12 clases") for g in GRUPOS}
    pond = {g: (e[g]["ponderacion_de_solapamiento"]["+ homocigotos observados"]["OR"], *e[g]["ponderacion_de_solapamiento"]["+ homocigotos observados"]["IC95_por_genes"]) for g in GRUPOS}
    soporte = {g: e[g]["emparejamiento_exacto"]["AF fina + homocigotos en 12 clases"]["soporte_comun_%_de_los_envios_del_grupo"] for g in GRUPOS}
    efectivo = {g: e[g]["ponderacion_de_solapamiento"]["+ homocigotos observados"]["tamano_efectivo_grupo"] for g in GRUPOS}
    series = [(TEXTOS["f2_base"], GRIS, "o", base), (TEXTOS["f2_fino"], AZUL, "s", fino), (TEXTOS["f2_pond"], NARANJA, "D", pond)]
    fig, ax = plt.subplots(figsize=(6.9, 3.4))
    fig.subplots_adjust(left=0.07, right=0.69, top=0.70, bottom=0.13)
    bosque(ax, GRUPOS, series, destacar=1, columna=TEXTOS["f2_col"], extra={g: TEXTOS["pct"].format(num(soporte[g], 1)) for g in GRUPOS})
    ax.set_xlabel(TEXTOS["eje_or"])
    leyenda(fig, series, ncol=1)
    extra = {TEXTOS["f2_fino"]: {g: {"%_envios_del_grupo_con_pareja_NFE": soporte[g]} for g in GRUPOS},
             TEXTOS["f2_pond"]: {g: {"tamano_efectivo_del_grupo": efectivo[g]} for g in GRUPOS}}
    filas = filas_csv("2", "", series, extra)
    fuentes = ["results/genoma_envios_laboratorio_max8.json" if f["serie"] == TEXTOS["f2_base"] else "results/verificacion_emparejamiento.json" for f in filas]
    guardar(fig, "fig2_emparejamiento", filas, fuentes)


# ---------------------------------------------------------------- figura 3: recuentos de la época
def figura3():
    g2 = cargar("verificacion_gnomad_v2.json")
    A, B = g2["A_homocigotos_por_version"], g2["B_por_periodo"]["hasta_2023 (anteriores a v4)"]
    versiones = [("v2.1.1", TEXTOS["f3_v2"], AZUL, "s"), ("v2.1.1+v3.1", TEXTOS["f3_v23"], NARANJA, "D"), ("v4.1", TEXTOS["f3_v4"], AQUA, "^")]
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.1, 3.3), gridspec_kw={"width_ratios": [1, 1.35], "wspace": 0.28})
    fig.subplots_adjust(left=0.06, right=0.82, top=0.78, bottom=0.15)
    # a: porcentaje con algún homocigoto en cada versión
    filas_a = ["NFE", "SAS", "AMR", "EAS", "AFR"]
    ys = np.arange(len(filas_a))[::-1].astype(float)
    filas, fuentes = [], []
    for f, y in zip(filas_a, ys):
        v = [A[f.lower()]["%_con_algun_homocigoto"][k] for k, *_ in versiones]
        a.plot([min(v), max(v)], [y, y], color=EJE, lw=1.0, zorder=1)
        for (k, nombre, color, marca), x, d in zip(versiones, v, (0.14, 0.0, -0.14)):
            a.plot([x], [y + d], marker=marca, ms=TAM[marca], color=color, mec="white", mew=0.9, ls="none", zorder=3)
            filas.append({"figura": "3", "panel": "a", "fila": f, "serie": nombre, "%_envios_con_algun_homocigoto": x})
            fuentes.append("results/verificacion_gnomad_v2.json")
    a.set_xlim(0, 100)
    a.xaxis.set_major_locator(FixedLocator([0, 25, 50, 75, 100]))
    a.grid(axis="x", color=REJILLA, lw=0.6)
    a.set_axisbelow(True)
    a.set_yticks(ys)
    a.set_yticklabels(filas_a)
    a.set_ylim(-0.6, len(filas_a) - 0.4)
    a.set_xlabel(TEXTOS["f3_eje_a"])
    a.set_title(TEXTOS["f3_a"], pad=8)
    limpiar(a)
    # b: OR en las clasificaciones anteriores a gnomAD v4
    claves = [("sin recuento", TEXTOS["f3_sin"], GRIS, "o"), ("+ homocigotos de v2.1.1", TEXTOS["f3_v2"], AZUL, "s"),
              ("+ homocigotos de v2.1.1 y v3.1", TEXTOS["f3_v23"], NARANJA, "D"), ("+ homocigotos de v4.1", TEXTOS["f3_v4"], AQUA, "^")]
    series = [(nombre, color, marca, {g: (B[k][g]["OR"], *B[k][g]["IC95_por_genes"]) for g in GRUPOS}) for k, nombre, color, marca in claves]
    bosque(b, GRUPOS, series, destacar=2, columna=TEXTOS["f3_col"], sep=0.32)
    b.set_xlabel(TEXTOS["eje_or_corto"] + TEXTOS["log_corto"])
    b.set_title(TEXTOS["f3_b"], pad=8)
    leyenda(fig, [(n, c, m) for _, n, c, m in claves], ncol=2)
    extra = {nombre: {g: {"%_del_grupo_en_casillas_con_NFE": B[k][g]["%_del_grupo_en_casillas_con_NFE"], "envios_del_grupo": B[k][g]["envios_grupo"]} for g in GRUPOS}
             for k, nombre, *_ in claves}
    fb = filas_csv("3", "b", series, extra)
    guardar(fig, "fig3_epoca", filas + fb, fuentes + ["results/verificacion_gnomad_v2.json"] * len(fb))


# ---------------------------------------------------------------- figura 4: primer envío y año de entrada
def figura4():
    p = cargar("verificacion_primer_envio.json")

    def pe(d):
        return (d["OR"], *d["IC95_por_genes"])

    todos = principal()  # todos los envíos: el análisis principal, con los IC95 de la Tabla 3
    primero = {g: pe(p["primer_envio_de_cada_variante"][g]) for g in GRUPOS}
    ciegas = {g: pe(p["primer_envio_evaluado_antes_de_que_existiera_el_segundo"][g]) for g in GRUPOS}
    series = [(TEXTOS["f4_todos"], GRIS, "o", todos), (TEXTOS["f4_primero"], AZUL, "s", primero), (TEXTOS["f4_ciegas"], NARANJA, "D", ciegas)]
    fig = plt.figure(figsize=(7.1, 5.6))
    gs = fig.add_gridspec(2, 4, height_ratios=[1.1, 1], hspace=0.62, wspace=0.12, left=0.07, right=0.78, top=0.86, bottom=0.11)
    a = fig.add_subplot(gs[0, :])
    bosque(a, GRUPOS, series, destacar=1, columna=TEXTOS["f4_col"])
    a.set_xlabel(TEXTOS["eje_or"])
    a.set_title(TEXTOS["f4_a"], pad=8)
    leyenda(fig, series, ncol=2)
    filas = filas_csv("4", "a", series)
    fuentes = ["results/genoma_envios_laboratorio_max8.json" if f["serie"] == TEXTOS["f4_todos"] else "results/verificacion_primer_envio.json" for f in filas]
    # b: por año de entrada, una celda por grupo con la misma escala
    entrada = p["por_anio_de_entrada_de_la_variante_en_ClinVar"]
    periodos = ["hasta_2018", "2019-2021", "2022-2023", "desde_2024"]
    valores = [v for per in periodos for k in ("primer_envio", "todos_los_envios_de_esas_variantes") for g in GRUPOS
               for v in entrada[per][k][g]["IC95_por_genes"]]
    ejes = []
    for j, g in enumerate(GRUPOS):
        ax = fig.add_subplot(gs[1, j], sharey=ejes[0] if ejes else None)
        ejes.append(ax)
        xs = np.arange(len(periodos), dtype=float)
        for k, nombre, color, marca, d in (("todos_los_envios_de_esas_variantes", TEXTOS["f4_todos_b"], GRIS, "o", -0.14),
                                            ("primer_envio", TEXTOS["f4_primero"], AZUL, "s", 0.14)):
            for x, per, per_csv in zip(xs, periodos, TEXTOS["f4_periodos_csv"]):
                o, lo, hi = pe(entrada[per][k][g])
                ax.plot([x + d] * 2, [lo, hi], color=color, lw=1.3, solid_capstyle="round", zorder=2)
                ax.plot([x + d], [o], marker=marca, ms=TAM[marca], color=color, mec="white", mew=0.9, ls="none", zorder=3)
                filas.append({"figura": "4", "panel": "b", "fila": TEXTOS["f4_fila_csv"].format(g=g, per=per_csv), "serie": nombre, "OR": o, "IC95_inferior": lo, "IC95_superior": hi,
                              "envios_del_grupo": entrada[per][k][g]["envios_grupo"], "envios_NFE": entrada[per][k][g]["envios_NFE"]})
                fuentes.append("results/verificacion_primer_envio.json")
        ax.axhline(1, color=REF, lw=0.8, zorder=1)
        if j == 0:
            eje_log(ax, valores + [1.0], eje="y")
            ax.set_ylabel(TEXTOS["eje_or_corto"] + TEXTOS["log_corto"])
        else:
            ax.grid(axis="y", color=REJILLA, lw=0.6)
            ax.set_axisbelow(True)
            plt.setp(ax.get_yticklabels(), visible=False)
        ax.set_xticks(xs)
        ax.set_xticklabels(TEXTOS["f4_periodos"], fontsize=6.5, linespacing=1.1)
        ax.set_xlim(-0.5, len(periodos) - 0.5)
        ax.set_title(g, fontsize=8, pad=4, loc="center")
        limpiar(ax, izquierda=(j == 0))
    fig.text(0.07, ejes[0].get_position().y1 + 0.045, TEXTOS["f4_b"], fontsize=8.5, fontweight="bold", ha="left", va="bottom")
    fig.text((ejes[0].get_position().x0 + ejes[-1].get_position().x1) / 2, 0.015, TEXTOS["f4_eje_b"], ha="center", fontsize=7.5, color=TINTA2)
    guardar(fig, "fig4_primer_envio", filas, fuentes)


# ---------------------------------------------------------------- figura 5: laboratorios
NOMBRES_LAB_ES = {
    "Labcorp Genetics (formerly Invitae), Labcorp": "Labcorp Genetics (antes Invitae)",
    "PreventionGenetics, part of Exact Sciences": "PreventionGenetics",
    "CeGaT Center for Human Genetics Tuebingen": "CeGaT (Tubinga)",
    "Illumina Laboratory Services, Illumina": "Illumina Laboratory Services",
    "Breakthrough Genomics, Breakthrough Genomics": "Breakthrough Genomics",
    "Women's Health and Genetics/Laboratory Corporation of America, LabCorp": "Women's Health and Genetics (LabCorp)",
    "Eurofins Ntd Llc (ga)": "Eurofins NTD",
    "Mayo Clinic Laboratories, Mayo Clinic": "Mayo Clinic Laboratories",
    "Fulgent Genetics, Fulgent Genetics": "Fulgent Genetics",
    "ARUP Laboratories, Molecular Genetics and Genomics, ARUP Laboratories": "ARUP Laboratories",
    "Genetic Services Laboratory, University of Chicago": "Genetic Services Lab. (U. de Chicago)",
    "Clinical Genetics DNA and cytogenetics Diagnostics Lab, Erasmus MC, Erasmus Medical Center": "Erasmus MC (genética clínica)",
    "Natera, Inc.": "Natera",
    "Laboratory for Molecular Medicine, Mass General Brigham Personalized Medicine": "Lab. for Molecular Medicine (MGB)",
    "Department of Pathology and Laboratory Medicine, Sinai Health System": "Sinai Health System (patología)",
}
NOMBRES_LAB_EN = {**NOMBRES_LAB_ES,
                  "Labcorp Genetics (formerly Invitae), Labcorp": "Labcorp Genetics (formerly Invitae)",
                  "CeGaT Center for Human Genetics Tuebingen": "CeGaT (Tübingen)",
                  "Genetic Services Laboratory, University of Chicago": "Genetic Services Lab. (U. of Chicago)",
                  "Clinical Genetics DNA and cytogenetics Diagnostics Lab, Erasmus MC, Erasmus Medical Center": "Erasmus MC (clinical genetics)",
                  "Department of Pathology and Laboratory Medicine, Sinai Health System": "Sinai Health System (pathology)"}
NOMBRES_LAB = NOMBRES_LAB_ES


def figura5():
    d = cargar("genoma_envios_laboratorio_max8.json")["bandas"]["0,1-1 %"]
    labs = d["por_laboratorio"]
    orden = sorted(labs, key=lambda k: labs[k]["OR_frente_a_NFE"]["AFR"]["OR"])
    etiquetas = [f"{NOMBRES_LAB.get(k, k)} ({labs[k]['n_envios']:,})".replace(",", TEXTOS["miles"]) for k in orden]
    fig, ejes = plt.subplots(1, 2, figsize=(7.1, 5.2), sharey=True, gridspec_kw={"wspace": 0.08})
    fig.subplots_adjust(left=0.34, right=0.98, top=0.93, bottom=0.09)
    filas, fuentes = [], []
    todos = [v for k in orden for g in ("AFR", "EAS") for v in labs[k]["OR_frente_a_NFE"][g]["IC95"]]
    for ax, g in zip(ejes, ("AFR", "EAS")):
        ys = np.arange(len(orden), dtype=float)
        for k, y in zip(orden, ys):
            o = labs[k]["OR_frente_a_NFE"][g]
            ax.plot(o["IC95"], [y, y], color=AZUL, lw=1.3, solid_capstyle="round", zorder=2)
            ax.plot([o["OR"]], [y], marker="s", ms=TAM["s"], color=AZUL, mec="white", mew=0.9, ls="none", zorder=3)
            filas.append({"figura": "5", "panel": g, "fila": k, "serie": TEXTOS["f5_serie_csv"], "OR": o["OR"],
                          "IC95_inferior": o["IC95"][0], "IC95_superior": o["IC95"][1], "envios_del_laboratorio": labs[k]["n_envios"],
                          "envios_en_estratos": o["envios_en_estratos"]})
            fuentes.append("results/genoma_envios_laboratorio_max8.json")
        conjunto = d["comparaciones"][f"{g}_vs_NFE"]["laboratorio_x_cons_x_subbanda"]["OR"]
        ax.axvline(1, color=REF, lw=0.8, zorder=1)
        ax.axvline(conjunto, color=AZUL, lw=1.0, alpha=0.35, zorder=1)
        eje_log(ax, todos + [1.0])
        ax.text(conjunto, len(orden) - 0.35, f"{TEXTOS['f5_conjunto']}: {num(conjunto)}", ha="center", va="bottom", fontsize=7, color=TINTA2)
        ax.set_title(g, pad=12)
        ax.set_xlabel(TEXTOS["f5_eje"])
        ax.set_ylim(-0.7, len(orden) - 0.1)
        limpiar(ax)
    ejes[0].set_yticks(np.arange(len(orden)))
    ejes[0].set_yticklabels(etiquetas, fontsize=7.2)
    guardar(fig, "fig5_laboratorios", filas, fuentes)


# ---------------------------------------------------------------- figura S1: ruido de la AF máxima
def figuraS1():
    r = cargar("verificacion_ruido_af.json")["A_ruido_anadido_y_extrapolacion"]
    fig, ejes = plt.subplots(1, 4, figsize=(7.1, 2.9), sharey=True, gridspec_kw={"wspace": 0.1})
    fig.subplots_adjust(left=0.08, right=0.99, top=0.68, bottom=0.2)
    filas, fuentes = [], []
    rel = []
    for g in GRUPOS:
        o0 = r[g]["OR_por_lambda"]["0.0"]
        rel += [v / o0 for v in r[g]["OR_por_lambda"].values()] + [r[g]["OR_extrapolado_sin_ruido_cuadratica"] / o0, r[g]["OR_extrapolado_sin_ruido_lineal"] / o0]
    for ax, g in zip(ejes, GRUPOS):
        lam = np.array([float(k) for k in r[g]["OR_por_lambda"]])
        ors = np.array(list(r[g]["OR_por_lambda"].values()))
        o0 = ors[lam == 0][0]
        cuad = np.polyfit(lam, np.log(ors), 2)
        xx = np.linspace(-1, 2, 100)
        ax.plot(xx, np.exp(np.polyval(cuad, xx)) / o0, color=GRIS, lw=1.2, zorder=2)
        ax.plot(lam, ors / o0, marker="s", ms=TAM["s"], color=AZUL, mec="white", mew=0.9, ls="none", zorder=3)
        q, li = r[g]["OR_extrapolado_sin_ruido_cuadratica"], r[g]["OR_extrapolado_sin_ruido_lineal"]
        ax.plot([-1], [q / o0], marker="D", ms=TAM["D"], color=NARANJA, mec="white", mew=0.9, ls="none", zorder=4)
        ax.plot([-1], [li / o0], marker="^", ms=TAM["^"], color=AQUA, mec="white", mew=0.9, ls="none", zorder=4)
        ax.axhline(1, color=REF, lw=0.8, zorder=1)
        ax.set_xlim(-1.4, 2.3)
        ax.xaxis.set_major_locator(FixedLocator([-1, 0, 1, 2]))
        ax.xaxis.set_major_formatter(FuncFormatter(tick))
        ax.grid(axis="y", color=REJILLA, lw=0.6)
        ax.set_axisbelow(True)
        lo, hi = sorted((q, li))
        ax.set_title(g, fontsize=8, pad=4, loc="center")
        ax.text(0.04, 0.97, TEXTOS["fs_titulo"].format(o=num(o0), a=num(lo), b=num(hi)), transform=ax.transAxes, ha="left", va="top",
                fontsize=6.8, color=TINTA2, linespacing=1.3)
        limpiar(ax, izquierda=(g == GRUPOS[0]))
        for l_, v in zip(lam, ors):
            filas.append({"figura": "S1", "panel": g, "fila": f"lambda {l_:g}", "serie": TEXTOS["fs_puntos"], "OR": v, "OR_relativo_al_observado": v / o0})
        filas.append({"figura": "S1", "panel": g, "fila": "lambda -1", "serie": TEXTOS["fs_cuad"], "OR": q, "OR_relativo_al_observado": q / o0})
        filas.append({"figura": "S1", "panel": g, "fila": "lambda -1", "serie": TEXTOS["fs_lin"], "OR": li, "OR_relativo_al_observado": li / o0})
        fuentes += ["results/verificacion_ruido_af.json"] * (len(lam) + 2)
    ejes[0].set_ylim(min(rel) - 0.015, max(rel) + 0.03)
    ejes[0].yaxis.set_major_locator(FixedLocator([round(x, 2) for x in np.arange(0.90, 1.12, 0.02) if min(rel) - 0.015 <= x <= max(rel) + 0.03]))
    ejes[0].yaxis.set_major_formatter(FuncFormatter(lambda v, _: num(round(v, 2), 2)))
    ejes[0].set_ylabel(TEXTOS["fs_eje_y"])
    fig.text(0.535, 0.03, TEXTOS["fs_eje_x"], ha="center", fontsize=7.5, color=TINTA2)
    asas = [asa(TEXTOS["fs_puntos"], AZUL, "s"), Line2D([], [], color=GRIS, lw=1.2, label=TEXTOS["fs_curva"]),
            asa(TEXTOS["fs_cuad"], NARANJA, "D"), asa(TEXTOS["fs_lin"], AQUA, "^")]
    fig.legend(handles=asas, loc="upper center", bbox_to_anchor=(0.5, 0.995), ncol=2, frameon=False, handlelength=2.0, columnspacing=1.6,
               labelcolor=TINTA2)
    guardar(fig, "figS1_ruido", filas, fuentes)


if __name__ == "__main__":
    argumentos = argparse.ArgumentParser(description="Figuras del preprint, en español o en inglés.")
    argumentos.add_argument("--idioma", choices=("es", "en"), default="es")
    argumentos.add_argument("--salida", type=Path, default=None, help="carpeta de salida (por defecto figuras/ o figuras/en/)")
    a = argumentos.parse_args()
    IDIOMA = a.idioma
    TEXTOS = TEXTOS_EN if IDIOMA == "en" else TEXTOS_ES
    NOMBRES_LAB = NOMBRES_LAB_EN if IDIOMA == "en" else NOMBRES_LAB_ES
    SAL = a.salida if a.salida else (RAIZ / "figuras" / "en" if IDIOMA == "en" else RAIZ / "figuras")
    print("figuras en", SAL, flush=True)
    for f in (figura1, figura2, figura3, figura4, figura5, figuraS1):
        f()
