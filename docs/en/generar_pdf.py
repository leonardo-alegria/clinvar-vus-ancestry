"""Genera docs/en/manuscript_en.pdf: el manuscrito en inglés con las figuras dentro del texto.

Uso: python docs/en/generar_pdf.py

Lee los apartados de docs/en/ (no manuscript_en.md) y las figuras PNG de figuras/en/. El título y el bloque de autor
salen de title_page_en.md; las declaraciones (declarations_en.md) van entre la discusión y las referencias. Cada
figura va, con su pie, al final del apartado de resultados cuyo título la cita («(Figure 2)», etc.). Las definiciones
comunes a todas las figuras van al final del pie de la figura 1. Convierte el Markdown a HTML y lo imprime a PDF (A4,
con números de página) con el Edge instalado, mediante Playwright. No cambia ningún texto: si hay que corregir algo,
se corrige en el apartado y se vuelve a generar.
"""
import base64
import html
import re
from pathlib import Path

import markdown
from playwright.sync_api import sync_playwright

AQUI = Path(__file__).resolve().parent
FIGURAS = AQUI.parent.parent / "figuras" / "en"
SALIDA = AQUI / "manuscript_en.pdf"
ARCHIVO_FIGURA = {"1": "fig1_definition", "2": "fig2_matching", "3": "fig3_era", "4": "fig4_first_submission",
                  "5": "fig5_laboratories", "S1": "figS1_noise"}

CSS = """
@page { size: A4; margin: 22mm 20mm 20mm 20mm; }
body { font-family: Cambria, Georgia, 'Times New Roman', serif; font-size: 10.5pt; line-height: 1.45; color: #1a1a1a; }
h1, h2, h3, h4, figcaption .num { font-family: Calibri, 'Segoe UI', Arial, sans-serif; }
h1 { font-size: 19pt; line-height: 1.25; margin: 0 0 6pt; }
h2 { font-size: 14pt; margin: 20pt 0 6pt; padding-bottom: 2pt; border-bottom: 0.6pt solid #bbb; break-after: avoid; }
h3 { font-size: 11.5pt; margin: 14pt 0 4pt; break-after: avoid; }
h4 { font-size: 10.5pt; margin: 10pt 0 3pt; break-after: avoid; }
p { margin: 0 0 7pt; text-align: justify; hyphens: auto; }
ul, ol { margin: 0 0 7pt; padding-left: 18pt; }
li { margin-bottom: 2pt; }
code { font-family: Consolas, 'Courier New', monospace; font-size: 9pt; }
table { border-collapse: collapse; margin: 4pt 0 10pt; font-size: 8.4pt; line-height: 1.3; break-inside: avoid; }
th, td { border-top: 0.5pt solid #ccc; border-bottom: 0.5pt solid #ccc; padding: 2.5pt 5pt; vertical-align: top; }
th { background: #f2f2f2; text-align: left; }
td.ic { white-space: nowrap; }
.bloque-tabla { break-inside: avoid; }
.bloque-tabla table { break-inside: auto; }
.portada { margin-bottom: 14pt; }
.portada .autor { font-size: 11.5pt; font-weight: bold; margin: 8pt 0 2pt; text-align: left; }
.portada .nota { font-size: 9.5pt; color: #444; margin: 2pt 0; text-align: left; }
.resumen { background: #f7f7f7; border-left: 2pt solid #999; padding: 6pt 10pt 2pt; margin-bottom: 8pt; }
figure { margin: 12pt 0 14pt; }
figure .cabeza { break-inside: avoid; break-after: avoid; }
figure img { width: 100%; display: block; margin-bottom: 5pt; }
figure.alta img { width: 86%; margin-left: auto; margin-right: auto; }
figcaption { font-size: 8.8pt; line-height: 1.38; }
figcaption p { text-align: left; margin-bottom: 4pt; }
figcaption table { font-size: 8pt; margin: 2pt 0 5pt; }
figcaption .num, .titulo-figura .num { font-weight: bold; font-family: Calibri, 'Segoe UI', Arial, sans-serif; }
.titulo-figura { font-size: 8.8pt; line-height: 1.38; text-align: left; margin-bottom: 4pt; }
.referencias ol { padding-left: 24pt; }
.referencias li { font-size: 9pt; margin-bottom: 3pt; text-align: left; }
"""


def md(texto):
    # Los borradores sangran las listas anidadas con 2 espacios; Python-Markdown necesita 4.
    texto = re.sub(r"^( +)", lambda m: m.group(1) * 2, texto, flags=re.M)
    h = markdown.markdown(texto, extensions=["tables", "sane_lists"])
    # Celdas con un OR [IC]: sin partir la línea.
    h = re.sub(r"<td>((?:(?!</td>).){0,60}?\d\.\d+ \[(?:(?!</td>).)*?)</td>", r'<td class="ic">\1</td>', h)
    # Cada tabla, junto con el párrafo corto que la presenta y la nota en cursiva que la sigue, en la misma página.
    h = re.sub(r"(<p>(?:(?!</p>).){1,400}</p>\s*)?(<table>.*?</table>)(\s*<p><em>(?:(?!</p>).)*</em></p>)?",
               lambda m: f'<div class="bloque-tabla">{m.group(1) or ""}{m.group(2)}{m.group(3) or ""}</div>', h, flags=re.S)
    return h


def leer(nombre):
    return (AQUI / nombre).read_text(encoding="utf-8").strip("\n")


def sin_titulo(texto):
    """Quita el título de primer nivel de un apartado (se pone aparte, como h2)."""
    return re.sub(r"\A# .*\n", "", texto).strip("\n")


def bajar(texto):
    return re.sub(r"^(#+) ", lambda m: "#" + m.group(1) + " ", texto, flags=re.M)


def pies_de_figura():
    texto = leer("figure_legends_en.md")
    comunes = re.search(r"^\*\*Definitions common to all figures\.\*\*.*$", texto, flags=re.M).group(0)
    pies = {}
    for m in re.finditer(r"^## Figure (S?\d+)\. (.+?)\n(.*?)(?=^## |\Z)", texto, flags=re.M | re.S):
        pies[m.group(1)] = (m.group(2).strip(), m.group(3).strip("\n"))
    return comunes, pies


def figura_html(clave, titulo, cuerpo, comunes=None):
    png = (FIGURAS / f"{ARCHIVO_FIGURA[clave]}.png").read_bytes()
    datos = base64.b64encode(png).decode("ascii")
    clase = ' class="alta"' if clave in ("4", "5") else ""
    # La imagen y el título del pie van juntos; el resto del pie puede seguir en la página siguiente,
    # para que una figura alta no deje media página en blanco.
    cabeza = (f'<div class="cabeza"><img src="data:image/png;base64,{datos}" alt="Figure {clave}">'
              f'<p class="titulo-figura"><span class="num">Figure {clave}.</span> <b>{html.escape(titulo)}.</b></p></div>')
    texto = md(cuerpo)
    if comunes:
        texto += md(comunes)
    return f'<figure{clase}>{cabeza}<figcaption>{texto}</figcaption></figure>'


def resultados_con_figuras():
    comunes, pies = pies_de_figura()
    partes = re.split(r"(?=^## )", sin_titulo(leer("results_en.md")), flags=re.M)
    salida, usadas = [], []
    for parte in partes:
        bloque = md(bajar(parte))
        m = re.match(r"## .*\(Figure (S?\d+)\)", parte)
        if m:
            clave = m.group(1)
            titulo, cuerpo = pies[clave]
            bloque += figura_html(clave, titulo, cuerpo, comunes if clave == "1" else None)
            usadas.append(clave)
        salida.append(bloque)
    faltan = set(pies) - set(usadas)
    assert not faltan, f"figuras sin colocar: {faltan}"
    return "\n".join(salida), usadas


def portada():
    """Campos de title_page_en.md («- **Title:** …»)."""
    return dict(re.findall(r"^- \*\*(.+?):\*\* (.+)$", leer("title_page_en.md"), flags=re.M))


def main():
    p = portada()
    titulo = p["Title"]
    resumen = leer("abstract_en.md")
    abstract = re.search(r"^## Abstract\n(.*?)(?=^## )", resumen, flags=re.M | re.S).group(1).strip("\n")
    resultados, usadas = resultados_con_figuras()
    referencias = sin_titulo(leer("references_en.md"))
    cuerpo = f"""
<div class="portada">
  <h1>{html.escape(titulo)}</h1>
  <p class="autor">{html.escape(p["Author"])}</p>
  <p class="nota">{html.escape(p["Affiliation"])}</p>
  <p class="nota">ORCID: {html.escape(p["ORCID"])}</p>
  <p class="nota">Correspondence: {html.escape(p["Correspondence"])}</p>
</div>
<h2>Abstract</h2>
<div class="resumen">{md(abstract)}</div>
<h2>Introduction</h2>
{md(bajar(sin_titulo(leer("introduction_en.md"))))}
<h2>Methods</h2>
{md(bajar(sin_titulo(leer("methods_en.md"))))}
<h2>Results</h2>
{resultados}
<h2>Discussion</h2>
{md(bajar(sin_titulo(leer("discussion_en.md"))))}
<h2>Declarations</h2>
{md(bajar(sin_titulo(leer("declarations_en.md"))))}
<h2>References</h2>
<div class="referencias">{md(referencias)}</div>
"""
    documento = (f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>{html.escape(titulo)}</title>'
                 f"<style>{CSS}</style></head><body>{cuerpo}</body></html>")
    pie = ('<div style="font-size:8pt; color:#777; width:100%; text-align:center; font-family:Calibri, Arial, sans-serif;">'
           '<span class="pageNumber"></span> / <span class="totalPages"></span></div>')
    with sync_playwright() as p:
        navegador = p.chromium.launch(channel="msedge")
        pagina = navegador.new_page()
        pagina.set_content(documento, wait_until="load")
        pagina.pdf(path=str(SALIDA), format="A4", print_background=True, display_header_footer=True,
                   header_template="<div></div>", footer_template=pie,
                   margin={"top": "22mm", "bottom": "20mm", "left": "20mm", "right": "20mm"})
        navegador.close()
    print(f"{SALIDA.name}: figuras {', '.join(usadas)}; {SALIDA.stat().st_size / 1e6:.1f} MB")


if __name__ == "__main__":
    main()
