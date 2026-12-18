"""Une los apartados en inglés de docs/en/ en un solo manuscrito: docs/en/manuscript_en.md.

Uso: python docs/en/ensamblar_manuscrito.py

Orden: título y bloque de autor (title_page_en.md), resumen completo (abstract_en.md), introducción, métodos,
resultados, discusión, declaraciones, referencias y pies de figura. Baja un nivel todos los títulos de cada apartado
para que el título del manuscrito sea el único de primer nivel. No cambia ningún texto: si hay que corregir algo, se
corrige en el apartado y se vuelve a ejecutar.
"""
import re
from pathlib import Path

AQUI = Path(__file__).resolve().parent
APARTADOS = ["introduction_en.md", "methods_en.md", "results_en.md", "discussion_en.md", "declarations_en.md",
             "references_en.md", "figure_legends_en.md"]


def leer(nombre):
    return (AQUI / nombre).read_text(encoding="utf-8").strip("\n")


def bajar_titulos(texto):
    return re.sub(r"^(#+) ", lambda m: "#" + m.group(1) + " ", texto, flags=re.M)


def portada():
    """Campos de title_page_en.md («- **Title:** …»)."""
    return dict(re.findall(r"^- \*\*(.+?):\*\* (.+)$", leer("title_page_en.md"), flags=re.M))


def main():
    p = portada()
    resumen = leer("abstract_en.md")
    bloque = re.search(r"^## Abstract\n(.*?)(?=^## )", resumen, flags=re.M | re.S).group(1).strip("\n")
    partes = [
        "<!-- Generado con docs/en/ensamblar_manuscrito.py a partir de los apartados de docs/en/. No editar aquí. -->",
        f"# {p['Title']}",
        f"**{p['Author']}**\n\n{p['Affiliation']}\n\nORCID: {p['ORCID']}\n\nCorrespondence: {p['Correspondence']}",
        "## Abstract\n\n" + bloque,
    ]
    partes += [bajar_titulos(leer(n)) for n in APARTADOS]
    salida = AQUI / "manuscript_en.md"
    salida.write_text("\n\n".join(partes) + "\n", encoding="utf-8")
    palabras = len(re.findall(r"[A-Za-z][A-Za-z'-]*", "\n".join(partes)))
    print(f"{salida.name}: {len(partes)} bloques, unas {palabras:,} palabras")


if __name__ == "__main__":
    main()
