"""Verificación 9 (lectura): fecha de creación de cada envío de ClinVar para las variantes de la banda con varios envíos.

Sirve para analizar solo el primer envío de cada variante (el de fecha de creación más antigua), antes de que
existieran otros. Los archivos locales de envíos no guardan esa fecha; el registro completo de ClinVar sí.

Fuente: NCBI E-utilities (efetch, db=clinvar, formato VCV), en lotes de 50 variantes.
Entradas: en cache/genoma o en la carpeta de ANCESTRIA_CACHE_GENOMA, clinvar_snv.parquet, envios.parquet y los recuentos de gnomAD (vía v2_recalculo.py)
Salida:   cache/genoma/clinvar_fechas_envios.parquet (una fila por envío: variante, SCV, laboratorio, fechas, clase)
Uso: python verificacion/v9_primer_envio_lectura.py
"""
import csv
import sys
import time
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq
import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))
import v2_recalculo as V  # noqa: E402

RAIZ = V.RAIZ
SAL = RAIZ / "cache" / "genoma" / "clinvar_fechas_envios.parquet"
PARCIAL = RAIZ / "cache" / "genoma" / "clinvar_fechas_parcial.tsv"
HECHOS = RAIZ / "cache" / "genoma" / "clinvar_fechas_hechos.txt"
URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
CAB = {"User-Agent": "verificacion-estadistica/1.0"}
COLS = ["variation_id", "scv", "version", "lab", "creado", "enviado", "modificado", "evaluado", "estado_revision", "texto"]
LOTE = 50


def pedir(vids):
    for intento in range(8):
        try:
            r = requests.post(URL, data={"db": "clinvar", "rettype": "vcv", "is_variationid": "", "id": ",".join(vids), "tool": "verificacion"}, headers=CAB, timeout=300)
            if r.status_code == 200 and b"<VariationArchive" in r.content:
                return r.content
        except requests.RequestException:
            pass
        time.sleep(5 * (intento + 1))
    return None


def leer(xml):
    filas, vistos = [], []
    for va in ET.fromstring(xml).iter("VariationArchive"):
        vid = va.get("VariationID")
        vistos.append(vid)
        for ca in va.iter("ClinicalAssertion"):
            acc = ca.find("ClinVarAccession")
            cl = ca.find("Classification")
            txt = est = ev = None
            if cl is not None:
                ev = cl.get("DateLastEvaluated")
                r = cl.find("ReviewStatus")
                est = r.text if r is not None else None
                for hijo in cl:
                    if hijo.tag in ("GermlineClassification", "SomaticClinicalImpact", "OncogenicityClassification"):
                        txt = hijo.text
                        break
            filas.append([vid, acc.get("Accession"), acc.get("Version"), " ".join((acc.get("SubmitterName") or "").split()),
                          ca.get("DateCreated") or acc.get("DateCreated"), ca.get("SubmissionDate"), ca.get("DateLastUpdated") or acc.get("DateUpdated"), ev, est, txt])
    return filas, vistos


def main():
    v, _ = V.variantes()
    vb = v[v["ok8"] & (v["afmax"] >= 1e-3) & (v["afmax"] < 1e-2)]
    e = pq.read_table(V.CACHE_GENOMA / "envios.parquet", columns=["chrom", "pos_1based", "ref", "alt"], read_dictionary=["chrom", "ref", "alt"]).to_pandas()
    e["k"] = V.clave(e["chrom"], e["pos_1based"], e["ref"], e["alt"])
    n = e["k"].value_counts()
    varios = set(n[n >= 2].index) & set(vb["k"])
    cv = pq.read_table(V.CACHE_GENOMA / "clinvar_snv.parquet", columns=["chrom", "pos", "ref", "alt", "variation_id"], read_dictionary=["chrom", "ref", "alt"]).to_pandas()
    cv["k"] = V.clave(cv["chrom"], cv["pos"], cv["ref"], cv["alt"])
    vids = sorted(set(cv.loc[cv["k"].isin(varios), "variation_id"].astype(str)), key=int)
    del v, e, cv
    hechos = set(HECHOS.read_text().split()) if HECHOS.exists() else set()
    pend = [x for x in vids if x not in hechos]
    print(f"variantes de la banda: {len(vb)}; con dos o más envíos: {len(varios)}; registros de ClinVar: {len(vids)}; pendientes: {len(pend)}", flush=True)
    t0 = time.time()
    nuevo = not PARCIAL.exists()
    with open(PARCIAL, "a", encoding="utf-8", newline="") as f, open(HECHOS, "a", encoding="utf-8") as fh:
        w = csv.writer(f, delimiter="\t")
        if nuevo:
            w.writerow(COLS)
        for i in range(0, len(pend), LOTE):
            lote = pend[i:i + LOTE]
            xml = pedir(lote)
            if xml is None:
                print(f"  lote {i} sin respuesta; se detiene (relanzar para continuar)", flush=True)
                break
            try:
                filas, vistos = leer(xml)
            except ET.ParseError:
                print(f"  lote {i}: respuesta mal formada; se salta", flush=True)
                continue
            w.writerows(filas)
            fh.write("\n".join(lote) + "\n")
            f.flush()
            fh.flush()
            if (i // LOTE) % 20 == 0:
                print(f"  {i + len(lote)}/{len(pend)}  {time.time() - t0:.0f} s  ({len(vistos)} registros en el último lote)", flush=True)
            time.sleep(0.5)
    t = pd.read_csv(PARCIAL, sep="\t", dtype=str, quoting=csv.QUOTE_MINIMAL).drop_duplicates(["variation_id", "scv"])
    t.to_parquet(SAL, index=False)
    hechos = set(HECHOS.read_text().split())
    print(f"guardado {SAL.name}: {len(t)} envíos de {t['variation_id'].nunique()} variantes", flush=True)
    if len(hechos) >= len(vids):
        print("TERMINADO", flush=True)


if __name__ == "__main__":
    main()
