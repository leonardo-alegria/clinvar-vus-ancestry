"""Verificación 8 (lectura): recuentos de gnomAD v2.1.1 (exomas) y v3.1 (genomas) para las variantes del análisis.

Sirve para repetir el análisis de mecanismo con los recuentos que existían cuando se hicieron las clasificaciones
antiguas (gnomAD v4 se publicó en noviembre de 2023).

Fuente: API pública de MyVariant.info, ensamblaje hg38 (campo gnomad_exome = gnomAD v2.1.1 exomas trasladados a
GRCh38; campo gnomad_genome = gnomAD v3.1 genomas). Se piden lotes de 1000 variantes y solo los campos necesarios.
La lectura se valida aparte contra la API oficial de gnomAD (v8_gnomad_v2_validacion.py).

Entradas: en cache/genoma o en la carpeta de ANCESTRIA_CACHE_GENOMA, envios.parquet (lista de variantes con envíos y AF máxima de 0,02-5 % en gnomAD v4.1)
Salida:   cache/genoma/gnomad_v2v3_recuentos.parquet (una fila por variante consultada)
Uso: python verificacion/v8_gnomad_v2_lectura.py [proceso de]   (p. ej. «0 2» y «1 2» en paralelo)
"""
import json
import os
import sys
import time
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq
import requests

RAIZ = Path(__file__).resolve().parent.parent
# Cachés intermedias (gnomad_exomes_chr*.parquet, clinvar_snv.parquet, envios.parquet): por defecto en cache/genoma;
# si están en otra carpeta (p. ej., un disco externo), se indica con la variable de entorno ANCESTRIA_CACHE_GENOMA.
CACHE_GENOMA = Path(os.environ.get("ANCESTRIA_CACHE_GENOMA", RAIZ / "cache" / "genoma"))
SAL = RAIZ / "cache" / "genoma" / "gnomad_v2v3_recuentos.parquet"
PARCIAL = RAIZ / "cache" / "genoma" / "gnomad_v2v3_parcial.jsonl"
URL = "https://myvariant.info/v1/variant"
CAB = {"User-Agent": "verificacion-estadistica/1.0"}
G_EX = ["afr", "amr", "eas", "nfe", "sas", "fin", "asj", "oth"]
G_GE = ["afr", "amr", "eas", "nfe", "sas", "fin", "asj", "mid", "ami", "oth"]
CAMPOS = ([f"gnomad_exome.{k}.{k}" for k in ("ac", "an", "hom")] + [f"gnomad_exome.{k}.{k}_{g}" for k in ("ac", "an", "hom") for g in G_EX]
          + [f"gnomad_genome.{k}.{k}" for k in ("ac", "an", "hom")] + [f"gnomad_genome.{k}.{k}_{g}" for k in ("ac", "an", "hom") for g in G_GE])
LOTE = 1000


def numero(d, k):
    x = (d or {}).get(k)
    return x if isinstance(x, (int, float)) and not isinstance(x, bool) else None


def fila(doc):
    out = {"id": doc["query"]}
    for fuente, pref, grupos in (("gnomad_exome", "v2e", G_EX), ("gnomad_genome", "v3g", G_GE)):
        s = doc.get(fuente)
        if isinstance(s, list):  # varios registros para el mismo identificador: se marca y no se usa
            out[f"{pref}_ambiguo"] = True
            continue
        out[f"{pref}_presente"] = s is not None
        if s is None:
            continue
        for k in ("ac", "an", "hom"):
            out[f"{pref}_{k}"] = numero(s.get(k), k)
            for g in grupos:
                out[f"{pref}_{k}_{g}"] = numero(s.get(k), f"{k}_{g}")
    return out


def pedir(ids):
    for intento in range(8):
        try:
            r = requests.post(URL, data={"ids": ",".join(ids), "assembly": "hg38", "fields": ",".join(CAMPOS)}, headers=CAB, timeout=180)
            if r.status_code == 200:
                d = r.json()
                if isinstance(d, list) and len(d) >= len(ids):
                    return d
        except (requests.RequestException, ValueError):
            pass
        time.sleep(5 * (intento + 1))
    return None


def parciales():
    return sorted(PARCIAL.parent.glob("gnomad_v2v3_parcial*.jsonl"))


def leer_parciales(solo_id=False):
    """Filas ya leídas por cualquiera de los procesos; las líneas cortadas (proceso interrumpido) se descartan."""
    bloques, filas = [], []
    for a in parciales():
        with open(a, encoding="utf-8") as f:
            for x in f:
                try:
                    d = json.loads(x)
                except ValueError:
                    continue
                filas.append(d["id"] if solo_id else d)
                if not solo_id and len(filas) >= 50_000:
                    bloques.append(pd.DataFrame(filas))
                    filas = []
    if solo_id:
        return set(filas)
    bloques.append(pd.DataFrame(filas))
    return pd.concat(bloques, ignore_index=True).drop_duplicates("id")


def main(proceso=0, de=1):
    """`proceso` y `de` permiten repartir las variantes pendientes entre varios procesos (cada uno escribe su archivo)."""
    e = pq.read_table(CACHE_GENOMA / "envios.parquet", columns=["chrom", "pos_1based", "ref", "alt", "max5_af"]).to_pandas()
    e = e[(e["max5_af"] >= 2e-4)].drop_duplicates(["chrom", "pos_1based", "ref", "alt"])
    # primero las variantes de la banda de 0,1-1 % (las que usa el análisis principal); después las vecinas
    e = e.assign(fuera=~((e["max5_af"] >= 1e-3) & (e["max5_af"] < 1e-2))).sort_values("fuera", kind="stable")
    ids = (e["chrom"].astype(str) + ":g." + e["pos_1based"].astype(str) + e["ref"].astype(str) + ">" + e["alt"].astype(str)).tolist()
    hechos = leer_parciales(solo_id=True)
    pend = [i for i in ids if i not in hechos][proceso::de]
    mio = PARCIAL if proceso == 0 else PARCIAL.with_name(f"gnomad_v2v3_parcial_{proceso}.jsonl")
    if mio.exists() and mio.stat().st_size > 0:
        with open(mio, "rb") as f:
            f.seek(-1, 2)
            cortada = f.read(1) != b"\n"
        if cortada:
            with open(mio, "a", encoding="utf-8") as f:
                f.write("\n")
    print(f"variantes: {len(ids)}; ya leídas: {len(hechos)}; pendientes de este proceso ({proceso + 1} de {de}): {len(pend)}", flush=True)
    t0 = time.time()
    with open(mio, "a", encoding="utf-8") as f:
        for n in range(0, len(pend), LOTE):
            lote = pend[n:n + LOTE]
            d = pedir(lote)
            if d is None:
                print(f"  lote {n} sin respuesta; se detiene (relanzar para continuar)", flush=True)
                break
            vistos = set()
            for doc in d:
                if doc.get("query") in vistos:  # identificador con más de un registro
                    continue
                vistos.add(doc.get("query"))
                f.write(json.dumps(fila(doc)) + "\n")
            f.flush()
            if (n // LOTE) % 10 == 0:
                print(f"  {n + len(lote)}/{len(pend)}  {time.time() - t0:.0f} s", flush=True)
            time.sleep(1.0)
    t = leer_parciales()
    if len(t) >= len(ids):
        tmp = SAL.with_name(f"{SAL.stem}_{proceso}.tmp")
        t.to_parquet(tmp, index=False)
        tmp.replace(SAL)
        print(f"guardado {SAL.name}: {len(t)} variantes; en v2.1.1 exomas {int(t['v2e_presente'].fillna(False).sum())}; en v3.1 genomas {int(t['v3g_presente'].fillna(False).sum())}", flush=True)
        print("TERMINADO", flush=True)
    else:
        print(f"este proceso ha acabado; leídas {len(t)} de {len(ids)} (faltan las de otro proceso o hay que relanzar)", flush=True)


if __name__ == "__main__":
    main(*[int(x) for x in sys.argv[1:]])
