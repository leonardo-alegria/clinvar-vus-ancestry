"""Genoma completo, paso 2: frecuencias de gnomAD v4.1 exomas para todas las SNV autosómicas de ClinVar.

Recorre cada VCF de exomas por rangos HTTP en procesos paralelos, sin escribirlo a disco (192 GB en total).
Guarda un Parquet pequeño por cromosoma en cache/genoma/. Se puede interrumpir y relanzar: salta lo ya hecho.

Uso: python -m src.genoma_gnomad chr21            (un cromosoma)
     python -m src.genoma_gnomad todos [n_proc]   (chr1..chr22, con reintento de los que fallen)
     GENOMA_CAMPOS=nhom python -m src.genoma_gnomad todos [n_proc]   (segunda pasada: homocigotos observados)
"""
from __future__ import annotations

import gzip
import os
import struct
import sys
import time
import traceback
from multiprocessing import Pool
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "cache" / "genoma"
MAGIC = b"\x1f\x8b\x08\x04"
CHUNK = 8 * 1024 * 1024  # lecturas de 8 MB comprimidos (con 2 MB la velocidad cae a la mitad)
GRUPOS = ("nfe", "afr", "amr", "eas", "sas", "fin", "asj", "mid")
# GENOMA_CAMPOS=nhom extrae solo el recuento observado de homocigotos (segunda pasada, archivos gnomad_exomes_nhom_*);
# se lee del entorno para que los procesos hijos usen la misma configuración.
MODO = os.environ.get("GENOMA_CAMPOS", "af")
if MODO == "nhom":
    ENTEROS = ["nhomalt"] + [f"nhomalt_{g}" for g in GRUPOS]
    REALES, TEXTOS = [], []
    PREFIJO = "gnomad_exomes_nhom_"
else:
    ENTEROS = ["AC", "AN"] + [f"{k}_{g}" for g in GRUPOS for k in ("AC", "AN")]
    REALES = ["AF", "AF_grpmax", "fafmax_faf95_max"] + [f"AF_{g}" for g in GRUPOS] + \
             [f"faf95_{g}" for g in ("nfe", "afr", "amr", "eas", "sas")]
    TEXTOS = ["grpmax", "fafmax_faf95_max_gen_anc"]
    PREFIJO = "gnomad_exomes_"
COLUMNAS = ["pos", "ref", "alt"] + ENTEROS + REALES + TEXTOS
WANTED = {c.encode() for c in ENTEROS + REALES + TEXTOS}


def url_gnomad(chrom: str) -> str:
    return f"https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes/gnomad.exomes.v4.1.sites.{chrom}.vcf.bgz"


def fetch(sess, url, a, b):
    for intento in range(12):
        try:
            r = sess.get(url, headers={"Range": f"bytes={a}-{b}"}, timeout=120)
            if r.status_code in (200, 206):
                return r.content
        except requests.RequestException:
            pass
        time.sleep(min(5 * (intento + 1), 60))
    raise RuntimeError(f"fallo leyendo {url} {a}-{b}")


def block_size(raw, off):
    if raw[off:off + 4] != MAGIC or off + 18 > len(raw):
        return None
    xlen = struct.unpack_from("<H", raw, off + 10)[0]
    p, extra_end = off + 12, off + 12 + xlen
    while p + 4 <= extra_end:
        si1, si2, slen = struct.unpack_from("<BBH", raw, p)
        if si1 == 66 and si2 == 67 and slen == 2:
            return struct.unpack_from("<H", raw, p + 4)[0] + 1
        p += 4 + slen
    return None


def parse_line(line, chrom_b, wanted_pos, out):
    if not line.startswith(chrom_b):
        return
    parts = line.split(b"\t", 8)
    if len(parts) < 8 or parts[6] != b"PASS":
        return
    pos = int(parts[1])
    if pos not in wanted_pos:
        return
    ref, alt = parts[3], parts[4]
    if len(ref) != 1 or len(alt) != 1:
        return
    info = {}
    for kv in parts[7].split(b";"):
        eq = kv.find(b"=")
        if eq != -1 and kv[:eq] in WANTED:
            info[kv[:eq]] = kv[eq + 1:]
    rec = [pos, ref.decode(), alt.decode()]
    for k in ENTEROS:
        v = info.get(k.encode())
        rec.append(int(v) if (v and v != b".") else 0)
    for k in REALES:
        v = info.get(k.encode())
        rec.append(float(v) if (v and v != b".") else 0.0)
    for k in TEXTOS:
        v = info.get(k.encode())
        rec.append(v.decode() if (v and v != b".") else "")
    out.append(rec)


def worker(args):
    url, chrom, seg_start, seg_end, fsize, wanted_pos = args
    sess = requests.Session()
    chrom_b = chrom.encode() + b"\t"
    out = []
    cur, carry, text_carry = seg_start, b"", b""
    located = seg_start == 0
    drop_first = seg_start != 0
    finishing = False
    while cur < fsize:
        end = min(cur + CHUNK - 1, fsize - 1)
        base = cur - len(carry)
        raw = carry + fetch(sess, url, cur, end)
        cur = end + 1
        off = 0
        if not located:
            # primer bloque BGZF válido: magia + tamaño + otro bloque justo detrás
            while True:
                off = raw.find(MAGIC, off)
                if off == -1:
                    break
                bs = block_size(raw, off)
                if bs and raw[off + bs:off + bs + 4] == MAGIC:
                    break
                off += 1
            if off == -1:
                carry = raw[-32:]
                continue
            located = True
        # Se procesa bloque a bloque (64 kB descomprimidos) para no tener en memoria el trozo entero descomprimido.
        stop = False
        while True:
            bs = block_size(raw, off)
            if bs is None or off + bs > len(raw):
                break
            if base + off >= seg_end:
                finishing = True  # este bloque ya es del segmento siguiente: solo se termina la línea en curso
            buf = text_carry + gzip.decompress(raw[off:off + bs])
            off += bs
            if drop_first:
                nl = buf.find(b"\n")
                if nl == -1:
                    text_carry = buf
                    continue
                buf = buf[nl + 1:]
                drop_first = False
            lines = buf.split(b"\n")
            for ln in lines[:-1]:
                parse_line(ln, chrom_b, wanted_pos, out)
            text_carry = lines[-1]
            if finishing and len(lines) > 1:
                stop = True
                break
        carry = raw[off:]
        if stop:
            text_carry = b""
            break
    if text_carry and cur >= fsize:
        parse_line(text_carry, chrom_b, wanted_pos, out)
    return out


def un_cromosoma(chrom: str, nproc: int, posiciones: set) -> int:
    t0 = time.time()
    url = url_gnomad(chrom)
    r = requests.get(url, headers={"Range": "bytes=0-0"}, timeout=60)
    fsize = int(r.headers["Content-Range"].split("/")[1])
    nseg = nproc * 3
    bounds = [fsize * i // nseg for i in range(nseg + 1)]
    tasks = [(url, chrom, bounds[i], bounds[i + 1], fsize, posiciones) for i in range(nseg)]
    print(f"{chrom}: {len(posiciones):,} posiciones ClinVar; gnomAD {fsize/1e9:.2f} GB", flush=True)
    partes = []
    with Pool(nproc) as pool:
        for out in pool.imap_unordered(worker, tasks):
            if out:
                partes.append(pd.DataFrame(out, columns=COLUMNAS))  # tabla compacta por segmento, no listas de Python
    g = pd.concat(partes, ignore_index=True).drop_duplicates(subset=["pos", "ref", "alt"])
    g.insert(0, "chrom", chrom)
    tmp = OUT / f"{PREFIJO}{chrom}.parquet.tmp"
    g.to_parquet(tmp, index=False)
    tmp.replace(OUT / f"{PREFIJO}{chrom}.parquet")
    print(f"{chrom}: {len(g):,} registros PASS en {time.time()-t0:.0f}s ({fsize/1e6/(time.time()-t0):.0f} MB/s)", flush=True)
    return len(g)


def main(objetivo: str, nproc: int = 12):
    if MODO == "nhom":  # solo las variantes que entran en el análisis por envío (AF máxima >= 0,005 %)
        cv = pd.read_parquet(ROOT / "results" / "genoma_cruce.parquet", columns=["chrom", "pos", "max5_af"])
        cv = cv[cv["max5_af"] >= 5e-5]
    else:
        cv = pd.read_parquet(OUT / "clinvar_snv.parquet", columns=["chrom", "pos"])
    # de menor a mayor número de variantes no importa; se procesa en orden de tamaño ascendente aproximado
    chroms = [objetivo] if objetivo != "todos" else [f"chr{i}" for i in (21, 22, 18, 20, 13, 15, 14, 19, 17, 16, 10, 9, 8, 12, 11, 7, 6, 5, 4, 3, 2, 1)]
    for pasada in (1, 2, 3):
        pendientes = [c for c in chroms if not (OUT / f"{PREFIJO}{c}.parquet").is_file()]
        if not pendientes:
            break
        print(f"== pasada {pasada}: {len(pendientes)} cromosomas pendientes", flush=True)
        for c in pendientes:
            try:
                un_cromosoma(c, nproc, set(cv.loc[cv["chrom"] == c, "pos"].tolist()))
            except Exception:
                print(f"{c}: FALLO\n{traceback.format_exc()}", flush=True)
                time.sleep(60)
    faltan = [c for c in chroms if not (OUT / f"{PREFIJO}{c}.parquet").is_file()]
    print("TERMINADO; faltan: " + (", ".join(faltan) if faltan else "ninguno"), flush=True)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 12)
