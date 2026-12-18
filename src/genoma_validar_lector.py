"""Genoma completo: valida el lector de gnomAD volviendo a leer chr21 y comparándolo con la extracción guardada.

También mide el pico de memoria de los procesos de lectura. Si el resultado difiere, restaura el archivo anterior.
Uso: python -m src.genoma_validar_lector
"""
from __future__ import annotations

import subprocess
import threading
import time

import pandas as pd

import src.genoma_gnomad as G

PS = ("(Get-CimInstance Win32_Process -Filter \"Name='python.exe'\" | Where-Object { $_.CommandLine -like "
      "'*multiprocessing-fork*' } | Measure-Object WorkingSetSize -Sum).Sum/1MB")


def main():
    ruta = G.OUT / "gnomad_exomes_chr21.parquet"
    viejo = pd.read_parquet(ruta)
    cv = pd.read_parquet(G.OUT / "clinvar_snv.parquet", columns=["chrom", "pos"])
    pos = set(cv.loc[cv["chrom"] == "chr21", "pos"].tolist())
    estado = {"mb": 0.0, "fin": False}

    def medir():
        while not estado["fin"]:
            try:
                o = subprocess.run(["powershell", "-NoProfile", "-Command", PS], capture_output=True, text=True, timeout=30)
                estado["mb"] = max(estado["mb"], float(o.stdout.strip().replace(",", ".") or 0))
            except Exception:
                pass
            time.sleep(8)

    threading.Thread(target=medir, daemon=True).start()
    G.un_cromosoma("chr21", 12, pos)
    estado["fin"] = True
    nuevo = pd.read_parquet(ruta)
    k = ["pos", "ref", "alt"]
    a, b = viejo.sort_values(k).reset_index(drop=True), nuevo.sort_values(k).reset_index(drop=True)
    iguales = a.shape == b.shape and a.equals(b)
    print(f"filas antes/ahora: {len(a)}/{len(b)} | IDENTICO: {iguales} | pico de RAM de los procesos (MB): {estado['mb']:.0f}", flush=True)
    if not iguales:
        viejo.to_parquet(ruta, index=False)
        print("restaurado el archivo anterior", flush=True)


if __name__ == "__main__":
    main()
