"""Verificación 1: las frecuencias leídas de los VCF de gnomAD frente a la API pública de gnomAD.

Código independiente: no importa nada de src/. Toma una muestra aleatoria de variantes del cruce, pide a la
API de gnomAD (GraphQL, conjunto gnomad_r4, exomas) sus recuentos y los compara campo a campo con los
valores locales: alelos (AC), número de alelos (AN) y homocigotos, en total y en los 8 grupos.
También recalcula con los datos de la API el grupo de AF máxima y la pertenencia a la definición corregida.

Entradas: results/genoma_cruce.parquet, cache/genoma/gnomad_exomes_nhom_chr*.parquet
Salidas:  results/verificacion_gnomad_api.json, verificacion/salidas/gnomad_api_respuestas.json
Uso: python verificacion/v1_gnomad_api.py [n_por_grupo] [n_fuera_de_banda]
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

RAIZ = Path(__file__).resolve().parent.parent
SAL = RAIZ / "verificacion" / "salidas"
URL = "https://gnomad.broadinstitute.org/api"
OCHO = ["nfe", "afr", "amr", "eas", "sas", "fin", "asj", "mid"]
CINCO = ["nfe", "afr", "amr", "eas", "sas"]
SEMILLA = 20261201
LOTE = 20


def muestra(n_grupo, n_fuera):
    cols = ["chrom", "pos", "ref", "alt", "dom5_pop", "max5_af", "AC", "AN", "fafmax_faf95_max"]
    cols += [f"{k}_{g}" for g in OCHO for k in ("AC", "AN", "AF")]
    cr = pd.read_parquet(RAIZ / "results" / "genoma_cruce.parquet", columns=cols)
    cr = cr[cr["AN"] > 0]
    rng = np.random.default_rng(SEMILLA)
    banda = cr[(cr["max5_af"] >= 1e-3) & (cr["max5_af"] < 1e-2)]
    partes = []
    for g in CINCO:
        t = banda[banda["dom5_pop"] == g]
        partes.append(t.iloc[rng.choice(len(t), size=min(n_grupo, len(t)), replace=False)].assign(estrato=f"banda_{g}"))
    fuera = cr[(cr["max5_af"] >= 5e-5) & ~cr.index.isin(banda.index)]
    partes.append(fuera.iloc[rng.choice(len(fuera), size=n_fuera, replace=False)].assign(estrato="fuera_de_banda"))
    m = pd.concat(partes, ignore_index=True)
    m["vid"] = m["chrom"].str.replace("chr", "", regex=False) + "-" + m["pos"].astype(str) + "-" + m["ref"] + "-" + m["alt"]
    nh = pd.concat([pd.read_parquet(a) for a in sorted((RAIZ / "cache" / "genoma").glob("gnomad_exomes_nhom_chr*.parquet"))], ignore_index=True)
    nh["vid"] = nh["chrom"].str.replace("chr", "", regex=False) + "-" + nh["pos"].astype(str) + "-" + nh["ref"] + "-" + nh["alt"]
    return m.merge(nh.drop(columns=["chrom", "pos", "ref", "alt"]).drop_duplicates("vid"), on="vid", how="left")


def pedir(vids):
    campos = "variant_id exome { ac an homozygote_count filters populations { id ac an homozygote_count } faf95 { popmax popmax_population } }"
    q = "query { " + " ".join(f'v{i}: variant(variantId: "{v}", dataset: gnomad_r4) {{ {campos} }}' for i, v in enumerate(vids)) + " }"
    for intento in range(8):
        try:
            r = requests.post(URL, json={"query": q}, headers={"User-Agent": "python-requests"}, timeout=120)
            if r.status_code == 200:
                d = r.json()
                datos = d.get("data") or {}
                return {v: datos.get(f"v{i}") for i, v in enumerate(vids)}, d.get("errors")
            print(f"  estado {r.status_code}; espero", flush=True)
        except requests.RequestException as ex:
            print(f"  error de red {type(ex).__name__}; espero", flush=True)
        time.sleep(20 * (intento + 1))
    raise RuntimeError("la API de gnomAD no responde")


def main(n_grupo=60, n_fuera=100):
    SAL.mkdir(parents=True, exist_ok=True)
    m = muestra(n_grupo, n_fuera)
    print(f"muestra: {len(m)} variantes", flush=True)
    resp, errores = {}, []
    for i in range(0, len(m), LOTE):
        vids = m["vid"].iloc[i:i + LOTE].tolist()
        r, err = pedir(vids)
        resp.update(r)
        if err:
            errores.extend(e.get("message", "") for e in err)
        print(f"  {min(i + LOTE, len(m))}/{len(m)}", flush=True)
        time.sleep(7)
    (SAL / "gnomad_api_respuestas.json").write_text(json.dumps(resp), encoding="utf-8")

    dif = {k: 0 for k in ["AC", "AN", "homocigotos", "AC_grupo", "AN_grupo", "homocigotos_grupo", "FAF95_max", "grupo_AF_max", "AF_max", "definicion_corregida"]}
    comparados = {k: 0 for k in dif}
    sin_exoma, no_pass, ejemplos = 0, 0, []
    for _, f in m.iterrows():
        e = (resp.get(f["vid"]) or {}).get("exome")
        if not e:
            sin_exoma += 1
            continue
        if e.get("filters"):
            no_pass += 1
        pops = {p["id"]: p for p in e["populations"]}

        def comp(campo, local, api):
            comparados[campo] += 1
            if local != api:
                dif[campo] += 1
                if len(ejemplos) < 15:
                    ejemplos.append({"variante": f["vid"], "campo": campo, "local": local, "api": api})

        comp("AC", int(f["AC"]), int(e["ac"]))
        comp("AN", int(f["AN"]), int(e["an"]))
        if pd.notna(f.get("nhomalt")):
            comp("homocigotos", int(f["nhomalt"]), int(e["homozygote_count"]))
        for g in OCHO:
            comp("AC_grupo", int(f[f"AC_{g}"]), int(pops[g]["ac"]))
            comp("AN_grupo", int(f[f"AN_{g}"]), int(pops[g]["an"]))
            if pd.notna(f.get("nhomalt")):
                comp("homocigotos_grupo", int(f[f"nhomalt_{g}"]), int(pops[g]["homozygote_count"]))
        faf_api = (e.get("faf95") or {}).get("popmax") or 0.0
        comparados["FAF95_max"] += 1
        if abs(float(f["fafmax_faf95_max"]) - float(faf_api)) > 1e-7:
            dif["FAF95_max"] += 1
            if len(ejemplos) < 15:
                ejemplos.append({"variante": f["vid"], "campo": "FAF95_max", "local": float(f["fafmax_faf95_max"]), "api": float(faf_api)})
        # grupo de AF máxima y definición corregida, recalculados solo con datos de la API
        af = {g: (pops[g]["ac"] / pops[g]["an"] if pops[g]["an"] else 0.0) for g in OCHO}
        g5 = max(CINCO, key=lambda g: af[g])
        comp("grupo_AF_max", str(f["dom5_pop"]), g5)
        comparados["AF_max"] += 1
        if abs(float(f["max5_af"]) - af[g5]) > 1e-9 + 1e-6 * af[g5]:
            dif["AF_max"] += 1
        local_ok = bool(max(f["AF_fin"], f["AF_asj"], f["AF_mid"]) <= f["max5_af"])
        comp("definicion_corregida", local_ok, bool(max(af["fin"], af["asj"], af["mid"]) <= af[g5]))
    res = {"fecha": time.strftime("%Y-%m-%d"), "fuente": "API pública de gnomAD (GraphQL), conjunto gnomad_r4, exomas", "semilla": SEMILLA,
           "variantes_en_la_muestra": int(len(m)), "por_estrato": {k: int(v) for k, v in m["estrato"].value_counts().items()},
           "sin_datos_de_exoma_en_la_API": sin_exoma, "con_filtro_distinto_de_PASS_en_la_API": no_pass,
           "comparaciones": comparados, "diferencias": dif, "ejemplos_de_diferencias": ejemplos, "errores_de_la_API": errores[:10]}
    (RAIZ / "results" / "verificacion_gnomad_api.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(res, indent=2, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    a = [int(x) for x in sys.argv[1:]]
    main(*a)
