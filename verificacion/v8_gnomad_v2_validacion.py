"""Verificación 8 (validación): los recuentos de gnomAD v2.1.1 y v3.1 leídos de MyVariant.info frente a la API oficial de gnomAD.

Toma una muestra aleatoria de las variantes ya leídas y, para cada una:
  - pide a la API de gnomAD la coordenada GRCh37 de la que procede (consulta `liftover`),
  - pide el registro de gnomAD v2.1.1 (exomas) con esa coordenada y el de gnomAD v3 (genomas) con la de GRCh38,
  - compara alelos, AN y homocigotos, en total y por grupo.

Salida: results/verificacion_gnomad_v2_api.json (y las respuestas en verificacion/salidas/gnomad_v2_api_respuestas.json)
Uso: python verificacion/v8_gnomad_v2_validacion.py [n]
"""
import json
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import requests

RAIZ = Path(__file__).resolve().parent.parent
PARCIAL = RAIZ / "cache" / "genoma" / "gnomad_v2v3_parcial.jsonl"
URL = "https://gnomad.broadinstitute.org/api"
CAB = {"User-Agent": "verificacion-estadistica/1.0", "Content-Type": "application/json"}
G_EX = ["afr", "amr", "eas", "nfe", "sas", "fin", "asj", "oth"]
G_GE = ["afr", "amr", "eas", "nfe", "sas", "fin", "asj", "mid", "ami", "oth"]
SEMILLA = 20261204
PAUSA = 7


def consulta(q):
    for intento in range(6):
        try:
            r = requests.post(URL, json={"query": q}, headers=CAB, timeout=90)
            if r.status_code == 200:
                d = r.json()
                if d.get("data") is not None:
                    return d["data"]
        except (requests.RequestException, ValueError):
            pass
        time.sleep(PAUSA * (intento + 2))
    return None


def lotes(x, n=20):
    return [x[i:i + n] for i in range(0, len(x), n)]


def comparar(c, pref, local, api, grupos, ejemplos, vid):
    """local: fila de MyVariant; api: bloque exome o genome de gnomAD (o None)."""
    presente_local = bool(local.get(f"{pref}_presente"))
    if api is None:
        c[f"{pref}: ausente en las dos fuentes" if not presente_local else f"{pref}: solo en MyVariant"] += 1
        if presente_local:
            ejemplos.append({"variante": vid, "fuente": pref, "problema": "en MyVariant y no en gnomAD"})
        return
    if not presente_local:
        c[f"{pref}: solo en gnomAD"] += 1
        ejemplos.append({"variante": vid, "fuente": pref, "problema": "en gnomAD y no en MyVariant", "filtros": api.get("filters"), "ac": api.get("ac")})
        return
    c[f"{pref}: variantes comparadas"] += 1
    c[f"{pref}: con filtros distintos de PASS"] += int(bool(api.get("filters")))
    pops = {p["id"]: p for p in api.get("populations") or []}
    pares = [("ac", api.get("ac")), ("an", api.get("an")), ("hom", api.get("homozygote_count"))]
    pares += [(f"{k}_{g}", pops.get(g, {}).get(a)) for g in grupos for k, a in (("ac", "ac"), ("an", "an"), ("hom", "homozygote_count"))]
    for nombre, v_api in pares:
        v_loc = local.get(f"{pref}_{nombre}")
        if v_api is None or v_loc is None or (isinstance(v_loc, float) and np.isnan(v_loc)):
            c[f"{pref}: recuentos sin dato en alguna fuente"] += 1
            continue
        c[f"{pref}: recuentos comparados"] += 1
        if int(v_loc) != int(v_api):
            c[f"{pref}: recuentos distintos"] += 1
            if len(ejemplos) < 60:
                ejemplos.append({"variante": vid, "fuente": pref, "campo": nombre, "MyVariant": int(v_loc), "gnomAD": int(v_api)})


def main(n=200):
    with open(PARCIAL, encoding="utf-8") as f:
        t = pd.DataFrame([json.loads(x) for x in f if x.strip()]).drop_duplicates("id")
    rng = np.random.default_rng(SEMILLA)
    m = t.iloc[rng.choice(len(t), size=min(n, len(t)), replace=False)].reset_index(drop=True)
    m["v38"] = m["id"].str.replace(r"^chr(\w+):g\.(\d+)([ACGT])>([ACGT])$", r"\1-\2-\3-\4", regex=True)
    print(f"leídas hasta ahora: {len(t)}; muestra: {len(m)}", flush=True)
    origen, v2, v3 = {}, {}, {}
    for lote in lotes(m["v38"].tolist()):
        q = "query {" + " ".join(f'a{i}: liftover(liftover_variant_id: "{v}", reference_genome: GRCh38) {{ source {{ variant_id }} datasets }}' for i, v in enumerate(lote)) + "}"
        d = consulta(q) or {}
        for i, v in enumerate(lote):
            r = d.get(f"a{i}") or []
            origen[v] = r[0]["source"]["variant_id"] if r else None
        time.sleep(PAUSA)
        q = "query {" + " ".join(f'a{i}: variant(variantId: "{v}", dataset: gnomad_r3) {{ genome {{ ac an homozygote_count filters populations {{ id ac an homozygote_count }} }} }}' for i, v in enumerate(lote)) + "}"
        d = consulta(q)
        for i, v in enumerate(lote):
            v3[v] = "sin respuesta" if d is None else ((d.get(f"a{i}") or {}).get("genome"))
        time.sleep(PAUSA)
        con = [v for v in lote if origen[v]]
        if con:
            q = "query {" + " ".join(f'a{i}: variant(variantId: "{origen[v]}", dataset: gnomad_r2_1) {{ exome {{ ac an homozygote_count filters populations {{ id ac an homozygote_count }} }} }}' for i, v in enumerate(con)) + "}"
            d = consulta(q)
            for i, v in enumerate(con):
                v2[v] = "sin respuesta" if d is None else ((d.get(f"a{i}") or {}).get("exome"))
            time.sleep(PAUSA)
        print(f"  {len(v3)}/{len(m)}", flush=True)
    c, ejemplos = Counter(), []
    for _, f in m.iterrows():
        v = f["v38"]
        if v3.get(v) == "sin respuesta" or v2.get(v) == "sin respuesta":
            c["sin respuesta de gnomAD"] += 1
            continue
        c["sin coordenada GRCh37 en la tabla de gnomAD"] += int(origen[v] is None)
        comparar(c, "v2e", f, v2.get(v), G_EX, ejemplos, v)
        comparar(c, "v3g", f, v3.get(v), G_GE, ejemplos, v)
    (RAIZ / "verificacion" / "salidas").mkdir(parents=True, exist_ok=True)
    (RAIZ / "verificacion" / "salidas" / "gnomad_v2_api_respuestas.json").write_text(json.dumps({"origen": origen, "v2": v2, "v3": v3}), encoding="utf-8")
    res = {"fecha": time.strftime("%Y-%m-%d"), "fuente_local": "MyVariant.info (hg38): gnomad_exome = v2.1.1 exomas; gnomad_genome = v3.1 genomas",
           "fuente_de_contraste": "API oficial de gnomAD: conjuntos gnomad_r2_1 (exomas) y gnomad_r3 (genomas)", "semilla": SEMILLA,
           "variantes_en_la_muestra": int(len(m)), "recuentos": dict(sorted(c.items())), "ejemplos_de_diferencias": ejemplos[:60]}
    (RAIZ / "results" / "verificacion_gnomad_v2_api.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(res, indent=2, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main(*[int(x) for x in sys.argv[1:]])
