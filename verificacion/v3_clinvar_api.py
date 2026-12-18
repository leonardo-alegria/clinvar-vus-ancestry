"""Verificación 3: la lectura de ClinVar (variantes y envíos) frente a la API pública de NCBI.

Código independiente: no importa nada de src/. Toma una muestra aleatoria de variantes de la banda de 0,1-1 %,
descarga su registro actual de ClinVar (efetch, formato VCV) y compara con las tablas locales:
posición y alelos, gen, clase agregada, consecuencia y la lista de envíos (laboratorio y clase de cada uno).

Los archivos locales son de noviembre de 2026 y la API devuelve el registro de hoy. Los envíos creados o
actualizados después del 1 nov. 2026 se cuentan aparte y no se consideran discrepancias.

Entradas: cache/genoma/envios_max8.parquet, y, en cache/genoma o en la carpeta de ANCESTRIA_CACHE_GENOMA, clinvar_snv.parquet y envios.parquet
Salidas:  results/verificacion_clinvar_api.json, verificacion/salidas/clinvar_api_registros.json
Uso: python verificacion/v3_clinvar_api.py [n_por_grupo]
"""
import json
import os
import sys
import time
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import requests

RAIZ = Path(__file__).resolve().parent.parent
# Cachés intermedias (gnomad_exomes_chr*.parquet, clinvar_snv.parquet, envios.parquet): por defecto en cache/genoma;
# si están en otra carpeta (p. ej., un disco externo), se indica con la variable de entorno ANCESTRIA_CACHE_GENOMA.
CACHE_GENOMA = Path(os.environ.get("ANCESTRIA_CACHE_GENOMA", RAIZ / "cache" / "genoma"))
SAL = RAIZ / "verificacion" / "salidas"
URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
CORTE = "2026-11-01"
SEMILLA = 20261202


def clase(texto):
    t = (texto or "").lower()
    if "conflicting" in t:
        return "conflictiva"
    if "uncertain significance" in t:
        return "VUS"
    pat, ben = "pathogenic" in t.replace("likely benign", "").replace("benign", ""), "benign" in t
    if pat and not ben:
        return "P_LP"
    if ben and not pat:
        return "B_LB"
    return "otra"


def consecuencias(tipos):
    out = set()
    for t in tipos:
        t = t.lower()
        if "missense" in t:
            out.add("missense")
        if "synonymous" in t:
            out.add("sinonima")
        if "intron" in t:
            out.add("intron")
        if "splice" in t:
            out.update(["splicing", "LoF"])
        if "nonsense" in t or "stop gained" in t or "frameshift" in t or "start lost" in t or "initiator" in t:
            out.add("LoF")
        if "utr" in t:
            out.add("UTR")
    return out


def pedir(vid):
    for intento in range(6):
        try:
            r = requests.get(URL, params={"db": "clinvar", "rettype": "vcv", "is_variationid": "", "id": str(vid), "tool": "verificacion"}, timeout=90)
            if r.status_code == 200 and "<VariationArchive" in r.text:
                return r.text
        except requests.RequestException:
            pass
        time.sleep(3 * (intento + 1))
    return None


def leer(xml):
    va = ET.fromstring(xml).find("VariationArchive")
    rec = va.find("ClassifiedRecord")
    out = {"actualizado": va.get("DateLastUpdated"), "loc": None, "genes": [], "agregada": None, "cons": [], "envios": []}
    if rec is None:
        return out
    al = rec.find("SimpleAllele")
    if al is not None:
        for s in al.findall("./Location/SequenceLocation"):
            if s.get("Assembly") == "GRCh38" and s.get("positionVCF"):
                out["loc"] = [s.get("Chr"), int(s.get("positionVCF")), s.get("referenceAlleleVCF"), s.get("alternateAlleleVCF")]
        out["genes"] = [g.get("Symbol") for g in al.findall("./GeneList/Gene")]
        out["cons"] = sorted({m.get("Type") for m in al.iter("MolecularConsequence") if m.get("Type")})
    d = rec.find("./Classifications/GermlineClassification/Description")
    out["agregada"] = d.text if d is not None else None
    for ca in rec.findall("./ClinicalAssertionList/ClinicalAssertion"):
        acc = ca.find("ClinVarAccession")
        cl = ca.find("Classification")
        txt = None
        if cl is not None:
            for hijo in cl:
                if hijo.tag in ("GermlineClassification", "SomaticClinicalImpact", "OncogenicityClassification"):
                    txt = hijo.text
                    break
        out["envios"].append({"scv": acc.get("Accession"), "lab": " ".join((acc.get("SubmitterName") or "").split()),
                              "creado": acc.get("DateCreated"), "modificado": acc.get("DateUpdated"), "texto": txt})
    return out


def main(n_grupo=30):
    SAL.mkdir(parents=True, exist_ok=True)
    e = pd.read_parquet(RAIZ / "cache" / "genoma" / "envios_max8.parquet", columns=["chrom", "pos_1based", "ref", "alt", "dom5_pop", "max5_af"],
                        filters=[("max5_af", ">=", 1e-3), ("max5_af", "<", 1e-2)]).drop_duplicates(["chrom", "pos_1based", "ref", "alt"])
    rng = np.random.default_rng(SEMILLA)
    m = pd.concat([t.iloc[rng.choice(len(t), size=n_grupo, replace=False)] for _, t in e.groupby("dom5_pop")], ignore_index=True)
    m["vkey"] = m["chrom"] + ":" + m["pos_1based"].astype(str) + m["ref"] + ">" + m["alt"]
    cv = pq.read_table(CACHE_GENOMA / "clinvar_snv.parquet", columns=["chrom", "pos", "ref", "alt", "variation_id", "cv_class", "gene_name", "cons"]).to_pandas()
    cv["vkey"] = cv["chrom"].astype(str) + ":" + cv["pos"].astype(str) + cv["ref"].astype(str) + ">" + cv["alt"].astype(str)
    cv = cv[cv["vkey"].isin(set(m["vkey"]))]
    env = pq.read_table(CACHE_GENOMA / "envios.parquet", columns=["lab", "clase_envio", "chrom", "pos_1based", "ref", "alt"]).to_pandas()
    env["vkey"] = env["chrom"].astype(str) + ":" + env["pos_1based"].astype(str) + env["ref"].astype(str) + ">" + env["alt"].astype(str)
    env = env[env["vkey"].isin(set(m["vkey"]))]
    print(f"muestra: {len(m)} variantes, {len(cv)} registros de ClinVar, {len(env)} envíos locales", flush=True)

    c = Counter()
    ejemplos, registros = [], {}
    for i, (_, f) in enumerate(cv.iterrows()):
        xml = pedir(f["variation_id"])
        time.sleep(0.4)
        if xml is None:
            c["sin_respuesta"] += 1
            continue
        a = leer(xml)
        registros[str(f["variation_id"])] = a
        c["registros_comparados"] += 1
        loc_local = [f["chrom"][3:], int(f["pos"]), f["ref"], f["alt"]]
        c["posicion_y_alelos_iguales"] += int(a["loc"] == loc_local)
        if a["loc"] != loc_local:
            ejemplos.append({"id": f["variation_id"], "campo": "posicion", "local": loc_local, "api": a["loc"]})
        c["gen_coincide"] += int(f["gene_name"] in a["genes"])
        if f["gene_name"] not in a["genes"]:
            ejemplos.append({"id": f["variation_id"], "campo": "gen", "local": f["gene_name"], "api": a["genes"]})
        c["clase_agregada_igual"] += int(clase(a["agregada"]) == f["cv_class"])
        if clase(a["agregada"]) != f["cv_class"]:
            ejemplos.append({"id": f["variation_id"], "campo": "clase agregada", "local": f["cv_class"], "api": a["agregada"], "actualizado": a["actualizado"]})
        cs = consecuencias(a["cons"])
        c["consecuencia_compatible"] += int(f["cons"] in cs or (f["cons"] == "otra" and not cs))
        if not (f["cons"] in cs or (f["cons"] == "otra" and not cs)):
            ejemplos.append({"id": f["variation_id"], "campo": "consecuencia", "local": f["cons"], "api": a["cons"]})
        # envíos: los de la API que ya existían en la fecha de corte frente a los locales
        antiguos = [s for s in a["envios"] if (s["creado"] or "9999") <= CORTE]
        tocados = [s for s in antiguos if (s["modificado"] or "0000") > CORTE]
        local = Counter(zip(env.loc[env["vkey"] == f["vkey"], "lab"], env.loc[env["vkey"] == f["vkey"], "clase_envio"]))
        api = Counter((s["lab"], clase(s["texto"])) for s in antiguos)
        c["envios_locales"] += sum(local.values())
        c["envios_en_la_API_anteriores_al_corte"] += len(antiguos)
        c["envios_en_la_API_posteriores_al_corte"] += len(a["envios"]) - len(antiguos)
        if local == api:
            c["variantes_con_envios_identicos"] += 1
        else:
            falta, sobra = api - local, local - api
            if tocados or (a["actualizado"] or "") > CORTE:
                c["variantes_con_diferencias_y_registro_modificado_tras_el_corte"] += 1
            else:
                c["variantes_con_diferencias_sin_explicar"] += 1
            c["envios_que_difieren"] += max(sum(falta.values()), sum(sobra.values()))
            ejemplos.append({"id": f["variation_id"], "campo": "envios", "solo_en_API": [list(k) for k in falta], "solo_en_local": [list(k) for k in sobra],
                             "actualizado": a["actualizado"], "envios_modificados_tras_el_corte": len(tocados)})
        if (i + 1) % 25 == 0:
            print(f"  {i + 1}/{len(cv)}", flush=True)
    (SAL / "clinvar_api_registros.json").write_text(json.dumps(registros), encoding="utf-8")
    res = {"fecha": time.strftime("%Y-%m-%d"), "fuente": "NCBI E-utilities, efetch db=clinvar rettype=vcv", "fecha_de_corte_de_los_datos_locales": CORTE,
           "semilla": SEMILLA, "variantes_en_la_muestra": int(len(m)), "recuentos": dict(c), "ejemplos_de_diferencias": ejemplos[:40]}
    (RAIZ / "results" / "verificacion_clinvar_api.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(res, indent=2, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main(*[int(x) for x in sys.argv[1:]])
