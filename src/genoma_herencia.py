"""Genoma completo: exceso de VUS según el modo de herencia del gen (GenCC).

El criterio BS2 usa adultos sanos: homocigotos si la enfermedad es recesiva y heterocigotos si es dominante. Si el exceso
de VUS frente a NFE viene sobre todo de los homocigotos observados (secciones 13.6, 13.11 y 13.19 del informe), debería
ser mayor en los genes de herencia recesiva y desaparecer en ellos al igualar los homocigotos.

1. Modo de herencia de cada gen según GenCC. Cuentan las aserciones de clasificación Definitive, Strong o Moderate
   (sensibilidad: también Supportive, que es como envía Orphanet). Categorías: «solo AR», «solo AD», «AD y AR» (o
   semidominante) y «sin dato» (gen ausente, o sin aserción autosómica dominante, recesiva o semidominante de ese nivel).
   El gen se busca por su símbolo actual de HGNC y, si no aparece, por el símbolo con el que se envió.
2. Por categoría, cada grupo frente a NFE: OR de Mantel-Haenszel dentro de laboratorio x consecuencia x sub-banda, y lo
   mismo con los homocigotos observados (4 tramos), como la Tabla 4. «todos» repite el análisis principal.
3. IC95 por remuestreo de genes (200 réplicas). En cada réplica se remuestrean los genes una sola vez para todas las
   categorías, así que también hay IC del cociente «OR con homocigotos / OR sin ellos» y de la comparación entre AR y AD.
4. Comprobaciones: puntos de VUS «de más» (el % de VUS de AD es mucho más bajo que el de AR, y la OR depende de esa base)
   y OR sin los 1, 5 y 10 genes con más envíos del grupo, en «solo AR» y «solo AD».

Entradas: cache/gencc/gencc-submissions.tsv (de https://search.thegencc.org/download/action/submissions-export-tsv,
          descargado el 3 dic. 2026), cache/genoma/envios_max8.parquet, cache/genoma/gnomad_exomes_nhom_chr*.parquet,
          results/genoma_cruce.parquet
Salida:   results/genoma_herencia_max8.json (valores sin redondear)
Uso:      python -m src.genoma_herencia
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import src.genoma_homocigotos as H  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results"
GENCC = ROOT / "cache" / "gencc" / "gencc-submissions.tsv"
OTRAS = ("amr", "afr", "eas", "sas")
B = 200
SEMILLA = 2026
NIVELES = {"principal": ("Definitive", "Strong", "Moderate"),
           "con_supportive": ("Definitive", "Strong", "Moderate", "Supportive")}
CATS = ("todos", "solo_AR", "solo_AD", "AD_y_AR", "sin_dato")
ESPEC = {"base": ["lab", "cons", "sb"], "mas_homocigotos": ["lab", "cons", "sb", "nhom4"]}
MODO = {"Autosomal dominant": "AD", "Autosomal recessive": "AR", "Semidominant": "SD"}


def leer_gencc():
    g = pd.read_csv(GENCC, sep="\t", dtype=str, keep_default_na=False,
                    usecols=["gene_symbol", "submitted_as_hgnc_symbol", "classification_title", "moi_title", "submitted_run_date"])
    info = {"archivo": str(GENCC.relative_to(ROOT)), "bytes": GENCC.stat().st_size,
            "sha256": hashlib.sha256(GENCC.read_bytes()).hexdigest(), "filas": int(len(g)),
            "genes": int(g["gene_symbol"].nunique()), "fecha_de_ejecucion_mas_reciente": max(g["submitted_run_date"])}
    return g, info


def categorias(g, niveles):
    """Serie símbolo -> categoría, por símbolo actual y por símbolo enviado."""
    t = g[g["classification_title"].isin(niveles)].assign(modo=lambda x: x["moi_title"].map(MODO)).dropna(subset=["modo"])

    def cat(modos):
        m = set(modos)
        if "SD" in m or {"AD", "AR"} <= m:
            return "AD_y_AR"
        return "solo_AR" if "AR" in m else "solo_AD"

    actual = t[t["gene_symbol"] != ""].groupby("gene_symbol")["modo"].agg(cat)
    enviado = t[t["submitted_as_hgnc_symbol"] != ""].groupby("submitted_as_hgnc_symbol")["modo"].agg(cat)
    return actual, enviado


def asignar(e, actual, enviado):
    por_actual = e["gene_name"].map(actual)
    por_enviado = e["gene_name"].map(enviado)
    cat = por_actual.fillna(por_enviado).fillna("sin_dato")
    info = {"envios_por_simbolo_actual": int(por_actual.notna().sum()),
            "envios_solo_por_simbolo_enviado": int((por_actual.isna() & por_enviado.notna()).sum()),
            "genes_por_categoria": {c: int(e.loc[cat == c, "gene_name"].nunique()) for c in CATS[1:]}}
    return cat.to_numpy(), info


def tabla(df, estratos, gcod):
    """Celdas gen x estrato con a, b, c, d (g=1 frente a g=0; desenlace vus)."""
    k = df.groupby(estratos, observed=True).ngroup().to_numpy()
    cel = pd.DataFrame({"k": k, "gen": gcod,
                        "a": (df["g"] == 1) & (df["vus"] == 1), "b": (df["g"] == 1) & (df["vus"] == 0),
                        "c": (df["g"] == 0) & (df["vus"] == 1), "d": (df["g"] == 0) & (df["vus"] == 0)})
    cel = cel.groupby(["gen", "k"], as_index=False)[["a", "b", "c", "d"]].sum()
    return {"kk": cel["k"].to_numpy(), "gg": cel["gen"].to_numpy(), "K": int(k.max()) + 1,
            "M": cel[["a", "b", "c", "d"]].to_numpy(float)}


def calc(t, w):
    s = np.stack([np.bincount(t["kk"], weights=t["M"][:, j] * w, minlength=t["K"]) for j in range(4)], axis=1)
    a, b, c, d = s.T
    n = a + b + c + d
    ok = ((a + b) > 0) & ((c + d) > 0) & ((a + c) > 0) & ((b + d) > 0)
    num, den = (a[ok] * d[ok] / n[ok]).sum(), (b[ok] * c[ok] / n[ok]).sum()
    return (num / den if den > 0 else np.nan), float(n[ok].sum()), float((a + b)[ok].sum()), float((a + b).sum())


def ic(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x) & (x > 0)]
    return [float(np.percentile(x, 2.5)), float(np.percentile(x, 97.5))], int(B - len(x))


def puntos(df, estr):
    """Puntos de VUS «de más»: % de VUS observado en los envíos del grupo menos el esperado con la tasa de NFE de su
    estrato, en los envíos del grupo de estratos con NFE. Devuelve (puntos, fracción del grupo en esos estratos)."""
    t = df.assign(k=df.groupby(estr, observed=True).ngroup())
    tasa = t[t["g"] == 0].groupby("k")["vus"].mean()
    gr = t[t["g"] == 1]
    p = gr["k"].map(tasa)
    ok = p.notna()
    return 100 * float(gr.loc[ok, "vus"].mean() - p[ok].mean()), float(ok.mean())


def mh_punto(df, estr):
    """OR de Mantel-Haenszel sin remuestreo."""
    t = tabla(df, estr, np.zeros(len(df), int))
    return float(calc(t, np.ones(len(t["kk"])))[0])


def describir(t):
    return {"envios": int(len(t)), "genes": int(t["gene_name"].nunique()), "VUS_%": 100 * float(t["vus"].mean()),
            "con_algun_homocigoto_%": 100 * float((t["nhom"] >= 1).mean()), "mediana_homocigotos": float(t["nhom"].median())}


def main():
    H.SUF = "_max8"
    e, coherencia = H.cargar()
    e = e.reset_index(drop=True)
    g, info_gencc = leer_gencc()
    gcod = pd.factorize(e["gene_name"])[0]
    G = int(gcod.max()) + 1
    res = {"banda": "AF máxima 0,1-1 %", "definicion": "máximo entre 8 grupos", "bootstrap_por_gen": B, "semilla": SEMILLA,
           "n_envios": int(len(e)), "gencc": info_gencc, "niveles": {k: list(v) for k, v in NIVELES.items()}, "resultados": {}}
    tablas = {}
    for nivel, niveles in NIVELES.items():
        actual, enviado = categorias(g, niveles)
        cat, info = asignar(e, actual, enviado)
        r = res["resultados"][nivel] = {"asignacion": info, "descripcion": {}, "OR": {}, "puntos_de_VUS": {},
                                        "sin_los_genes_con_mas_envios_del_grupo": {}}
        for c in CATS:
            sel = np.ones(len(e), bool) if c == "todos" else cat == c
            r["descripcion"][c] = {p.upper(): describir(e[sel & (e["dom5_pop"] == p).to_numpy()]) for p in ("nfe",) + OTRAS}
            for p in OTRAS:
                m = sel & e["dom5_pop"].isin([p, "nfe"]).to_numpy()
                x = e[m].assign(g=lambda t: (t["dom5_pop"] == p).astype(int))
                for s, estr in ESPEC.items():
                    tablas[(nivel, c, p, s)] = tabla(x, estr, gcod[m])
                    pts, frac = puntos(x, estr)
                    r["puntos_de_VUS"].setdefault(c, {}).setdefault(p.upper(), {})[s] = {"puntos": pts, "fraccion_del_grupo": frac}
                # ¿pesan unos pocos genes? OR sin los 1, 5 y 10 genes con más envíos del grupo
                if c in ("solo_AR", "solo_AD"):
                    top = x.loc[x["g"] == 1, "gene_name"].value_counts().index
                    r["sin_los_genes_con_mas_envios_del_grupo"].setdefault(c, {})[p.upper()] = {
                        str(n): {s: mh_punto(x[~x["gene_name"].isin(top[:n])], estr) for s, estr in ESPEC.items()} | {"genes_quitados": list(top[:n])}
                        for n in (1, 5, 10)}
        print(nivel, json.dumps(info, ensure_ascii=False), flush=True)

    est = {k: calc(t, np.ones(len(t["kk"]))) for k, t in tablas.items()}
    rng = np.random.default_rng(SEMILLA)
    boot = {k: np.empty(B) for k in tablas}
    for i in range(B):
        cuenta = np.bincount(rng.integers(0, G, G), minlength=G).astype(float)
        for k, t in tablas.items():
            boot[k][i] = calc(t, cuenta[t["gg"]])[0]
        if (i + 1) % 50 == 0:
            print("réplica", i + 1, flush=True)

    for nivel in NIVELES:
        r = res["resultados"][nivel]
        for c in CATS:
            for p in OTRAS:
                d = r["OR"].setdefault(c, {}).setdefault(p.upper(), {})
                for s in ESPEC:
                    o, n_env, n_g1, n_g1_tot = est[(nivel, c, p, s)]
                    lim, malas = ic(boot[(nivel, c, p, s)])
                    d[s] = {"OR": float(o), "IC95": lim, "replicas_no_validas": malas, "envios_en_estratos_con_los_dos_grupos": int(n_env),
                            "fraccion_del_grupo_en_esos_estratos": n_g1 / n_g1_tot if n_g1_tot else None}
                cociente = boot[(nivel, c, p, "mas_homocigotos")] / boot[(nivel, c, p, "base")]
                lim, malas = ic(cociente)
                d["cociente_con_entre_sin_homocigotos"] = {"valor": float(est[(nivel, c, p, "mas_homocigotos")][0] / est[(nivel, c, p, "base")][0]),
                                                           "IC95": lim, "replicas_no_validas": malas}
        # comparación AR frente a AD: cociente de OR (base y con homocigotos) y cociente de los cocientes
        comp = r["AR_frente_a_AD"] = {}
        for p in OTRAS:
            q = comp[p.upper()] = {}
            for s in ESPEC:
                v = est[(nivel, "solo_AR", p, s)][0] / est[(nivel, "solo_AD", p, s)][0]
                lim, malas = ic(boot[(nivel, "solo_AR", p, s)] / boot[(nivel, "solo_AD", p, s)])
                q[f"OR_AR_entre_OR_AD_{s}"] = {"valor": float(v), "IC95": lim, "replicas_no_validas": malas}
            ar = boot[(nivel, "solo_AR", p, "mas_homocigotos")] / boot[(nivel, "solo_AR", p, "base")]
            ad = boot[(nivel, "solo_AD", p, "mas_homocigotos")] / boot[(nivel, "solo_AD", p, "base")]
            v = (est[(nivel, "solo_AR", p, "mas_homocigotos")][0] / est[(nivel, "solo_AR", p, "base")][0]) / \
                (est[(nivel, "solo_AD", p, "mas_homocigotos")][0] / est[(nivel, "solo_AD", p, "base")][0])
            lim, malas = ic(ar / ad)
            q["cociente_AR_entre_cociente_AD"] = {"valor": float(v), "IC95": lim, "replicas_no_validas": malas}
        print(nivel, json.dumps({c: {p: [round(x["base"]["OR"], 3), round(x["mas_homocigotos"]["OR"], 3)] for p, x in v.items()}
                                 for c, v in r["OR"].items()}), flush=True)
    (OUT / "genoma_herencia_max8.json").write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    print("TERMINADO", flush=True)


if __name__ == "__main__":
    main()
