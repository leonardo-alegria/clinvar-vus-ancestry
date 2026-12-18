"""Verificación 11: los resultados de v5, v6, v8 y v9 sin redondear.

Los JSON de results/ guardan las cifras con tres decimales. Cuando una cifra guardada acaba en 5 (por ejemplo,
1,365), su segunda cifra decimal no se puede decidir sin el valor completo: puede ser 1,36 o 1,37.

Este script vuelve a ejecutar esos análisis con el mismo código, los mismos datos y las mismas semillas, pero sin
redondear (desactiva round() en los módulos de verificacion/; el redondeo solo afecta a la salida, nunca al cálculo).
Guarda el resultado en results/precision_completa/, con el mismo nombre de archivo que el original.

Los JSON originales no se tocan: mientras corre, el original queda en solo lectura y toda escritura dirigida a
results/ se desvía a results/precision_completa/.

Uso:
  python verificacion/v11_precision_completa.py v5        (y v6, v8, v9: uno cada vez; cada uno carga unos 3 GB)
  python verificacion/v11_precision_completa.py comparar  (comprueba la reproducción y lista los empates resueltos)
Salida de «comparar»: results/precision_completa/comparacion.json
"""
import importlib
import json
import os
import pathlib
import stat
import sys
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

AQUI = Path(__file__).resolve().parent
RAIZ = AQUI.parent
RES = RAIZ / "results"
SAL = RES / "precision_completa"
MODULOS = {"v5": ("v5_revision", "verificacion_revision.json"),
           "v6": ("v6_emparejar", "verificacion_emparejamiento.json"),
           "v8": ("v8_gnomad_v2", "verificacion_gnomad_v2.json"),
           "v9": ("v9_primer_envio", "verificacion_primer_envio.json")}


def sin_redondeo(x, n=None):
    return x


def ejecutar(clave):
    nombre, archivo = MODULOS[clave]
    sys.path.insert(0, str(AQUI))
    SAL.mkdir(exist_ok=True)
    original = RES / archivo
    escribir = pathlib.Path.write_text

    def desviar(self, data, *a, **k):
        p = Path(self).resolve()
        if p.parent == RES.resolve():
            p = SAL / p.name
        return escribir(p, data, *a, **k)

    modo = original.stat().st_mode
    os.chmod(original, stat.S_IREAD)
    pathlib.Path.write_text = desviar
    try:
        mod = importlib.import_module(nombre)
        for m in list(sys.modules.values()):
            f = getattr(m, "__file__", None)
            if f and Path(f).resolve().parent == AQUI:
                m.round = sin_redondeo
        mod.main()
    finally:
        pathlib.Path.write_text = escribir
        os.chmod(original, modo)


def decimales(v):
    return max(0, -Decimal(str(v)).as_tuple().exponent)


def redondea(v, d):
    return float(Decimal(repr(float(v))).quantize(Decimal(1).scaleb(-d), rounding=ROUND_HALF_UP))


def recorre(a, b, ruta, out):
    if isinstance(a, dict):
        for k, x in a.items():
            if not isinstance(b, dict) or k not in b:
                out["sin_pareja"].append(f"{ruta}/{k}")
            else:
                recorre(x, b[k], f"{ruta}/{k}", out)
    elif isinstance(a, list):
        if not isinstance(b, list) or len(a) != len(b):
            out["sin_pareja"].append(ruta)
            return
        for i, (x, y) in enumerate(zip(a, b)):
            recorre(x, y, f"{ruta}[{i}]", out)
    elif isinstance(a, bool) or a is None or isinstance(a, str):
        if a != b:
            out["distintas"].append({"ruta": ruta, "guardado": a, "completo": b})
    elif isinstance(a, (int, float)):
        out["cifras"] += 1
        if not isinstance(b, (int, float)):
            out["distintas"].append({"ruta": ruta, "guardado": a, "completo": b})
            return
        d = decimales(a)
        if abs(b - a) > 0.5 * 10 ** -d + 1e-9:
            out["distintas"].append({"ruta": ruta, "guardado": a, "completo": b})
            return
        if d >= 1 and str(Decimal(str(a)))[-1] == "5":
            out["empates"] += 1
            antes, ahora = redondea(a, d - 1), redondea(b, d - 1)
            if antes != ahora:
                out["empates_que_cambian_con_redondeo_hacia_arriba"].append(
                    {"ruta": ruta, "guardado": a, "completo": round(b, 6), f"con_{d - 1}_decimales": ahora, "en_lugar_de": antes})


def comparar():
    resumen = {}
    for clave, (_, archivo) in MODULOS.items():
        p = SAL / archivo
        if not p.exists():
            resumen[archivo] = "sin ejecutar"
            continue
        out = {"cifras": 0, "distintas": [], "sin_pareja": [], "empates": 0, "empates_que_cambian_con_redondeo_hacia_arriba": []}
        recorre(json.loads((RES / archivo).read_text(encoding="utf-8")), json.loads(p.read_text(encoding="utf-8")), "", out)
        resumen[archivo] = out
        print(f"{archivo}: {out['cifras']} cifras, {len(out['distintas'])} distintas, {len(out['sin_pareja'])} sin pareja, "
              f"{out['empates']} empates, {len(out['empates_que_cambian_con_redondeo_hacia_arriba'])} cambian", flush=True)
    resumen["nota"] = ("«distintas»: cifras cuyo valor completo no redondea a lo guardado (debería estar vacío). «empates»: cifras guardadas "
                       "que acaban en 5. «empates_que_cambian…»: aquellas en las que el valor completo, redondeado con un decimal menos, no "
                       "coincide con el redondeo hacia arriba de lo guardado.")
    (SAL / "comparacion.json").write_text(json.dumps(resumen, indent=2, ensure_ascii=False), encoding="utf-8")


if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] not in [*MODULOS, "comparar"]:
        sys.exit(__doc__)
    comparar() if sys.argv[1] == "comparar" else ejecutar(sys.argv[1])
