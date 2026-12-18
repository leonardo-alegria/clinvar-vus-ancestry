# Resultados sin redondear

Copias, sin redondear, de cuatro archivos de `results/`, con el mismo nombre:

- `verificacion_revision.json` (v5)
- `verificacion_emparejamiento.json` (v6)
- `verificacion_gnomad_v2.json` (v8)
- `verificacion_primer_envio.json` (v9)

**Por qué existen.** Los originales guardan las cifras con tres decimales. Cuando una cifra guardada acaba en 5 (por ejemplo, 1,365), la segunda cifra decimal no se puede decidir sin el valor completo: puede ser 1,36 o 1,37.

**Cómo se generan.** Con `python verificacion/v11_precision_completa.py v5` (y `v6`, `v8`, `v9`). Vuelve a ejecutar el mismo script de `verificacion/`, con los mismos datos y las mismas semillas, pero sin redondear la salida. Los originales no se tocan.

**Comprobación.** `python verificacion/v11_precision_completa.py comparar` escribe `comparacion.json`. Ahí se ve que cada cifra completa redondea a la guardada y qué empates cambian al redondearlos a dos decimales.

**Uso.** `src/figuras_preprint.py` lee estos archivos cuando existen, en lugar de los originales. Las cifras de los borradores que caían en un empate se redondearon desde aquí (informe, sección 13.18).
