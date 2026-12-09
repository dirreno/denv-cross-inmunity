"""Número de secuencias por linaje, en la ventana exacta de cada skyline.

Dos figuras, pensadas para ir junto al panel de Rₑ correspondiente de
`figures/bdsky_Re_por_serotipo.png`:

  1. `secuencias_linajes_DENV2_skyline.png`
     Conteos apilados de `2III_D.2` y `2II_F.1.1.2` sobre la ventana del panel
     DENV-2 del skyline. Es el reemplazo del linaje residente por el entrante.

  2. `secuencias_3III_C1_reemergencia.png`
     Conteos de `3III_C.1` sobre la ventana del skyline de la reemergencia.
     Solo el bloque reciente: en esa ventana `3III_C.1` es el único linaje de
     DENV-3 presente.

El eje x NO se escribe a mano. Las dos ventanas se recalculan con la misma
función `ventana()` del notebook, sobre `output/bdsky_Re_intervalos.csv`, para
que no puedan desincronizarse del skyline.

Las fechas salen de la metadata de `colombia_data` y no de `dates_beauti.txt`:
las dos coinciden al día, pero la metadata además dice la RESOLUCIÓN de cada
fecha (día, mes o solo año), y eso es lo que permite decidir si el binning
sub-anual está justificado. El script lo comprueba y avisa.
"""

from __future__ import annotations

import csv
import datetime
import json
import os
import sys
from collections import Counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
INTERVALOS = os.path.join(RAIZ, "output", "bdsky_Re_intervalos.csv")
META = os.path.join(RAIZ, "resources", "colombia_data", "metadata", "E_DENV{}_meta.tsv")
NOTEBOOK = os.path.join(RAIZ, "notebooks", "TransmissionDynamics.ipynb")
FIGS = os.path.join(RAIZ, "figures")
TSV = os.path.join(RAIZ, "output", "secuencias_linajes_skyline.tsv")

SERO_COLORS = {1: "#D55E00", 2: "#009E73", 3: "#56B4E9", 4: "#CC79A7"}

# Espejo del orden de LINAJES en TransmissionDynamics.ipynb: el matiz es el
# serotipo y el tono el linaje, con `orden` fijando cuál es el tono oscuro.
ORDEN = {2: ["2III_D.2", "2II_F.1.1.2"],
         3: ["3III_C.1", "3III_C.2"]}

PASO = 0.25                    # trimestres de calendario
OTROS = "otros linajes"
GRIS = "#A9B2B9"          # la banda recesiva de "otros linajes"


# ------------------------------------------------- colores del notebook -----
def carga_lineage_shades():
    """Saca `lineage_shades` de la celda del notebook, sin copiarla aquí.

    Es la función que decide el color de cada linaje en todas las figuras del
    análisis. Duplicarla sería garantizar que algún día diverjan, así que se
    ejecuta la misma celda, recortada justo antes del bucle que necesita
    LINAJES (que aquí no existe).
    """
    nb = json.load(open(NOTEBOOK, encoding="utf-8"))
    fuente = None
    for c in nb["cells"]:
        s = "".join(c.get("source", []))
        if "def lineage_shades(" in s:
            fuente = s.split("# El matiz es el serotipo")[0]
            break
    if fuente is None:
        raise SystemExit("no encontré lineage_shades en %s" % NOTEBOOK)
    ns = {"np": np, "mcolors": mcolors}
    exec(compile(fuente, "<celda colores>", "exec"), ns)
    return ns["lineage_shades"]


def colores(sero: int, lineage_shades) -> dict:
    """Color por linaje, idéntico al que usa el skyline."""
    d = dict(zip(ORDEN[sero], lineage_shades(SERO_COLORS[sero], len(ORDEN[sero]))))
    d[OTROS] = GRIS
    return d


# ------------------------------------------------------------- datos --------
def decimal(s: str):
    """'YYYY-MM-DD' -> (año decimal, resolución). Resolución: dia | mes | anio."""
    s = (s or "").strip()
    if len(s) == 10 and "XX" not in s:
        d = datetime.date.fromisoformat(s)
        ini = datetime.date(d.year, 1, 1).toordinal()
        fin = datetime.date(d.year + 1, 1, 1).toordinal()
        return d.year + (d.toordinal() - ini) / (fin - ini), "dia"
    if len(s) == 7 and "XX" not in s:
        return int(s[:4]) + (int(s[5:7]) - 0.5) / 12, "mes"
    if len(s) >= 4 and s[:4].isdigit():
        return int(s[:4]) + 0.5, "anio"
    return None, "mala"


def ventana(filas, margen_izq=0.10, margen_der=0.04):
    """La misma ventana que dibuja el skyline: sin el tallo, con sus márgenes."""
    s = [r for r in filas if r["tallo"] != "True"]
    ini = min(float(r["ini"]) for r in s)
    fin = max(float(r["fin"]) for r in s)
    span = fin - ini
    return ini - margen_izq * span, fin + margen_der * span


def intervalos():
    with open(INTERVALOS, encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def tabla(sero: int, x0: float, x1: float, interes: list[str]):
    """Conteos por trimestre de calendario dentro de la ventana.

    Se cuentan TODAS las secuencias colombianas del serotipo que caen en la
    ventana; las que no son de los linajes de interés van a `otros linajes`,
    para que la figura no esconda lo que hay.
    """
    with open(META.format(sero), encoding="utf-8") as fh:
        filas = list(csv.DictReader(fh, delimiter="\t"))

    datos, res = [], Counter()
    for x in filas:
        f, r = decimal(x["date"])
        if f is not None and x0 <= f < x1:
            datos.append((f, x["lineage"]))
            res[r] += 1

    if res["anio"]:
        print("   AVISO: %d de %d fechas traen solo el año; el binning "
              "trimestral les da una precisión que no tienen"
              % (res["anio"], len(datos)), file=sys.stderr)

    # Trimestres de calendario (Y,00 Y,25 Y,50 Y,75), no desde el borde de la
    # ventana: así los bordes de barra caen en fechas legibles.
    b0 = np.floor(x0 / PASO) * PASO
    bordes = np.arange(b0, x1 + PASO, PASO)
    claves = list(interes) + [OTROS]

    out = []
    for b in bordes:
        if b >= x1:
            continue
        c = {k: 0 for k in claves}
        for f, lin in datos:
            if b <= f < b + PASO:
                c[lin if lin in interes else OTROS] += 1
        out.append(dict(ini=round(float(b), 4), n=sum(c.values()), **c))
    return out, claves, dict(res)


# ------------------------------------------------------------ figura --------
def figura(filas, claves, col, x0, x1, salida, etiqueta_y):
    # Geometria y estilo calcados de los paneles de bdsky_Re_por_serotipo.png:
    # misma anchura de figura, misma rejilla, mismas espinas y —sobre todo— el
    # mismo localizador de marcas que `estilo_re`. Asi el eje temporal sale
    # identico y las dos figuras se pueden leer apiladas.
    fig, ax = plt.subplots(figsize=(9, 2.9))
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")

    ax.set_axisbelow(True)
    ax.grid(alpha=0.18, lw=0.6)
    ax.spines[["top", "right"]].set_visible(False)

    izq = np.array([f["ini"] for f in filas], dtype=float)
    base = np.zeros(len(filas))
    for k in claves:
        alto = np.array([f[k] for f in filas], dtype=float)
        if alto.sum() == 0:            # no se dibuja ni se lista lo que no hay
            continue
        ax.bar(izq, alto, bottom=base, width=PASO, align="edge",
               color=col[k], label=k, zorder=3,
               edgecolor="white", linewidth=0.7)
        base = base + alto

    ax.set_xlim(x0, x1)
    ax.set_ylim(0, max(base.max() * 1.18, 1))

    # El mismo localizador que `estilo_re`: en la ventana de DENV-2 da años
    # enteros y en la corta de la reemergencia da decimales (2023,3 2023,6...),
    # exactamente las marcas que ya lleva el skyline.
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(6, integer=True))
    ax.tick_params(axis="both", labelsize=10)
    ax.set_ylabel(etiqueta_y, fontsize=11, fontweight="bold")

    ax.legend(frameon=False, fontsize=9.5, ncol=len(claves), loc="upper left")

    fig.savefig(salida, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("   figura: %s" % salida, file=sys.stderr)


def main() -> None:
    lineage_shades = carga_lineage_shades()
    inter = intervalos()
    todas = []

    # ---- DENV-2: ventana del panel, union de las de los dos linajes --------
    tags2 = ["DENV2_2III_D2", "DENV2_2II_F1112"]
    vs = [ventana([r for r in inter if r["tag"] == t]) for t in tags2]
    x0, x1 = min(v[0] for v in vs), max(v[1] for v in vs)
    print("DENV2  ventana del skyline: %.4f – %.4f" % (x0, x1), file=sys.stderr)
    filas, claves, res = tabla(2, x0, x1, ORDEN[2])
    print("   resolución de fecha: %s" % res, file=sys.stderr)
    figura(filas, claves, colores(2, lineage_shades), x0, x1,
           os.path.join(FIGS, "secuencias_linajes_DENV2_skyline.png"),
           "DENV-2\nsecuencias")
    todas += [dict(figura="DENV2_skyline", **f) for f in filas]

    # ---- DENV-3: solo el bloque reciente, la ventana de la reemergencia ----
    reem = [r for r in inter if r["tag"] == "DENV3_3III_C1_2023"]
    y0, y1 = ventana(reem)
    print("DENV3  ventana del skyline de la reemergencia: %.4f – %.4f"
          % (y0, y1), file=sys.stderr)
    filas3, claves3, res3 = tabla(3, y0, y1, ORDEN[3])
    print("   resolución de fecha: %s" % res3, file=sys.stderr)
    figura(filas3, claves3, colores(3, lineage_shades), y0, y1,
           os.path.join(FIGS, "secuencias_3III_C1_reemergencia.png"),
           "DENV-3 · reemergencia\nsecuencias")
    todas += [dict(figura="DENV3_reemergencia", **f) for f in filas3]

    # Formato largo: en ancho, las filas de DENV2 arrastraban columnas de
    # linajes de DENV3 llenas de ceros.
    with open(TSV, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["figura", "trimestre_ini", "linaje", "secuencias",
                    "n_trimestre"])
        for f in todas:
            for k, v in f.items():
                if k in ("figura", "ini", "n"):
                    continue
                if f["n"] or v:
                    w.writerow([f["figura"], f["ini"], k, v, f["n"]])
    print("tabla: %s" % TSV, file=sys.stderr)


if __name__ == "__main__":
    main()
