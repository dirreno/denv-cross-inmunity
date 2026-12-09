"""Figura combinada: Rₑ, secuencias y casos sobre un mismo eje temporal.

Tres paneles apilados que comparten el eje x, sobre la ventana del skyline de
DENV-2 (la más ancha de las dos recientes):

  1. Rₑ por intervalo de los tres linajes recientes: `2III_D.2` y `2II_F.1.1.2`
     de DENV-2, y `3III_C.1` (2023–24), el clado de la reemergencia de DENV-3.
  2. Secuencias depositadas por trimestre, apiladas por linaje.
  3. Casos de dengue notificados por semana epidemiológica, de SIVIGILA.

El panel de casos se construye por **fecha de inicio de síntomas** (`INI_SIN`),
no por año ni por fecha de notificación: es la fecha epidemiológicamente
correcta para una curva de incidencia, y en 2020–2024 está completa al 100 %
y en formato ISO en los archivos del portal.

Salidas:
  figures/re_secuencias_casos.png
  output/casos_dengue_semanal.tsv   (casos por semana, reutilizable)
"""

from __future__ import annotations

import csv
import datetime
import os
import sys
from collections import Counter, defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from secuencias_linajes_skyline import (  # noqa: E402
    META, ORDEN, PASO, carga_lineage_shades, colores, decimal, intervalos,
    ventana)

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SIVIGILA = os.environ.get("SIVIGILA_DIR", r"D:\EQUIPO\Documents HDD\Tesis\dengue")
FIG = os.path.join(RAIZ, "figures", "re_secuencias_casos.png")
TSV_CASOS = os.path.join(RAIZ, "output", "casos_dengue_semanal.tsv")

TAGS = ["DENV2_2III_D2", "DENV2_2II_F1112", "DENV3_3III_C1_2023"]
ETIQ = {"DENV2_2III_D2": "2III_D.2",
        "DENV2_2II_F1112": "2II_F.1.1.2",
        "DENV3_3III_C1_2023": "3III_C.1 (2023–24)"}

OTROS2 = "otros DENV-2"
CASOS = "#6B3FA0"             # el mismo morado de la figura de casos
GRIS = "#A9B2B9"
SUAVE = "#5B6670"


# --------------------------------------------------------- casos SIVIGILA ---
def casos_semanales(anios=range(2020, 2025)):
    """Casos por semana ISO de inicio de síntomas, situados en el lunes.

    Se agrupa por la fecha de INICIO DE SÍNTOMAS, así que un caso notificado en
    enero puede caer en el año anterior: los totales por año no coinciden
    exactamente con el conteo de filas de cada archivo, y eso es correcto.
    """
    cache: dict[str, tuple] = {}
    por_semana: Counter = Counter()
    sin_fecha = 0

    for anio in anios:
        ruta = os.path.join(SIVIGILA, "Datos_%d_210.csv" % anio)
        if not os.path.exists(ruta):
            print("   falta %s" % ruta, file=sys.stderr)
            continue
        with open(ruta, encoding="latin-1", newline="") as fh:
            lector = csv.reader(fh, delimiter=";")
            cab = [c.strip().lstrip("\ufeff").upper() for c in next(lector)]
            if "INI_SIN" not in cab:
                print("   %d: sin columna INI_SIN" % anio, file=sys.stderr)
                continue
            i = cab.index("INI_SIN")
            for fila in lector:
                if len(fila) <= i:
                    sin_fecha += 1
                    continue
                s = fila[i].strip()
                v = cache.get(s)
                if v is None:
                    try:
                        d = datetime.date.fromisoformat(s)
                        iso = d.isocalendar()
                        # lunes de esa semana ISO, en año decimal
                        lun = datetime.date.fromisocalendar(iso[0], iso[1], 1)
                        ini = datetime.date(lun.year, 1, 1).toordinal()
                        fin = datetime.date(lun.year + 1, 1, 1).toordinal()
                        v = ((iso[0], iso[1]),
                             lun.year + (lun.toordinal() - ini) / (fin - ini))
                    except ValueError:
                        v = False
                    cache[s] = v
                if v is False:
                    sin_fecha += 1
                else:
                    por_semana[v] += 1

    if sin_fecha:
        print("   %d casos sin fecha de inicio de síntomas usable" % sin_fecha,
              file=sys.stderr)
    filas = sorted(((sem[0], sem[1], dec, n)
                    for (sem, dec), n in por_semana.items()),
                   key=lambda r: r[2])
    return filas


# ------------------------------------------------------------ secuencias ----
def secuencias_trimestrales(x0, x1):
    """Conteos por trimestre de los tres linajes, de los dos serotipos.

    Se apilan secuencias de DENV-2 y DENV-3 en el mismo panel: el total es el
    esfuerzo de secuenciación del trimestre, que sí es una cantidad con
    sentido. El matiz del color sigue separando los serotipos.
    """
    datos = []
    for sero in (2, 3):
        with open(META.format(sero), encoding="utf-8") as fh:
            for x in csv.DictReader(fh, delimiter="\t"):
                f, _ = decimal(x["date"])
                if f is not None and x0 <= f < x1:
                    datos.append((f, sero, x["lineage"]))

    claves = [ORDEN[2][0], ORDEN[2][1], OTROS2, "3III_C.1"]
    b0 = np.floor(x0 / PASO) * PASO
    filas = []
    for b in np.arange(b0, x1, PASO):
        c = {k: 0 for k in claves}
        for f, sero, lin in datos:
            if not (b <= f < b + PASO):
                continue
            if sero == 2:
                c[lin if lin in ORDEN[2] else OTROS2] += 1
            elif lin == "3III_C.1":
                c["3III_C.1"] += 1
        filas.append(dict(ini=float(b), **c))
    return filas, claves


# --------------------------------------------------------------- skyline ----
def dibuja_skyline(ax, filas, color):
    """Escalón por intervalos, calcado de `dibuja_skyline` del notebook.

    Trazo grueso donde el HPD 95 % queda fuera de 1 (los únicos intervalos que
    dicen algo) y fino donde lo contiene.

    Una diferencia deliberada con el notebook: aquí el TALLO va punteado y sin
    banda. En `bdsky_Re_por_serotipo.png` cada panel se dibuja en su propia
    ventana y el tallo apenas asoma; en esta figura la ventana es común y el
    tallo de `3III_C.1` cubriría 2021–2022 con una línea plana, pese a que ese
    linaje no tiene ni una secuencia antes de 2023. Punteado se lee como lo que
    es: el tramo entre el último tiempo de cambio y el origen, sin muestras.
    """
    prev = None
    for r in filas:
        inf = r["informativo"] == "True"
        tallo = r["tallo"] == "True"
        ini, fin = float(r["ini"]), float(r["fin"])
        lo, hi, med = float(r["lo"]), float(r["hi"]), float(r["mediana"])
        if tallo:
            ax.hlines(med, ini, fin, color=color, lw=1.2, alpha=0.55,
                      ls=(0, (2, 2.5)), zorder=3)
        else:
            ax.fill_between([ini, fin], [lo] * 2, [hi] * 2, color=color,
                            alpha=0.17 if inf else 0.085, lw=0, zorder=1)
            ax.hlines(med, ini, fin, color=color, lw=3.0 if inf else 1.5,
                      alpha=1.0 if inf else 0.6, zorder=3)
        if prev is not None:
            ax.vlines(ini, prev, med, color=color, lw=1.2, alpha=0.6, zorder=3)
        prev = med


# ----------------------------------------------------------------- figura ---
def main() -> None:
    lineage_shades = carga_lineage_shades()
    inter = intervalos()

    # Ventana: la del panel DENV-2 del skyline, la más ancha de las recientes.
    vs = [ventana([r for r in inter if r["tag"] == t])
          for t in ("DENV2_2III_D2", "DENV2_2II_F1112")]
    x0, x1 = min(v[0] for v in vs), max(v[1] for v in vs)
    print("ventana comun: %.4f – %.4f" % (x0, x1), file=sys.stderr)

    col = colores(2, lineage_shades)
    col.update(colores(3, lineage_shades))
    col[OTROS2] = GRIS
    col_tag = {"DENV2_2III_D2": col["2III_D.2"],
               "DENV2_2II_F1112": col["2II_F.1.1.2"],
               "DENV3_3III_C1_2023": col["3III_C.1"]}

    print("leyendo casos de SIVIGILA...", file=sys.stderr)
    semanas = casos_semanales()
    os.makedirs(os.path.dirname(TSV_CASOS), exist_ok=True)
    with open(TSV_CASOS, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["anio_iso", "semana_iso", "lunes_decimal", "casos"])
        for a, s, d, n in semanas:
            w.writerow([a, s, round(d, 5), n])
    print("tabla: %s (%d semanas)" % (TSV_CASOS, len(semanas)), file=sys.stderr)

    seqs, claves = secuencias_trimestrales(x0, x1)

    fig, axes = plt.subplots(3, 1, figsize=(9, 8.4), sharex=True,
                             gridspec_kw=dict(height_ratios=[1.15, 0.95, 0.95],
                                              hspace=0.16))
    fig.patch.set_facecolor("white")

    # ---- 1. Re ------------------------------------------------------------
    ax = axes[0]
    for tag in TAGS:
        dibuja_skyline(ax, [r for r in inter if r["tag"] == tag], col_tag[tag])
    ax.axhline(1.0, color="#777777", lw=1.2, ls="--", zorder=2)
    ax.set_ylabel("$R_e$", fontsize=12, fontweight="bold")
    ax.set_ylim(0, 2.1)
    from matplotlib.lines import Line2D
    manijas = [Line2D([], [], color=col_tag[t], lw=2.5, label=ETIQ[t])
               for t in TAGS]
    manijas.append(Line2D([], [], color=SUAVE, lw=1.2, ls=(0, (2, 2.5)),
                          label="tallo, sin muestras"))
    ax.legend(handles=manijas, fontsize=8.6, frameon=False, loc="upper left",
              ncol=4, columnspacing=1.4, handlelength=1.8)

    # ---- 2. secuencias ----------------------------------------------------
    ax = axes[1]
    izq = np.array([f["ini"] for f in seqs], dtype=float)
    base = np.zeros(len(seqs))
    for k in claves:
        alto = np.array([f[k] for f in seqs], dtype=float)
        if alto.sum() == 0:
            continue
        ax.bar(izq, alto, bottom=base, width=PASO, align="edge", color=col[k],
               label=k, zorder=3, edgecolor="white", linewidth=0.7)
        base = base + alto
    ax.set_ylabel("Secuencias\npor trimestre", fontsize=11, fontweight="bold")
    ax.set_ylim(0, base.max() * 1.08)
    # Sin leyenda propia: los colores son los mismos del panel de arriba y su
    # leyenda ya los nombra. La unica banda que no aparece alli es el gris de
    # "otros DENV-2", 4 secuencias de 2024.

    # ---- 3. casos ---------------------------------------------------------
    ax = axes[2]
    xs = np.array([d for _, _, d, _ in semanas])
    ys = np.array([n for _, _, _, n in semanas], dtype=float)
    m = (xs >= x0 - 0.02) & (xs <= x1 + 0.02)
    ax.fill_between(xs[m], ys[m], step="post", color=CASOS, alpha=0.22, lw=0,
                    zorder=2)
    ax.step(xs[m], ys[m], where="post", color=CASOS, lw=1.6, zorder=3)
    ax.set_ylabel("Casos de dengue\npor semana", fontsize=11, fontweight="bold")
    ax.set_ylim(0, ys[m].max() * 1.12)
    ax.set_xlabel("Año", fontsize=12)

    for ax in axes:
        ax.set_axisbelow(True)
        ax.grid(alpha=0.18, lw=0.6)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_xlim(x0, x1)
        ax.tick_params(axis="both", labelsize=10)
    axes[-1].xaxis.set_major_locator(
        matplotlib.ticker.MaxNLocator(6, integer=True))

    fig.savefig(FIG, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("figura: %s" % FIG, file=sys.stderr)


if __name__ == "__main__":
    main()
