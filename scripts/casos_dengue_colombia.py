"""Casos de dengue notificados en Colombia, 2000-2024 (SIVIGILA, evento 210).

Recalcula la serie anual desde los archivos crudos del portal SIVIGILA y dibuja
la figura. NO usa `dengue_yearly_counts.csv`: ese archivo cuenta FILAS, y en
2000-2006 una fila es un agregado municipio-semana de muchos casos, no un caso.
Ver docs/metodos_casos_dengue.md.

Dos formatos conviven en la serie:

  2000-2006  notificacion agregada por municipio-semana. Los casos estan en
             columnas (PROBABLES + CONFIRMADOS, o 'TOTAL CASOS'), hay que sumar.
  2007-2024  listado individual, una fila por caso. Contar filas.

El script audita cada archivo (año declarado, semanas cubiertas) y marca los
años que no son comparables en vez de dibujarlos como si lo fueran.
"""

from __future__ import annotations

import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# ---------------------------------------------------------------- rutas -----
# Los crudos de SIVIGILA viven FUERA de este repo (pesan ~700 MB).
DATOS = os.environ.get("SIVIGILA_DIR", r"D:\EQUIPO\Documents HDD\Tesis\dengue")
RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIG = os.path.join(RAIZ, "figures", "casos_dengue_colombia.png")
TSV = os.path.join(RAIZ, "output", "casos_dengue_colombia.tsv")

PLANTILLA = "Datos_{}_210.csv"
AGREGADOS = range(2000, 2007)
INDIVIDUAL = range(2007, 2025)
SEM_MIN_COMPLETO = 48          # menos semanas que esto -> año parcial

# La figura solo dibuja 2007 en adelante: es el tramo homogeneo, con listado
# individual de casos y cobertura completa. 2000-2006 se siguen auditando y
# quedan en el TSV, pero no son comparables y no se grafican. Si algun dia se
# vuelven a descargar bien 2003/2005/2006, bajar este corte.
ANIO_FIG_MIN = 2007

# -------------------------------------------------------------- estilo ------
ACENTO = "#6B3FA0"             # mismo morado que el resto de figuras de la tesis
TENUE = "#B9A5D4"              # mismo tono, mas claro: notificacion agregada
GRIS = "#A9B2B9"
TEXTO = "#30363C"
SUAVE = "#5B6670"
REJILLA = "#E5E7EB"


def leer_agregado(ruta: str) -> dict:
    """Suma casos de un archivo agregado y audita año y semanas.

    2000-2003: EVENTO;...;PROBABLES;CONFIRMADOS;...  -> probables + confirmados
    2004-2006: ...;'TOTAL CASOS';...                 -> columna de total

    Se lee como latin-1 para no perder bytes: el archivo de 2000 viene en una
    codificacion de consola distinta a los demas, y los nombres de evento salen
    con mojibake. El filtro usa el prefijo ASCII 'Dengue Cl', que sobrevive a
    cualquier codificacion de un byte, y asi no se cuela 'Dengue Hemorragico'.
    """
    casos = 0
    anios: dict[str, int] = {}
    semanas: set[int] = set()

    with open(ruta, encoding="latin-1", newline="") as fh:
        lector = csv.reader(fh, delimiter=";")
        cab = next(lector)
        cab = [c.strip().lstrip("\ufeff").upper() for c in cab]

        if "TOTAL CASOS" in cab:                      # 2004-2006
            i_casos = (cab.index("TOTAL CASOS"),)
        else:                                         # 2000-2003
            i_casos = (cab.index("PROBABLES"), cab.index("CONFIRMADOS"))
        i_evento = cab.index("EVENTO")
        i_semana = cab.index("SEMANA")
        i_anio = 0                                    # ANO / A?O, con mojibake

        for fila in lector:
            if len(fila) <= max(i_casos + (i_evento, i_semana)):
                continue
            if not fila[i_evento].strip().startswith("Dengue Cl"):
                continue
            anios[fila[i_anio].strip()] = anios.get(fila[i_anio].strip(), 0) + 1
            try:
                semanas.add(int(fila[i_semana]))
            except ValueError:
                pass
            for i in i_casos:
                try:
                    casos += int(fila[i] or 0)
                except ValueError:
                    pass

    return {"casos": casos, "anios": anios, "semanas": semanas}


def leer_individual(ruta: str) -> dict:
    """Cuenta filas de un listado individual y audita año y semanas."""
    anios: dict[str, int] = {}
    semanas: set[int] = set()
    n = 0

    with open(ruta, encoding="latin-1", newline="") as fh:
        lector = csv.reader(fh, delimiter=";")
        cab = [c.strip().lstrip("\ufeff").upper() for c in next(lector)]
        i_anio = cab.index("ANO")
        i_semana = cab.index("SEMANA")
        for fila in lector:
            if len(fila) <= max(i_anio, i_semana):
                continue
            n += 1
            anios[fila[i_anio].strip()] = anios.get(fila[i_anio].strip(), 0) + 1
            try:
                semanas.add(int(fila[i_semana]))
            except ValueError:
                pass

    return {"casos": n, "anios": anios, "semanas": semanas}


def auditar(anio: int, info: dict) -> tuple[str, str]:
    """Devuelve (estado, nota). estado: ok | parcial | mal_etiquetado."""
    anios = info["anios"]
    if not anios:
        return "mal_etiquetado", "sin filas de dengue"

    # El año que mas aparece dentro del archivo manda sobre el del nombre.
    declarado = max(anios, key=anios.get)
    if declarado != str(anio):
        return ("mal_etiquetado",
                "el archivo contiene datos de %s, no de %d" % (declarado, anio))

    n = len(info["semanas"])
    if n < SEM_MIN_COMPLETO:
        lo, hi = min(info["semanas"]), max(info["semanas"])
        return "parcial", "solo semanas %d-%d (%d de ~52)" % (lo, hi, n)
    return "ok", ""


def recolectar() -> list[dict]:
    filas = []
    for anio in list(AGREGADOS) + list(INDIVIDUAL):
        ruta = os.path.join(DATOS, PLANTILLA.format(anio))
        if not os.path.exists(ruta):
            filas.append({"anio": anio, "casos": None, "fuente": "—",
                          "estado": "ausente", "nota": "archivo no encontrado"})
            continue
        agregado = anio in AGREGADOS
        info = (leer_agregado if agregado else leer_individual)(ruta)
        estado, nota = auditar(anio, info)
        filas.append({
            "anio": anio,
            "casos": None if estado == "mal_etiquetado" else info["casos"],
            "fuente": "agregada" if agregado else "individual",
            "estado": estado,
            "nota": nota,
        })
        print("  %d  %-11s %-14s %s"
              % (anio,
                 "—" if estado == "mal_etiquetado" else "%d" % info["casos"],
                 estado, nota), file=sys.stderr)
    return filas


def figura(filas: list[dict]) -> None:
    filas = [f for f in filas if f["anio"] >= ANIO_FIG_MIN]
    anios = np.array([f["anio"] for f in filas])
    casos = np.array([np.nan if f["casos"] is None else f["casos"] for f in filas],
                     dtype=float)
    agregada = np.array([f["fuente"] == "agregada" for f in filas])
    parcial = np.array([f["estado"] == "parcial" for f in filas])
    falta = np.isnan(casos)

    fig, ax = plt.subplots(figsize=(9.0, 5.0))
    fig.patch.set_facecolor("white")
    ax.set_facecolor("white")

    ax.set_axisbelow(True)
    ax.yaxis.grid(True, color=REJILLA, lw=0.8)
    ax.xaxis.grid(False)
    for lado in ("top", "right", "left"):
        ax.spines[lado].set_visible(False)
    ax.spines["bottom"].set_color(GRIS)
    ax.spines["bottom"].set_linewidth(0.9)

    # Mismo tono en toda la serie: el claro son los años de notificacion
    # agregada, el pleno los de listado individual. El rayado marca los años
    # que el portal sirvio incompletos.
    colores = np.where(agregada, TENUE, ACENTO)
    ax.bar(anios[~parcial & ~falta], casos[~parcial & ~falta],
           color=colores[~parcial & ~falta], width=0.74, zorder=3)
    ax.bar(anios[parcial], casos[parcial], color=TENUE, width=0.74, zorder=3,
           hatch="///", edgecolor="white", linewidth=0.0)

    # El año sin dato NO se interpola: se deja el hueco. Es la unica anotacion
    # que queda dentro del grafico, porque sin ella 2003 se lee como un cero.
    for a in anios[falta]:
        ax.annotate("sin dato", xy=(a, 2500), ha="center", va="bottom",
                    fontsize=7.2, color=SUAVE, rotation=90)

    ax.set_ylim(0, 330000)
    ax.set_yticks(np.arange(0, 330001, 50000))
    ax.set_yticklabels(["0"] + ["%d mil" % (v // 1000)
                                for v in np.arange(50000, 330001, 50000)],
                       fontsize=9, color=TEXTO)
    ax.set_xticks(anios)
    ax.set_xticklabels([str(a) for a in anios], fontsize=8.4, color=TEXTO,
                       rotation=0 if len(anios) <= 20 else 90)
    ax.tick_params(axis="both", length=0, pad=4)

    ax.set_ylabel("Casos notificados", fontsize=10.5, color=TEXTO, labelpad=8)

    # Sin subtitulo ni pie: la salvedad de que la serie cambia de sistema de
    # notificacion en 2007 va en el pie de figura del documento, no dentro del
    # grafico. Aqui ese corte ya lo marca el cambio de tono.

    fig.savefig(FIG, dpi=300, bbox_inches="tight", facecolor="white")
    print("figura: %s" % FIG, file=sys.stderr)


def main() -> None:
    print("auditando %s" % DATOS, file=sys.stderr)
    filas = recolectar()

    os.makedirs(os.path.dirname(TSV), exist_ok=True)
    with open(TSV, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["anio", "casos", "unidad_fuente", "estado", "nota"])
        for f in filas:
            w.writerow([f["anio"], "" if f["casos"] is None else f["casos"],
                        f["fuente"], f["estado"], f["nota"]])
    print("tabla: %s" % TSV, file=sys.stderr)

    os.makedirs(os.path.dirname(FIG), exist_ok=True)
    figura(filas)


if __name__ == "__main__":
    main()
