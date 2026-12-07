"""Variabilidad por sitio de la proteina E en las secuencias colombianas.

Responde a dos preguntas:

  1. Que regiones de E varian mas en las secuencias colombianas.
  2. Cuantos de esos sitios variables caen sobre los sitios epitopicos que usa
     la distancia p-all-epitope, y si es mas de lo esperado por azar.

Todo se hace POR SEROTIPO: las cuatro alineaciones son independientes y los
tamanos muestrales son muy distintos (48 a 467 secuencias), asi que juntarlas
mezclaria diversidad entre serotipos con diversidad dentro de cada uno.

Uso, desde la raiz del repositorio:
    .venv/Scripts/python.exe scripts/variabilidad_E_colombia.py

Salidas:
    figures/variabilidad_E_colombia.png
    figures/variabilidad_E_enriquecimiento.png
    output/variabilidad_E_sitios.tsv
    output/variabilidad_E_enriquecimiento.tsv
"""
import math
from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy import stats

RAIZ = Path(__file__).resolve().parent.parent
AA = RAIZ / "resources/colombia_data/AA_sequences/E_DENV{}_aa_E.fasta"
OUT_FIG = RAIZ / "figures"
OUT_TSV = RAIZ / "output"

# ---- Convenciones del proyecto -------------------------------------------
E_LEN_STD = 495   # longitud del gen E en DENV1, DENV2 y DENV4
DENV3_GAP = 157   # indice 0-based donde DENV3 pierde los residuos 158-159
ECTO_FIN = 394    # ultimo residuo del ectodominio cristalizado (1OAN)

# Sitios epitopicos de DistancesCalculation.ipynb, copiados tal cual.
LOCATIONS = {
    "EDI": [[47, 47], [123, 126], [148, 165], [167, 167],
            [170, 177], [180, 180], [279, 279], [293, 293]],
    "EDII": [[67, 74], [76, 79], [88, 88], [97, 118],
             [215, 215], [219, 219], [233, 233], [237, 237],
             [244, 249], [256, 256], [266, 268], [272, 276]],
    "EDIII": [[282, 282], [298, 311], [314, 370],
              [372, 372], [382, 385], [387, 390]],
}
EPI = {p for t in LOCATIONS.values() for a, b in t for p in range(a, b + 1)}

# Limites de dominio de Modis et al. (2004), fig. 1a. Misma particion que las
# figuras de PyMOL y que ExtraFigures.ipynb.
DOMINIOS = [("I", 1, 51), ("II", 52, 131), ("I", 132, 192), ("II", 193, 279),
            ("I", 280, 295), ("III", 296, 394), ("tallo", 395, E_LEN_STD)]
COL_DOM = {"I": "#C0392B", "II": "#E6C229", "III": "#2E6FAF",
           "tallo": "#B0B0B0"}
NOMBRE_DOM = {"I": "Dominio I", "II": "Dominio II", "III": "Dominio III",
              "tallo": "Tallo y anclaje"}

# ---- Paleta de la figura --------------------------------------------------
# Serie unica (entropia): acento validado con el validador de la guia de
# visualizacion (pasa las seis comprobaciones en modo claro).
ACENTO = "#6B3FA0"
CONTEXTO = "#A9B2B9"      # tallo y anclaje: fuera del analisis, va recesivo
BANDA_EPI = "#EFEAF6"     # region epitopica: superficie, no color de serie
TINTA = "#1F2933"
TINTA_2 = "#5B6670"
REJILLA = "#E4E7EA"

UMBRAL_MAF = 0.01         # frecuencia del alelo minoritario para "sitio variable"


def to_std(seq):
    """Lleva DENV3 a la numeracion comun de DENV1/2/4 (delecion en 158-159)."""
    if len(seq) == E_LEN_STD - 2:
        return seq[:DENV3_GAP] + "--" + seq[DENV3_GAP:]
    return seq


def leer_tips(path):
    """Lee el FASTA quedandose SOLO con las puntas.

    Los archivos traen tambien los nodos internos de la reconstruccion
    ancestral (`>NODE_...`). No son observaciones independientes, asi que
    inflarian el conteo y sesgarian las frecuencias: se descartan.
    """
    seqs, nombre, buf = [], None, []
    with open(path, encoding="utf8") as fh:
        for linea in fh:
            linea = linea.strip()
            if linea.startswith(">"):
                if nombre is not None and not nombre.startswith("NODE_"):
                    seqs.append(to_std("".join(buf)))
                nombre, buf = linea[1:], []
            else:
                buf.append(linea)
    if nombre is not None and not nombre.startswith("NODE_"):
        seqs.append(to_std("".join(buf)))
    return seqs


def dominio_de(pos):
    for d, a, b in DOMINIOS:
        if a <= pos <= b:
            return d
    return "?"


def perfil(seqs):
    """Entropia de Shannon y frecuencia del alelo minoritario por posicion."""
    filas = []
    for p in range(1, E_LEN_STD + 1):
        col = [s[p - 1] for s in seqs if s[p - 1] not in "-X"]
        tot = len(col)
        if tot == 0:                      # hueco de la delecion de DENV3
            filas.append(dict(posicion=p, n=0, entropia=float("nan"),
                              maf=float("nan"), n_variantes=0))
            continue
        c = Counter(col)
        h = -sum((v / tot) * math.log2(v / tot) for v in c.values())
        filas.append(dict(posicion=p, n=tot, entropia=h,
                          maf=1 - c.most_common(1)[0][1] / tot,
                          n_variantes=len(c)))
    return pd.DataFrame(filas)


def enriquecimiento(df, umbral):
    """Test hipergeometrico de sobre-representacion en sitios epitopicos.

    El universo es el ectodominio 1-394 realmente observado en ese serotipo
    (DENV3 pierde 158-159), porque es el tramo donde estan definidos tanto la
    estructura como los sitios epitopicos.
    """
    d = df[(df.posicion <= ECTO_FIN) & (df.n > 0)]
    uni = len(d)
    n_epi = d.posicion.isin(EPI).sum()
    var = d[d.maf >= umbral]
    K = len(var)
    k = int(var.posicion.isin(EPI).sum())
    if K == 0:
        return dict(universo=uni, epi_universo=int(n_epi), variables=0,
                    en_epitopo=0, pct=float("nan"), esperados=float("nan"),
                    pct_esperado=100 * n_epi / uni, p=float("nan"))
    return dict(universo=uni, epi_universo=int(n_epi), variables=K,
                en_epitopo=k, pct=100 * k / K, esperados=K * n_epi / uni,
                pct_esperado=100 * n_epi / uni,
                p=float(stats.hypergeom.sf(k - 1, uni, n_epi, K)))


def fmt_p(p):
    if p != p:
        return "n/d"
    if p < 1e-4:
        return "p < 1e-4"
    return "p = %.3g" % p


# ---------------------------------------------------------------- analisis
perfiles, stats_tabla, n_tips = {}, {}, {}
stats_hap, n_hap = {}, {}
for s in (1, 2, 3, 4):
    seqs = leer_tips(str(AA).format(s))
    n_tips[s] = len(seqs)
    perfiles[s] = perfil(seqs)
    stats_tabla[s] = enriquecimiento(perfiles[s], UMBRAL_MAF)

    # Control contra la expansion clonal: repetir el test sobre los haplotipos
    # UNICOS del ectodominio, uno por secuencia distinta. Las secuencias de un
    # mismo linaje muy muestreado no son observaciones independientes y pueden
    # fijar por si solas cual es el alelo mayoritario. En DENV1 el efecto es
    # grande: un solo haplotipo son 171 de 304 secuencias.
    unicos = list({q[:ECTO_FIN]: q for q in seqs}.values())
    n_hap[s] = len(unicos)
    stats_hap[s] = enriquecimiento(perfil(unicos), UMBRAL_MAF)

OUT_TSV.mkdir(exist_ok=True)
largo = []
for s, df in perfiles.items():
    d = df.copy()
    d.insert(0, "serotipo", "DENV%d" % s)
    d["dominio"] = d.posicion.map(dominio_de)
    d["epitopico"] = d.posicion.isin(EPI)
    largo.append(d)
pd.concat(largo).to_csv(OUT_TSV / "variabilidad_E_sitios.tsv",
                        sep="\t", index=False, float_format="%.6g")

tab = pd.DataFrame(stats_tabla).T
tab.index.name = "serotipo"
tab.insert(0, "n_secuencias", pd.Series(n_tips))
tab.insert(0, "conjunto", "todas")

tab_h = pd.DataFrame(stats_hap).T
tab_h.index.name = "serotipo"
tab_h.insert(0, "n_secuencias", pd.Series(n_hap))
tab_h.insert(0, "conjunto", "haplotipos_unicos")

tab_todo = pd.concat([tab, tab_h]).sort_index(kind="stable")
tab_todo.to_csv(OUT_TSV / "variabilidad_E_enriquecimiento.tsv",
                sep="\t", float_format="%.6g")
print(tab_todo.to_string())

# ------------------------------------------------- figura 1: pistas por sitio
plt.rcParams.update({"font.size": 9, "axes.edgecolor": TINTA_2,
                     "text.color": TINTA, "axes.labelcolor": TINTA,
                     "xtick.color": TINTA_2, "ytick.color": TINTA_2})

fig, axes = plt.subplots(5, 1, figsize=(13.5, 8.6), sharex=True,
                         gridspec_kw=dict(height_ratios=[1, 1, 1, 1, 0.3],
                                          hspace=0.28))

# tramos contiguos de sitios epitopicos, para dibujar bandas y no 170 rayas
tramos = []
for p in sorted(EPI):
    if tramos and p == tramos[-1][1] + 1:
        tramos[-1][1] = p
    else:
        tramos.append([p, p])

ymax = max(perfiles[s].entropia.max() for s in (1, 2, 3, 4))
for ax, s in zip(axes[:4], (1, 2, 3, 4)):
    df = perfiles[s]
    for a, b in tramos:
        ax.axvspan(a - 0.5, b + 0.5, color=BANDA_EPI, lw=0, zorder=0)
    # el ectodominio es lo que entra en el test; el tallo va recesivo, como
    # contexto, para que no se lea como parte del resultado
    ecto = df[df.posicion <= ECTO_FIN]
    tallo = df[df.posicion > ECTO_FIN]
    ax.vlines(tallo.posicion, 0, tallo.entropia.fillna(0), color=CONTEXTO,
              lw=0.9, zorder=2)
    ax.vlines(ecto.posicion, 0, ecto.entropia.fillna(0), color=ACENTO,
              lw=0.9, zorder=3)

    ax.set_xlim(0.5, E_LEN_STD + 0.5)
    ax.set_ylim(0, ymax * 1.28)
    ax.set_ylabel("Entropía\n(bits)", fontsize=8.5)
    ax.yaxis.grid(True, color=REJILLA, lw=0.7, zorder=1)
    ax.set_axisbelow(True)
    for lado in ("top", "right"):
        ax.spines[lado].set_visible(False)

    ax.text(0.004, 0.94, "DENV%d" % s, transform=ax.transAxes, va="top",
            fontsize=11, fontweight="bold", color=TINTA)
    ax.text(0.004, 0.70, "n = %d" % n_tips[s], transform=ax.transAxes,
            va="top", fontsize=8, color=TINTA_2)

    st = stats_tabla[s]
    ax.text(0.999, 0.94,
            "%d sitios variables (MAF ≥ 1%%) · %d en epítopo = %.0f%%  "
            "(esperado %.0f%%) · %s"
            % (st["variables"], st["en_epitopo"], st["pct"],
               st["pct_esperado"], fmt_p(st["p"])),
            transform=ax.transAxes, va="top", ha="right", fontsize=8.2,
            color=TINTA_2)

    # etiquetas directas selectivas: los 5 sitios de mayor entropia DENTRO del
    # ectodominio. Si se tomaran de toda la proteina saldrian posiciones del
    # tallo, que no entran en el test, y despistarian.
    top = ecto.dropna(subset=["entropia"]).nlargest(5, "entropia")
    for _, r in top.iterrows():
        ax.annotate("%d%s" % (r.posicion, "*" if r.posicion in EPI else ""),
                    (r.posicion, r.entropia), textcoords="offset points",
                    xytext=(0, 3), ha="center", fontsize=7, color=TINTA)

# ---- barra de arquitectura de dominios (con etiquetas visibles: la guia de
# visualizacion exige "relief" porque el amarillo de la convencion de Modis
# queda por debajo de 3:1 de contraste con el fondo)
ax = axes[4]
for d, a, b in DOMINIOS:
    ax.axvspan(a - 0.5, b + 0.5, color=COL_DOM[d], lw=0)
    if b - a > 28:
        ax.text((a + b) / 2, 0.5, NOMBRE_DOM[d] if b - a > 70 else d,
                ha="center", va="center", fontsize=7.5,
                color="white" if d != "II" else TINTA,
                fontweight="bold")
ax.set_yticks([])
ax.set_ylim(0, 1)
ax.set_xticks(list(range(50, E_LEN_STD + 1, 50)))
ax.set_xlabel("Posición en la proteína E (numeración DENV1/2/4)")
for lado in ("top", "right", "left"):
    ax.spines[lado].set_visible(False)

leyenda = [
    Line2D([0], [0], color=ACENTO, lw=2.2,
           label="Entropía de Shannon por sitio"),
    Line2D([0], [0], color=CONTEXTO, lw=2.2,
           label="Tallo y anclaje (contexto, fuera del test)"),
    Patch(facecolor=BANDA_EPI, edgecolor="none",
          label="Sitio epitópico de la distancia p-all-epitope (170 posiciones)"),
]
fig.legend(handles=leyenda, loc="upper left", bbox_to_anchor=(0.082, 0.979),
           frameon=False, fontsize=8.2, ncol=3, handlelength=1.6,
           columnspacing=1.8)

fig.suptitle("Variabilidad por sitio de la proteína E en las secuencias "
             "colombianas, por serotipo", x=0.082, ha="left", y=0.995,
             fontsize=12.5, fontweight="bold")
fig.text(0.082, 0.028,
         "* la posición es un sitio epitópico.  El test de enriquecimiento "
         "usa el ectodominio 1–394 (donde están definidos la estructura y los "
         "sitios epitópicos); el tallo y el anclaje se muestran como contexto.",
         fontsize=7.6, color=TINTA_2)
fig.subplots_adjust(left=0.082, right=0.995, top=0.928, bottom=0.085)

OUT_FIG.mkdir(exist_ok=True)
fig.savefig(OUT_FIG / "variabilidad_E_colombia.png", dpi=300)
print("Guardado:", OUT_FIG / "variabilidad_E_colombia.png")

# ------------------------------------------- figura 2: resumen del solapamiento
fig2, ax = plt.subplots(figsize=(7.4, 3.5))
sero = [1, 2, 3, 4]
obs = [stats_tabla[s]["pct"] for s in sero]
esp = stats_tabla[1]["pct_esperado"]

ax.axhline(esp, color=TINTA_2, lw=1.4, ls="--", zorder=2)
ax.text(4.46, esp, " esperado por azar\n %.0f %%" % esp, va="center",
        fontsize=8, color=TINTA_2)

ax.vlines(sero, esp, obs, color=ACENTO, lw=2, zorder=3)
ax.scatter(sero, obs, s=70, color=ACENTO, zorder=4)
for s, o in zip(sero, obs):
    st = stats_tabla[s]
    ax.annotate("%.0f %%\n%d/%d\n%s" % (o, st["en_epitopo"], st["variables"],
                                        fmt_p(st["p"])),
                (s, o), textcoords="offset points", xytext=(0, 12),
                ha="center", fontsize=8, color=TINTA)

ax.set_xticks(sero)
ax.set_xticklabels(["DENV%d" % s for s in sero])
ax.set_xlim(0.5, 5.1)
ax.set_ylim(0, 100)
ax.set_ylabel("Sitios variables que caen\nen un sitio epitópico (%)",
              fontsize=9)
ax.yaxis.grid(True, color=REJILLA, lw=0.7)
ax.set_axisbelow(True)
for lado in ("top", "right"):
    ax.spines[lado].set_visible(False)
ax.set_title("¿Se concentra la variación colombiana en los sitios "
             "epitópicos?", fontsize=11.5, fontweight="bold", loc="left")

fig2.tight_layout()
fig2.savefig(OUT_FIG / "variabilidad_E_enriquecimiento.png", dpi=300)
print("Guardado:", OUT_FIG / "variabilidad_E_enriquecimiento.png")
