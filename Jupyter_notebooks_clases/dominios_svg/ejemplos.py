"""
Integracion numerica sobre dominios definidos por archivos SVG.

Uso
---
    python ejemplos.py                    # corre todos los ejemplos cuyos SVG esten en svg/
    python ejemplos.py tesla chile        # solo algunos
    python ejemplos.py --listar svg/X.svg # inspeccionar las formas de un SVG

Para cada dominio:
  * lee el SVG y arma el dominio (lazos de Bezier, regla par-impar),
  * calcula el valor exacto de int f con el teorema de Green sobre las Bezier,
  * malla para varios h y aplica 4 reglas de cuadratura en triangulos,
  * separa el error de cuadratura (respecto del dominio poligonal Omega_h)
    del error geometrico (Omega_h vs Omega),
  * guarda figuras en figs/<nombre>_*.pdf y una tabla en figs/<nombre>_tabla.tex.
"""
import os
import sys
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import PathPatch
from matplotlib.path import Path

import svg_dominio as sd

AQUI = os.path.dirname(os.path.abspath(__file__))
SVG = os.path.join(AQUI, "svg")
FIGS = os.path.join(AQUI, "figs")


# funcion a integrar y una primitiva en x (para Green)
def f(x, y):
    return np.sin(3 * x) * np.cos(2 * y) + 1


def F(x, y):
    return -np.cos(3 * x) * np.cos(2 * y) / 3 + x


# -----------------------------------------------------------------------------
# Configuracion de cada ejemplo.  'seleccion' elige las formas del SVG que forman
# el dominio: recibe (indice, Forma) y devuelve True/False.  Usar --listar para ver
# las formas de un archivo y ajustar.
# -----------------------------------------------------------------------------
EJEMPLOS = {
    "tesla": dict(archivo="tesla_valvula.svg", seleccion=lambda i, fm: fm.id == "valvula",
                  hs=[0.04, 0.02, 0.01, 0.005], h_malla=0.02),
    "airfoils": dict(archivo="Airfoils.svg", seleccion=None,
                     hs=[0.04, 0.02, 0.01, 0.005], h_malla=0.02),
    "superficies": dict(archivo="Control_surfaces_on_airfoil.svg", seleccion=None,
                        hs=[0.04, 0.02, 0.01, 0.005], h_malla=0.02),
    "chile": dict(archivo="Chile_location_map.svg", seleccion=None, min_area_rel=1e-4,
                  hs=[0.02, 0.01, 0.005], h_malla=0.01, zoom=True),
    "motor": dict(archivo="engine.svg", seleccion=None,
                  hs=[0.08, 0.04, 0.02, 0.01], h_malla=0.04),
}


def _patch(dom, **kw):
    verts, codes = [], []
    for l, s, o in zip(dom.lazos, dom.signo, dom.orient):
        q = np.vstack([sd.bezier(c, np.linspace(0, 1, 24)[:-1]) for c in l])
        if s * o < 0:
            q = q[::-1]           # exteriores antihorarios, agujeros horarios
        verts.append(np.vstack([q, q[:1]]))
        codes += [Path.MOVETO] + [Path.LINETO] * (len(q) - 1) + [Path.CLOSEPOLY]
    return PathPatch(Path(np.vstack(verts), codes), **kw)


def figura_dominio(dom, nombre, controles=True):
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.add_patch(_patch(dom, fc="#cfe0f1", ec="none"))
    ncurvas = sum(len(l) for l in dom.lazos)
    for l in dom.lazos:
        for P in l:
            q = sd.bezier(P, np.linspace(0, 1, 30))
            ax.plot(q[:, 0], q[:, 1], color="#1f4e79", lw=1.0 if ncurvas < 400 else 0.4)
            if controles and ncurvas < 400:
                ax.plot(P[:, 0], P[:, 1], "--", color="#c0504d", lw=0.5)
                ax.plot(P[[1, 2], 0], P[[1, 2], 1], "o", color="#c0504d", ms=1.8)
                ax.plot(P[[0, 3], 0], P[[0, 3], 1], "s", color="k", ms=2.2)
    ax.set_aspect("equal")
    ax.autoscale_view()
    ax.set_title(f"{len(dom.lazos)} lazos, {ncurvas} curvas de Bézier cúbicas")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, f"{nombre}_dominio.pdf"))
    plt.close(fig)


def _zoom_auto(dom, lado):
    """Ventana cuadrada alrededor de la zona con mas lazos pequenos (islas/agujeros)."""
    areas = [abs(sd.green_lazo(l, lambda x, y: x)) for l in dom.lazos]
    if len(dom.lazos) > 1:
        orden = np.argsort(areas)[:-1]                      # todos menos el mas grande
        c = np.median([dom.lazos[i][0, 0] for i in orden], axis=0)
    else:
        P = dom.lazos[0].reshape(-1, 2)
        c = (P.min(axis=0) + P.max(axis=0)) / 2
    return (c[0] - lado / 2, c[0] + lado / 2, c[1] - lado / 2, c[1] + lado / 2)


def figura_malla(nodos, tri, pol, h, nombre, zoom=None):
    if zoom is None:
        fig, ax = plt.subplots(figsize=(7, 4))
        axs = [ax]
    else:
        fig, axs = plt.subplots(1, 2, figsize=(10, 5), gridspec_kw=dict(width_ratios=[1, 1.4]))
    for k, ax in enumerate(axs):
        ax.triplot(nodos[:, 0], nodos[:, 1], tri, lw=0.25 if k == len(axs) - 1 else 0.1, color="#1f4e79")
        for p in pol:
            pp = np.vstack([p, p[:1]])
            ax.plot(pp[:, 0], pp[:, 1], color="#c0504d", lw=0.6)
        ax.set_aspect("equal")
    if zoom is not None:
        x0, x1, y0, y1 = zoom
        axs[1].set_xlim(x0, x1)
        axs[1].set_ylim(y0, y1)
        axs[0].add_patch(matplotlib.patches.Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False,
                                                      ec="#e69f00", lw=1.2))
        axs[1].set_title("detalle")
    axs[0].set_title(f"$h={h}$: {len(tri)} triángulos, {len(nodos)} nodos")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, f"{nombre}_malla.pdf"))
    fig.savefig(os.path.join(FIGS, f"{nombre}_malla.png"), dpi=200)
    plt.close(fig)


def tasa(hs, v):
    v, hs = np.array(v), np.array(hs)
    ok = v > 1e-15
    return np.polyfit(np.log(hs[ok]), np.log(v[ok]), 1)[0] if ok.sum() >= 2 else np.nan


def estudiar(nombre, archivo, seleccion=None, hs=(0.04, 0.02, 0.01), h_malla=None,
             min_area_rel=0.0, zoom=False):
    t0 = time.time()
    dom = sd.Dominio.desde_svg(os.path.join(SVG, archivo), seleccion=seleccion,
                               min_area_rel=min_area_rel, nombre=nombre)
    I = dom.integral_exacta(F)
    print(f"\n=== {nombre} ({archivo}) ===")
    print(f"lazos: {len(dom.lazos)} (descartados por diminutos: {getattr(dom, 'descartados', 0)}), "
          f"curvas: {sum(len(l) for l in dom.lazos)}, agujeros: {int((dom.signo < 0).sum())}")
    print(f"área exacta = {dom.area:.10f}   integral exacta = {I:.10f}")
    figura_dominio(dom, nombre)

    ref = sd.regla_duffy(10)
    filas = []
    for h in hs:
        nodos, tri, pol = sd.mallar(dom, h)
        Ih = sd.integral_poligono(pol, dom.signo, F)
        exT = sd.integrar_por_triangulo(f, nodos, tri, ref)
        loc, glo = {}, {}
        for k, r in sd.REGLAS.items():
            E = exT - sd.integrar_por_triangulo(f, nodos, tri, r)
            loc[k], glo[k] = np.abs(E).sum(), abs(E.sum())
        filas.append(dict(h=h, nt=len(tri), geo=abs(Ih - I), loc=loc, glo=glo,
                          cuad_ref=abs(exT.sum() - Ih)))
        print(f"h={h:<6} triángulos={len(tri):7d}  geom={abs(Ih - I):.2e}  "
              + "  ".join(f"{k.split()[0]}={v:.1e}" for k, v in loc.items())
              + f"   (chequeo ref: {abs(exT.sum() - Ih):.1e})")
        if h == (h_malla or hs[0]):
            caja = zoom if isinstance(zoom, tuple) else (_zoom_auto(dom, 30 * h) if zoom else None)
            figura_malla(nodos, tri, pol, h, nombre, caja)

    t_loc = {k: tasa(hs, [r["loc"][k] for r in filas]) for k in sd.REGLAS}
    t_glo = {k: tasa(hs, [r["glo"][k] for r in filas]) for k in sd.REGLAS}
    t_geo = tasa(hs, [r["geo"] for r in filas])
    print("tasas Σ|E_T|:", {k.split()[0]: round(v, 2) for k, v in t_loc.items()},
          " geométrica:", round(t_geo, 2), f"  ({time.time() - t0:.1f} s)")

    # figura de convergencia
    fig, axs = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
    for k, m in zip(sd.REGLAS, "os^D"):
        axs[0].loglog(hs, [r["loc"][k] for r in filas], m + "-", label=f"{k} ({t_loc[k]:.1f})")
        axs[1].loglog(hs, [r["glo"][k] for r in filas], m + "-", label=f"{k} ({t_glo[k]:.1f})")
    axs[1].loglog(hs, [r["geo"] for r in filas], "k--", label=f"geométrico ({t_geo:.1f})")
    axs[0].set_title(r"suma de errores locales $\sum_T |E_T|$")
    axs[1].set_title(r"error global $|\sum_T E_T|$ y geométrico")
    for ax in axs:
        ax.set_xlabel("$h$")
        ax.grid(True, which="both", lw=0.3)
        ax.legend(fontsize=7, loc="lower right")
    fig.suptitle(nombre)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, f"{nombre}_convergencia.pdf"))
    plt.close(fig)

    with open(os.path.join(FIGS, f"{nombre}_tabla.tex"), "w") as fh:
        fh.write("\\begin{tabular}{rrccccc}\n\\toprule\n$h$ & triángulos & geométrico & vértices & "
                 "p. medios & 7 puntos & Duffy $n=3$\\\\\n\\midrule\n")
        for r in filas:
            fh.write(f"{r['h']} & {r['nt']} & {r['geo']:.1e} & "
                     + " & ".join(f"{v:.1e}" for v in r["loc"].values()) + "\\\\\n")
        fh.write("\\midrule\ntasa & & " + f"{t_geo:.2f} & "
                 + " & ".join(f"{v:.2f}" for v in t_loc.values()) + "\\\\\n\\bottomrule\n\\end{tabular}\n")
    return dom, filas


if __name__ == "__main__":
    os.makedirs(FIGS, exist_ok=True)
    args = sys.argv[1:]
    if args and args[0] == "--listar":
        for a in args[1:]:
            sd.listar_formas(a)
        sys.exit()
    for nombre, cfg in EJEMPLOS.items():
        if args and nombre not in args:
            continue
        if not os.path.exists(os.path.join(SVG, cfg["archivo"])):
            print(f"[{nombre}] falta svg/{cfg['archivo']}: se omite")
            continue
        estudiar(nombre, **cfg)
