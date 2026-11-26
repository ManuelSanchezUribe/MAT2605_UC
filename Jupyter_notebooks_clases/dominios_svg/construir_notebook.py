"""Construye y ejecuta cuadratura_svg.ipynb (sin depender de jupyter): ejecuta cada celda,
captura texto y figuras, y escribe el notebook con sus salidas."""
import base64
import contextlib
import io
import json
import os
import re
import sys
import traceback
import types

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

AQUI = os.path.dirname(os.path.abspath(__file__))
os.chdir(AQUI)

# ---------------------------------------------------------------------------
# IPython.display de reemplazo (solo para construir; en Jupyter/Colab se usa el real)
# ---------------------------------------------------------------------------
SALIDAS = []


class SVG:
    def __init__(self, data=None, filename=None):
        self.data = open(filename).read() if filename else data

    def _repr_svg_(self):
        return self.data


def display(*objs):
    for o in objs:
        if hasattr(o, "_repr_svg_"):
            SALIDAS.append({"output_type": "display_data", "metadata": {},
                            "data": {"image/svg+xml": o._repr_svg_(), "text/plain": "<SVG>"}})
        elif hasattr(o, "to_html"):
            SALIDAS.append({"output_type": "display_data", "metadata": {},
                            "data": {"text/html": o.to_html(), "text/plain": o.to_string()}})
        else:
            print(o)


mod = types.ModuleType("IPython.display")
mod.SVG, mod.display = SVG, display
_ip = types.ModuleType("IPython")
_ip.get_ipython = lambda: None
_ip.version_info = (9, 0)
sys.modules["IPython"] = _ip
sys.modules["IPython.display"] = mod

# ---------------------------------------------------------------------------
# Contenido
# ---------------------------------------------------------------------------
lib = open("svg_dominio.py").read()
cab = [m.start() for m in re.finditer(r"^# =+\n# \S", lib, flags=re.M)]
tramos = [lib[a:b] for a, b in zip(cab, cab[1:] + [len(lib)])]
imports_lib = lib[:cab[0]].split('"""', 2)[2].strip()
tesla_src = open("generar_tesla.py").read()
tesla_funcs = tesla_src[tesla_src.index("L, N = 18.0"):tesla_src.index("def main")]

C = []   # (tipo, fuente)


def md(s):
    C.append(("markdown", s.strip("\n")))


def code(s):
    C.append(("code", s.strip("\n")))


md(r"""
# Cuadratura en triángulos sobre dominios definidos por archivos SVG

En este notebook tomamos figuras de ingeniería en formato SVG y calculamos integrales sobre ellas:

1. leemos el SVG y extraemos las curvas de Bézier que forman la frontera,
2. construimos el dominio (contorno exterior, agujeros e islas),
3. lo triangulamos,
4. integramos una función con las reglas de cuadratura vistas en clase (vértices, puntos medios,
   7 puntos y Duffy–Gauss), y
5. comparamos con el **valor exacto**, que calculamos con el teorema de Green sobre las curvas de Bézier.

**Figuras**

| # | Figura | Archivo | Licencia |
|---|---|---|---|
| 1 | Válvula de Tesla (esquemática, generada aquí) | `tesla_valvula.svg` | propia |
| 2 | Perfiles aerodinámicos de la NASA | `Airfoils.svg` | dominio público |
| 3 | Perfil con superficies de control | `Control_surfaces_on_airfoil.svg` | CC BY-SA 3.0 |
| 4 | Mapa de Chile | `Chile_location_map.svg` | GFDL / CC BY-SA |
| 5 | Ícono de motor (Tabler, *filled*) | `engine.svg` | MIT |

Los archivos 2–5 se descargan de Wikimedia Commons (enlace *Original file*) y de Tabler Icons;
la sección 6 explica cómo subirlos. Si falta alguno, su sección simplemente se omite.

Solo se usan `numpy`, `scipy`, `matplotlib` y `pandas`.
""")

md("## 0. Preparación")
code(imports_lib + """
import os
import time
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import PathPatch, Rectangle
from IPython.display import SVG, display

plt.rcParams.update({"figure.dpi": 110, "font.size": 9})
CARPETA = "svg"
os.makedirs(CARPETA, exist_ok=True)""")

md(r"""
## 1. Lector de SVG

Un SVG describe cada forma con una **trayectoria** (`<path d="...">`), que es una secuencia de comandos:

| Comando | Significado | Conversión a Bézier cúbica |
|---|---|---|
| `M x y` | mover (inicia una subtrayectoria) | — |
| `L x y`, `H x`, `V y` | segmento recto | exacta: controles en 1/3 y 2/3 |
| `C x1 y1 x2 y2 x y` | Bézier cúbica | es ella misma |
| `S x2 y2 x y` | cúbica suave (refleja el control anterior) | exacta |
| `Q x1 y1 x y`, `T x y` | Bézier cuadrática | exacta (elevación de grado) |
| `A rx ry φ fa fs x y` | arco de elipse | aproximada con tramos de ≤ 45° (error relativo ≈ 5·10⁻⁶) |
| `Z` | cerrar | segmento recto al inicio |

Las minúsculas son coordenadas **relativas**. Además, cada grupo `<g>` puede tener un atributo `transform`
(`matrix`, `translate`, `scale`, `rotate`, …) que se compone con el de sus padres; como las transformaciones
son afines, basta aplicarlas a los puntos de control. Se ignoran `<text>`, `<defs>`, marcadores, etc.

Una Bézier cúbica con puntos de control $P_0,\dots,P_3$ es
$$B(s)=(1-s)^3P_0+3(1-s)^2sP_1+3(1-s)s^2P_2+s^3P_3,\qquad s\in[0,1].$$
""")
code(tramos[0])

md(r"""
### Utilidades de Bézier y teorema de Green

Si $\partial_x F = f$, el teorema de Green da
$$\int_\Omega f\,dA=\oint_{\partial\Omega}F\,dy=\sum_{\text{curvas}}\pm\int_0^1 F(B(s))\,B_y'(s)\,ds .$$
Como $B$ es un polinomio y $F$ es suave, Gauss–Legendre de 24 puntos por curva da el valor **exacto**
a precisión de máquina. Con $F=x$ se obtiene el área.
""")
code(tramos[1])

md(r"""
## 2. Dominio

Un dominio es un conjunto de lazos cerrados con la **regla par-impar**: un punto está en el dominio si
está dentro de un número impar de lazos. Así se representan agujeros (las islas de la válvula de Tesla,
el interior de un ícono) y piezas separadas (las islas de un mapa). Cada lazo recibe un signo según
cuántos otros lazos lo contienen. Las coordenadas se normalizan para que el lado más largo mida 2.
""")
code(tramos[2])

md(r"""
## 3. Mallador

1. Cada lazo se muestrea con espaciado $\approx h/2$ en longitud de arco, conservando las **esquinas**
   (cambios de tangente de más de 25°). Esto define un dominio poligonal $\Omega_h$.
2. Se agrega una red triangular interior de paso $h$ (con una perturbación aleatoria de $0.3h$).
3. Triangulación de Delaunay de todos los puntos (`scipy.spatial.Delaunay`).
4. **Recuperación de frontera:** si un lado de $\Omega_h$ no es arista de la triangulación, se inserta su
   punto medio y se repite.
5. Se descartan los triángulos con baricentro fuera de $\Omega_h$ y se verifica que el área de la malla
   coincida con la de $\Omega_h$.
""")
code(tramos[3])

md(r"""
## 4. Reglas de cuadratura en triángulos

Todas se definen en el triángulo de referencia $\hat T$ (pesos que suman $1/2$) y se llevan a cada
triángulo $T$ con el mapa afín $F(\hat x)=a_1+B\hat x$, multiplicando los pesos por $|\det B|=2|T|$:

| Regla | Puntos | Exacta en | Error local |
|---|---|---|---|
| vértices | 3 | $\mathbb P_1$ | $O(|T|h^2)$ |
| puntos medios | 3 | $\mathbb P_2$ | $O(|T|h^3)$ |
| vértices + medios + baricentro | 7 | $\mathbb P_3$ | $O(|T|h^4)$ |
| Duffy–Gauss, $n=3$ | 9 | $\mathbb P_4$ | $O(|T|h^5)$ |

La regla de Duffy usa $D(t_1,t_2)=(t_1(1-t_2),\,t_2)$, que colapsa el lado $t_2=1$ en el vértice $(0,1)$.
""")
code(tramos[4])

md(r"""
## 5. Función a integrar y herramientas de estudio

Integramos $f(x,y)=\sin(3x)\cos(2y)+1$, con primitiva en $x$: $F(x,y)=-\tfrac13\cos(3x)\cos(2y)+x$.

Para cada $h$ separamos dos errores:
$$Q_h(f)-\int_\Omega f=\underbrace{\Big(Q_h(f)-\int_{\Omega_h}f\Big)}_{\text{cuadratura}}+\underbrace{\Big(\int_{\Omega_h}f-\int_\Omega f\Big)}_{\text{geométrico}} .$$
Las cotas de clase son **por elemento**, así que lo que predicen es la tasa de $\sum_T|E_T(f)|$
(2, 3, 4 y 5). $E_T$ se mide comparando con Duffy–Gauss de $n=10$ en cada triángulo.
""")
code(r'''
def f(x, y):
    return np.sin(3 * x) * np.cos(2 * y) + 1


def F(x, y):
    return -np.cos(3 * x) * np.cos(2 * y) / 3 + x


def _patch(dom, **kw):
    verts, codes = [], []
    for l, s, o in zip(dom.lazos, dom.signo, dom.orient):
        q = np.vstack([bezier(c, np.linspace(0, 1, 24)[:-1]) for c in l])
        if s * o < 0:
            q = q[::-1]
        verts.append(np.vstack([q, q[:1]]))
        codes += [Path.MOVETO] + [Path.LINETO] * (len(q) - 1) + [Path.CLOSEPOLY]
    return PathPatch(Path(np.vstack(verts), codes), **kw)


def dibujar_dominio(dom, controles=True, ax=None):
    if ax is None:
        _, ax = plt.subplots(figsize=(7, 3.6))
    ax.add_patch(_patch(dom, fc="#cfe0f1", ec="none"))
    nc = sum(len(l) for l in dom.lazos)
    for l in dom.lazos:
        for P in l:
            q = bezier(P, np.linspace(0, 1, 30))
            ax.plot(q[:, 0], q[:, 1], color="#1f4e79", lw=1.0 if nc < 400 else 0.4)
            if controles and nc < 400:
                ax.plot(P[:, 0], P[:, 1], "--", color="#c0504d", lw=0.5)
                ax.plot(P[[1, 2], 0], P[[1, 2], 1], "o", color="#c0504d", ms=1.8)
                ax.plot(P[[0, 3], 0], P[[0, 3], 1], "s", color="k", ms=2.2)
    ax.set_aspect("equal")
    ax.autoscale_view()
    ax.set_title(f"{dom.nombre}: {len(dom.lazos)} lazos, {nc} curvas de Bézier, "
                 f"{int((dom.signo < 0).sum())} agujeros")
    plt.show()


def dibujar_malla(nodos, tri, pol, titulo="", zoom=None):
    if zoom is None:
        fig, ax = plt.subplots(figsize=(7, 3.6))
        axs = [ax]
    else:
        fig, axs = plt.subplots(1, 2, figsize=(9, 4.5), gridspec_kw=dict(width_ratios=[1, 1.4]))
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
        axs[0].add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False, ec="#e69f00", lw=1.2))
        axs[1].set_title("detalle")
    axs[0].set_title(titulo or f"{len(tri)} triángulos, {len(nodos)} nodos")
    plt.show()


def zoom_auto(dom, lado):
    """Ventana alrededor de la zona con mas lazos pequenos (islas o agujeros)."""
    if len(dom.lazos) > 1:
        areas = [abs(green_lazo(l, lambda x, y: x)) for l in dom.lazos]
        c = np.median([dom.lazos[i][0, 0] for i in np.argsort(areas)[:-1]], axis=0)
    else:
        P = dom.lazos[0].reshape(-1, 2)
        c = (P.min(axis=0) + P.max(axis=0)) / 2
    return (c[0] - lado / 2, c[0] + lado / 2, c[1] - lado / 2, c[1] + lado / 2)


def _tasa(hs, v):
    v, hs = np.array(v, float), np.array(hs, float)
    ok = v > 1e-15
    return np.polyfit(np.log(hs[ok]), np.log(v[ok]), 1)[0] if ok.sum() >= 2 else np.nan


def estudio_convergencia(dom, hs):
    """Tabla de errores y figura de convergencia para una lista de h."""
    I = dom.integral_exacta(F)
    ref = regla_duffy(10)
    filas = []
    for h in hs:
        t0 = time.time()
        nodos, tri, pol = mallar(dom, h)
        Ih = integral_poligono(pol, dom.signo, F)
        exT = integrar_por_triangulo(f, nodos, tri, ref)
        fila = {"h": h, "triángulos": len(tri), "geométrico": abs(Ih - I)}
        glob = {}
        for k, r in REGLAS.items():
            E = exT - integrar_por_triangulo(f, nodos, tri, r)
            fila[k.split(" (")[0]] = np.abs(E).sum()
            glob[k.split(" (")[0]] = abs(E.sum())
        fila["_glob"], fila["s"] = glob, round(time.time() - t0, 2)
        filas.append(fila)
    tabla = pd.DataFrame(filas).set_index("h")
    reglas = [k.split(" (")[0] for k in REGLAS]
    tasas = {c: _tasa(hs, tabla[c]) for c in ["geométrico"] + reglas}

    fig, axs = plt.subplots(1, 2, figsize=(9, 3.6), sharey=True)
    for c, m in zip(reglas, "os^D"):
        axs[0].loglog(hs, tabla[c], m + "-", label=f"{c} (tasa {tasas[c]:.1f})")
        axs[1].loglog(hs, [g[c] for g in tabla["_glob"]], m + "-", label=c)
    axs[1].loglog(hs, tabla["geométrico"], "k--", label=f"geométrico (tasa {tasas['geométrico']:.1f})")
    axs[0].set_title(r"suma de errores locales $\sum_T|E_T(f)|$")
    axs[1].set_title(r"error global $|\sum_T E_T(f)|$ y geométrico")
    for ax in axs:
        ax.set_xlabel("$h$")
        ax.grid(True, which="both", lw=0.3)
        ax.legend(fontsize=7, loc="lower right")
    fig.suptitle(dom.nombre)
    plt.show()
    tabla = tabla.drop(columns="_glob")
    tabla.loc["tasa"] = [np.nan] + [tasas.get(c, np.nan) for c in tabla.columns[1:]]
    with pd.option_context("display.float_format", "{:.2e}".format):
        display(tabla)
    return tabla, tasas


def existe(nombre):
    ok = os.path.exists(os.path.join(CARPETA, nombre))
    if not ok:
        print(f"Falta {CARPETA}/{nombre}: súbelo (sección 6) para correr esta sección.")
    return ok


RESUMEN = {}
''')

md(r"""
## 6. Archivos SVG

Descarga los archivos y déjalos en la carpeta `svg/` (en Colab, ejecuta la celda siguiente para subirlos):

* `Airfoils.svg` — Wikimedia Commons, *File:Airfoils.svg* → *Original file*
* `Control_surfaces_on_airfoil.svg` — Wikimedia Commons, *File:Control surfaces on airfoil.svg*
* `Chile_location_map.svg` — Wikimedia Commons, *File:Chile location map.svg*
* `engine.svg` — Tabler Icons, ícono *engine*, versión **filled**

La válvula de Tesla se genera en la sección 7.
""")
code(r'''
try:
    from google.colab import files       # solo en Colab
    for nombre, datos in files.upload().items():
        open(os.path.join(CARPETA, nombre), "wb").write(datos)
except ImportError:
    pass

for a in ["tesla_valvula.svg", "Airfoils.svg", "Control_surfaces_on_airfoil.svg",
          "Chile_location_map.svg", "engine.svg"]:
    print(f"{a:<36} {'OK' if os.path.exists(os.path.join(CARPETA, a)) else 'falta'}")
''')

# ----------------------------- Tesla -----------------------------
md(r"""
## 7. Válvula de Tesla

El *conducto valvular* de Tesla (patente US 1,329,559, 1920) es una válvula sin partes móviles:
en el sentido directo el fluido sigue el canal, en el inverso entra a los lazos laterales y es devuelto
contra la corriente. Construimos una geometría esquemática con un canal de ancho 1 y largo 18, 4 lazos
alternados y una isla en forma de gota dentro de cada lazo. Todo con Bézier cúbicas.
""")
code(tesla_funcs + r'''
d = contorno() + " " + " ".join(isla(cx, s) for cx, s in zip(CX, SIG))
W, H = ESC * L + 40, 2 * Y0
open(os.path.join(CARPETA, "tesla_valvula.svg"), "w").write(
    f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W:.0f} {H:.0f}">'
    f'<path id="valvula" fill="#5b8fc7" fill-rule="evenodd" d="{d}"/>'
    f'<text x="20" y="20" font-size="14">sentido directo &#8594;</text></svg>')
display(SVG(filename=os.path.join(CARPETA, "tesla_valvula.svg")))
''')
md("El archivo tiene una sola trayectoria (y un texto, que se ignora). La inspeccionamos y armamos el dominio:")
code(r'''
formas = listar_formas(os.path.join(CARPETA, "tesla_valvula.svg"))
tesla = Dominio.desde_svg(os.path.join(CARPETA, "tesla_valvula.svg"), nombre="Válvula de Tesla")
print(f"área = {tesla.area:.10f}    ∫f exacta (Green) = {tesla.integral_exacta(F):.10f}")
dibujar_dominio(tesla)
''')
md(r"""
### Cómo integrar, paso a paso

Mallamos con $h=0.02$ y aplicamos la **regla de puntos medios** escrita explícitamente:
para cada triángulo con vértices $a_1,a_2,a_3$,
$$Q_T(f)=\frac{|T|}{3}\big(f(m_{12})+f(m_{23})+f(m_{13})\big).$$
""")
code(r'''
nodos, tri, pol = mallar(tesla, 0.02)
dibujar_malla(nodos, tri, pol, f"Válvula de Tesla, h = 0.02: {len(tri)} triángulos")

a1, a2, a3 = nodos[tri[:, 0]], nodos[tri[:, 1]], nodos[tri[:, 2]]      # (nT, 2) cada uno
areaT = 0.5 * np.abs((a2[:, 0] - a1[:, 0]) * (a3[:, 1] - a1[:, 1])
                     - (a2[:, 1] - a1[:, 1]) * (a3[:, 0] - a1[:, 0]))
m12, m23, m13 = (a1 + a2) / 2, (a2 + a3) / 2, (a1 + a3) / 2
Q_medios = np.sum(areaT / 3 * (f(*m12.T) + f(*m23.T) + f(*m13.T)))

I_exacta = tesla.integral_exacta(F)
I_poligono = integral_poligono(pol, tesla.signo, F)
print(f"Q (puntos medios)        = {Q_medios:.12f}")
print(f"∫ sobre Ω_h (poligonal)  = {I_poligono:.12f}   error de cuadratura = {abs(Q_medios - I_poligono):.2e}")
print(f"∫ sobre Ω   (exacta)     = {I_exacta:.12f}   error total         = {abs(Q_medios - I_exacta):.2e}")
''')
md("Lo mismo para las cuatro reglas, usando la función general `integrar_por_triangulo` (mapa afín + regla de referencia):")
code(r'''
filas = []
for nombre_regla, regla in REGLAS.items():
    Q = integrar_por_triangulo(f, nodos, tri, regla).sum()
    filas.append({"regla": nombre_regla, "evaluaciones de f": len(regla[1]) * len(tri),
                  "Q": Q, "error cuadratura |Q - ∫Ω_h|": abs(Q - I_poligono),
                  "error total |Q - ∫Ω|": abs(Q - I_exacta)})
display(pd.DataFrame(filas).set_index("regla"))
''')
md(r"""
Con $h=0.02$ el error total queda dominado por el **error geométrico** $\approx 4\cdot10^{-5}$ (la frontera curva se
aproxima por segmentos), así que las reglas de orden alto no ganan nada si no se mejora también la geometría.
El estudio de convergencia lo muestra:
""")
code(r'''
tabla, tasas = estudio_convergencia(tesla, [0.04, 0.02, 0.01, 0.005])
RESUMEN["Válvula de Tesla"] = tasas
''')

# ----------------------------- reales -----------------------------
SECCIONES = [
    ("8. Perfiles aerodinámicos de la NASA", "Airfoils.svg", "airfoils", "Perfiles NASA",
     "El archivo compara un perfil convencional con uno supercrítico e incluye texto. Cada perfil es una "
     "forma rellena; si aparecen otras formas (líneas de flujo, flechas), ajústelas con `SELECCION`.",
     "None", "0.0", "[0.04, 0.02, 0.01, 0.005]", "False"),
    ("9. Perfil con superficies de control", "Control_surfaces_on_airfoil.svg", "superficies",
     "Superficies de control",
     "Perfil de varios elementos (slat, cuerpo principal, flap, alerón) separados por ranuras estrechas: un "
     "dominio multiconexo. El diagrama trae números y flechas; nos quedamos con las formas rellenas.",
     "None", "0.0", "[0.02, 0.01, 0.005]", "True"),
    ("10. Mapa de Chile", "Chile_location_map.svg", "chile", "Chile",
     "Mapa de ubicación: además de Chile trae los países vecinos y el océano. Use la lista de formas para "
     "elegir la de Chile (por `id` o por color de relleno). `MIN_AREA_REL` descarta islas diminutas "
     "respecto de la mayor.",
     "None", "1e-4", "[0.02, 0.01, 0.005]", "True"),
    ("11. Ícono de motor (Tabler Icons, filled)", "engine.svg", "motor", "Ícono motor",
     "Los íconos Tabler son de 24×24 y traen una primera trayectoria invisible (`fill=\"none\"`, la caja), "
     "que se descarta sola por no tener relleno.",
     "None", "0.0", "[0.08, 0.04, 0.02, 0.01]", "False"),
]
for titulo, archivo, var, nombre, texto, sel, mar, hs, zoom in SECCIONES:
    md(f"## {titulo}\n\n{texto}")
    code(f'''
ARCHIVO = "{archivo}"
if existe(ARCHIVO):
    display(SVG(filename=os.path.join(CARPETA, ARCHIVO)))
    formas_{var} = listar_formas(os.path.join(CARPETA, ARCHIVO))
''')
    code(f'''
# Elegir las formas del dominio: None = todas las rellenas; o una función (i, forma) -> bool, p.ej.
#   SELECCION = lambda i, fm: fm.id == "chile"      o      lambda i, fm: i in (3, 4)
SELECCION = {sel}
MIN_AREA_REL = {mar}
if existe(ARCHIVO):
    {var} = Dominio.desde_svg(os.path.join(CARPETA, ARCHIVO), seleccion=SELECCION,
                         min_area_rel=MIN_AREA_REL, nombre="{nombre}")
    print(f"área = {{{var}.area:.8f}}    ∫f exacta = {{{var}.integral_exacta(F):.10f}}")
    dibujar_dominio({var})
''')
    code(f'''
if existe(ARCHIVO):
    h0 = {hs}[1]
    try:
        nodos, tri, pol = mallar({var}, h0)
        dibujar_malla(nodos, tri, pol, f"{nombre}, h = {{h0}}: {{len(tri)}} triángulos",
                      zoom=zoom_auto({var}, 30 * h0) if {zoom} else None)
        tabla, tasas = estudio_convergencia({var}, {hs})
        RESUMEN["{nombre}"] = tasas
    except RuntimeError as e:
        print("No se pudo mallar:", e, "-> pruebe valores de h menores o revise la selección de formas.")
''')

md("## 12. Resumen de tasas observadas\n\nTasa de $\\sum_T|E_T|$ para cada regla (teoría: 2, 3, 4, 5) y del error geométrico.")
code(r'''
with pd.option_context("display.float_format", "{:.2f}".format):
    display(pd.DataFrame(RESUMEN).T)
''')
md(r"""
**Conclusiones**

* En todos los dominios la suma de los errores locales converge con el orden que predicen las cotas de clase:
  $h^{k+1}$ para una regla exacta en $\mathbb P_k$.
* El error global converge incluso más rápido, porque los errores locales se cancelan parcialmente.
* El error geométrico es $O(h^2)$ y domina rápidamente: para aprovechar reglas de alto orden en dominios
  curvos hay que representar también la geometría con alto orden (elementos isoparamétricos o curvos).
""")


# ---------------------------------------------------------------------------
# Ejecucion y escritura
# ---------------------------------------------------------------------------
def png_de_figuras():
    outs = []
    for n in plt.get_fignums():
        buf = io.BytesIO()
        plt.figure(n).savefig(buf, format="png", bbox_inches="tight")
        outs.append({"output_type": "display_data", "metadata": {},
                     "data": {"image/png": base64.b64encode(buf.getvalue()).decode(),
                              "text/plain": "<Figure>"}})
    plt.close("all")
    return outs


ns = {"__name__": "__main__"}
celdas, n_exec = [], 0
for tipo, src in C:
    lineas = [l + "\n" for l in src.split("\n")]
    lineas[-1] = lineas[-1].rstrip("\n")
    if tipo == "markdown":
        celdas.append({"cell_type": "markdown", "metadata": {}, "source": lineas})
        continue
    n_exec += 1
    SALIDAS.clear()
    buf = io.StringIO()
    plt.show = lambda *a, **k: SALIDAS.extend(png_de_figuras())
    try:
        with contextlib.redirect_stdout(buf):
            exec(compile(src, f"<celda {n_exec}>", "exec"), ns)
    except Exception:
        print(buf.getvalue())
        traceback.print_exc()
        sys.exit(f"error en la celda {n_exec}")
    SALIDAS.extend(png_de_figuras())
    outs = []
    if buf.getvalue():
        outs.append({"output_type": "stream", "name": "stdout",
                     "text": [l + "\n" for l in buf.getvalue().rstrip("\n").split("\n")]})
    outs += SALIDAS
    celdas.append({"cell_type": "code", "metadata": {}, "execution_count": n_exec,
                   "source": lineas, "outputs": list(outs)})
    print(f"celda {n_exec} ok" + (f": {buf.getvalue().strip().splitlines()[-1][:90]}" if buf.getvalue().strip() else ""))

nb = {"cells": celdas, "nbformat": 4, "nbformat_minor": 5,
      "metadata": {"kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
                   "language_info": {"name": "python"}}}
json.dump(nb, open("cuadratura_svg.ipynb", "w"), ensure_ascii=False, indent=1)
print("escrito cuadratura_svg.ipynb")
