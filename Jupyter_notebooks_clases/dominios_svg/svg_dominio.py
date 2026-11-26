"""
svg_dominio.py -- de un archivo SVG a una integral numerica sobre el dominio que dibuja.

Contenido
---------
1. Lector de SVG
   - elementos: path, polygon, polyline, rect, circle, ellipse (dentro de grupos <g>)
   - comandos de trayectoria: M L H V C S Q T A Z, absolutos y relativos
   - atributo transform (matrix, translate, scale, rotate, skewX, skewY), heredado de los grupos
   - todo se convierte a curvas de Bezier cubicas (las lineas, cuadraticas y arcos son exactos
     o, para arcos, aproximados con tramos de <= 45 grados: error relativo ~5e-6)
   - se ignoran <text>, <defs>, <clipPath>, <marker>, <symbol>, <mask>, <pattern>, <style>
2. Dominio: lazos cerrados + regla par-impar (cada lazo suma o resta segun su profundidad)
3. Mallador: muestreo de la frontera por longitud de arco (respetando esquinas),
   red triangular interior, Delaunay (scipy), recuperacion de aristas de frontera.
4. Reglas de cuadratura en triangulos y valor exacto por el teorema de Green.

Solo usa numpy, scipy y matplotlib.
"""
import math
import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field

import numpy as np
from matplotlib.path import Path
from scipy.spatial import Delaunay, cKDTree

# =============================================================================
# 1. Lector de SVG
# =============================================================================
_NUM = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
_SEP = re.compile(r"[\s,]*")
_NPARAM = dict(M=2, L=2, H=1, V=1, C=6, S=4, Q=4, T=2, A=7, Z=0)
_IGNORAR = {"text", "defs", "clipPath", "marker", "symbol", "mask", "pattern",
            "style", "title", "desc", "metadata", "linearGradient", "radialGradient",
            "filter", "image", "foreignObject", "namedview"}


def _tokens_path(d):
    """Divide el atributo d en (comando, [parametros]) respetando las banderas
    compactas de los arcos (p.ej. 'a1 1 0 011 1')."""
    i, n, out = 0, len(d), []
    cmd = None
    while i < n:
        i = _SEP.match(d, i).end()
        if i >= n:
            break
        c = d[i]
        if c.isalpha():
            cmd = c
            i += 1
            if cmd in "Zz":
                out.append((cmd, []))
            continue
        if cmd is None:
            raise ValueError("trayectoria sin comando inicial")
        k = _NPARAM[cmd.upper()]
        params = []
        for j in range(k):
            i = _SEP.match(d, i).end()
            if cmd in "Aa" and j in (3, 4):           # banderas: un solo caracter 0/1
                params.append(float(d[i]))
                i += 1
                continue
            m = _NUM.match(d, i)
            if not m:
                raise ValueError(f"numero esperado en posicion {i}: {d[i:i + 20]!r}")
            params.append(float(m.group()))
            i = m.end()
        out.append((cmd, params))
        if cmd == "M":       # pares implicitos tras M son L
            cmd = "L"
        elif cmd == "m":
            cmd = "l"
    return out


def _linea(p, q):
    return np.array([p, p + (q - p) / 3, p + 2 * (q - p) / 3, q])


def _arco_a_cubicas(p0, rx, ry, phi, fa, fs, p1):
    """Implementacion de la conversion endpoint -> centro (SVG 1.1, F.6.5)."""
    if rx == 0 or ry == 0 or np.allclose(p0, p1):
        return [_linea(p0, p1)]
    rx, ry = abs(rx), abs(ry)
    c, s = math.cos(math.radians(phi)), math.sin(math.radians(phi))
    dx, dy = (p0 - p1) / 2
    x1 = c * dx + s * dy
    y1 = -s * dx + c * dy
    lam = x1 ** 2 / rx ** 2 + y1 ** 2 / ry ** 2
    if lam > 1:
        rx, ry = rx * math.sqrt(lam), ry * math.sqrt(lam)
    num = rx ** 2 * ry ** 2 - rx ** 2 * y1 ** 2 - ry ** 2 * x1 ** 2
    den = rx ** 2 * y1 ** 2 + ry ** 2 * x1 ** 2
    coef = math.sqrt(max(0.0, num / den))
    if fa == fs:
        coef = -coef
    cx1, cy1 = coef * rx * y1 / ry, -coef * ry * x1 / rx
    cx = c * cx1 - s * cy1 + (p0[0] + p1[0]) / 2
    cy = s * cx1 + c * cy1 + (p0[1] + p1[1]) / 2

    def ang(u, v):
        a = math.atan2(u[0] * v[1] - u[1] * v[0], u[0] * v[0] + u[1] * v[1])
        return a
    u = ((x1 - cx1) / rx, (y1 - cy1) / ry)
    v = ((-x1 - cx1) / rx, (-y1 - cy1) / ry)
    t0 = ang((1, 0), u)
    dt = ang(u, v)
    if not fs and dt > 0:
        dt -= 2 * math.pi
    elif fs and dt < 0:
        dt += 2 * math.pi
    nseg = max(1, int(math.ceil(abs(dt) / (math.pi / 4) - 1e-9)))   # tramos de <= 45 grados
    h = dt / nseg
    k = 4 / 3 * math.tan(h / 4)
    R = np.array([[c, -s], [s, c]])
    curvas, prev = [], p0
    for i in range(nseg):
        a0, a1 = t0 + i * h, t0 + (i + 1) * h
        e0 = np.array([math.cos(a0), math.sin(a0)])
        e1 = np.array([math.cos(a1), math.sin(a1)])
        d0 = np.array([-math.sin(a0), math.cos(a0)])
        d1 = np.array([-math.sin(a1), math.cos(a1)])
        loc = [e0, e0 + k * d0, e1 - k * d1, e1]
        pts = [R @ (np.array([rx, ry]) * q) + np.array([cx, cy]) for q in loc]
        pts[0] = prev
        if i == nseg - 1:
            pts[3] = p1
        curvas.append(np.array(pts))
        prev = pts[3]
    return curvas


def path_a_subtrayectorias(d):
    """Devuelve una lista de subtrayectorias; cada una es (curvas (n,4,2), cerrada)."""
    subs, curvas = [], []
    actual = np.zeros(2)
    inicio = np.zeros(2)
    ultimo_ctrl, ultimo_cmd = None, None
    cerrada = False

    def cerrar_sub():
        nonlocal curvas, cerrada
        if curvas:
            subs.append((np.array(curvas), cerrada))
        curvas, cerrada = [], False

    for cmd, p in _tokens_path(d):
        C = cmd.upper()
        rel = cmd.islower() and C != "Z"
        base = actual if rel else np.zeros(2)
        if C == "M":
            cerrar_sub()
            actual = base + p[:2]
            inicio = actual.copy()
        elif C == "L":
            q = base + p[:2]
            curvas.append(_linea(actual, q))
            actual = q
        elif C == "H":
            q = np.array([p[0] + (actual[0] if rel else 0), actual[1]])
            curvas.append(_linea(actual, q))
            actual = q
        elif C == "V":
            q = np.array([actual[0], p[0] + (actual[1] if rel else 0)])
            curvas.append(_linea(actual, q))
            actual = q
        elif C == "C":
            c1, c2, q = base + p[0:2], base + p[2:4], base + p[4:6]
            curvas.append(np.array([actual, c1, c2, q]))
            ultimo_ctrl, actual = c2, q
        elif C == "S":
            c1 = 2 * actual - ultimo_ctrl if ultimo_cmd in "CS" else actual
            c2, q = base + p[0:2], base + p[2:4]
            curvas.append(np.array([actual, c1, c2, q]))
            ultimo_ctrl, actual = c2, q
        elif C in "QT":
            if C == "Q":
                qc, q = base + p[0:2], base + p[2:4]
            else:
                qc = 2 * actual - ultimo_ctrl if ultimo_cmd in "QT" else actual
                q = base + p[0:2]
            curvas.append(np.array([actual, actual + 2 / 3 * (qc - actual),
                                    q + 2 / 3 * (qc - q), q]))
            ultimo_ctrl, actual = qc, q
        elif C == "A":
            q = base + p[5:7]
            curvas.extend(_arco_a_cubicas(actual, p[0], p[1], p[2], p[3], p[4], q))
            actual = q
        elif C == "Z":
            if not np.allclose(actual, inicio):
                curvas.append(_linea(actual, inicio))
            actual = inicio.copy()
            cerrada = True
            cerrar_sub()
        if C not in "CSQT":
            ultimo_ctrl = None
        ultimo_cmd = C
    cerrar_sub()
    return subs


def _parse_transform(t):
    M = np.eye(3)
    for nombre, args in re.findall(r"(\w+)\s*\(([^)]*)\)", t or ""):
        a = [float(x) for x in _NUM.findall(args)]
        if nombre == "matrix":
            T = np.array([[a[0], a[2], a[4]], [a[1], a[3], a[5]], [0, 0, 1]])
        elif nombre == "translate":
            T = np.array([[1, 0, a[0]], [0, 1, a[1] if len(a) > 1 else 0], [0, 0, 1]])
        elif nombre == "scale":
            sy = a[1] if len(a) > 1 else a[0]
            T = np.diag([a[0], sy, 1.0])
        elif nombre == "rotate":
            r = math.radians(a[0])
            R = np.array([[math.cos(r), -math.sin(r), 0], [math.sin(r), math.cos(r), 0], [0, 0, 1]])
            if len(a) == 3:
                Tc = np.array([[1, 0, a[1]], [0, 1, a[2]], [0, 0, 1]])
                Tm = np.array([[1, 0, -a[1]], [0, 1, -a[2]], [0, 0, 1]])
                R = Tc @ R @ Tm
            T = R
        elif nombre == "skewX":
            T = np.array([[1, math.tan(math.radians(a[0])), 0], [0, 1, 0], [0, 0, 1]])
        elif nombre == "skewY":
            T = np.array([[1, 0, 0], [math.tan(math.radians(a[0])), 1, 0], [0, 0, 1]])
        else:
            continue
        M = M @ T
    return M


def _estilo(el, heredado):
    est = dict(heredado)
    for k in ("fill", "stroke", "fill-rule", "display", "visibility", "opacity", "fill-opacity"):
        if el.get(k) is not None:
            est[k] = el.get(k).strip()
    for par in (el.get("style") or "").split(";"):
        if ":" in par:
            k, v = par.split(":", 1)
            est[k.strip()] = v.strip()
    return est


@dataclass
class Forma:
    """Un elemento dibujado del SVG, ya transformado a coordenadas del documento."""
    id: str
    etiqueta: str
    clase: str
    estilo: dict
    subs: list = field(default_factory=list)   # lista de (curvas (n,4,2), cerrada)

    @property
    def rellena(self):
        f = self.estilo.get("fill", "black")    # el valor por defecto de SVG es negro
        return f not in ("none", "transparent") and self.estilo.get("fill-opacity", "1") not in ("0", "0.0")

    @property
    def n_curvas(self):
        return sum(len(c) for c, _ in self.subs)

    def bbox(self):
        P = np.vstack([c.reshape(-1, 2) for c, _ in self.subs])
        return P.min(axis=0), P.max(axis=0)


def _local(tag):
    return tag.rsplit("}", 1)[-1]


def leer_formas(archivo):
    """Recorre el SVG y devuelve todas las formas dibujables como objetos Forma."""
    raiz = ET.parse(archivo).getroot()
    formas = []

    def visitar(el, M, est):
        tag = _local(el.tag)
        if tag in _IGNORAR:
            return
        est = _estilo(el, est)
        if est.get("display") == "none" or est.get("visibility") == "hidden":
            return
        M = M @ _parse_transform(el.get("transform"))
        subs = None
        if tag == "path" and el.get("d"):
            subs = path_a_subtrayectorias(el.get("d"))
        elif tag in ("polygon", "polyline"):
            v = [float(x) for x in _NUM.findall(el.get("points", ""))]
            P = np.array(v).reshape(-1, 2)
            if len(P) >= 2:
                d = "M" + " L".join(f"{x},{y}" for x, y in P) + (" Z" if tag == "polygon" else "")
                subs = path_a_subtrayectorias(d)
        elif tag == "rect":
            x, y = float(el.get("x", 0)), float(el.get("y", 0))
            w, h = float(el.get("width", 0)), float(el.get("height", 0))
            if w > 0 and h > 0:
                subs = path_a_subtrayectorias(f"M{x},{y} h{w} v{h} h{-w} Z")
        elif tag in ("circle", "ellipse"):
            cx, cy = float(el.get("cx", 0)), float(el.get("cy", 0))
            rx = float(el.get("r", el.get("rx", 0)))
            ry = float(el.get("r", el.get("ry", 0)))
            if rx > 0 and ry > 0:
                subs = path_a_subtrayectorias(
                    f"M{cx + rx},{cy} A{rx},{ry} 0 1 1 {cx - rx},{cy} A{rx},{ry} 0 1 1 {cx + rx},{cy} Z")
        if subs:
            A = M[:2, :2]
            b = M[:2, 2]
            subs = [(c @ A.T + b, cerr) for c, cerr in subs]
            formas.append(Forma(el.get("id", f"{tag}{len(formas)}"), tag,
                                el.get("class", ""), est, subs))
        for hijo in el:
            visitar(hijo, M, est)

    visitar(raiz, np.eye(3), {})
    return formas


def listar_formas(archivo, max_filas=60):
    """Tabla para inspeccionar un SVG y decidir que formas forman el dominio."""
    formas = leer_formas(archivo)
    print(f"{archivo}: {len(formas)} formas")
    print(f"{'#':>4} {'id':<28} {'tipo':<8} {'relleno':<12} {'trazo':<10} {'subtr.':>6} {'curvas':>7}  bbox")
    for i, f in enumerate(formas[:max_filas]):
        lo, hi = f.bbox()
        print(f"{i:4d} {f.id[:28]:<28} {f.etiqueta:<8} {str(f.estilo.get('fill', 'black'))[:12]:<12} "
              f"{str(f.estilo.get('stroke', 'none'))[:10]:<10} {len(f.subs):6d} {f.n_curvas:7d}  "
              f"[{lo[0]:.0f},{hi[0]:.0f}]x[{lo[1]:.0f},{hi[1]:.0f}]")
    if len(formas) > max_filas:
        print(f"... ({len(formas) - max_filas} mas)")
    return formas


# =============================================================================
# Utilidades de Bezier
# =============================================================================
def bezier(P, s):
    s = np.asarray(s)[:, None]
    return ((1 - s) ** 3 * P[0] + 3 * (1 - s) ** 2 * s * P[1]
            + 3 * (1 - s) * s ** 2 * P[2] + s ** 3 * P[3])


def dbezier(P, s):
    s = np.asarray(s)[:, None]
    return (3 * (1 - s) ** 2 * (P[1] - P[0]) + 6 * (1 - s) * s * (P[2] - P[1])
            + 3 * s ** 2 * (P[3] - P[2]))


def area_poligono(p):
    x, y = p[:, 0], p[:, 1]
    return 0.5 * np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)


_GS, _GW = np.polynomial.legendre.leggauss(24)
_GS, _GW = (_GS + 1) / 2, _GW / 2


def green_lazo(curvas, G):
    """oint G(x,y) dy sobre un lazo de Beziers cubicas (Gauss 24 por curva)."""
    q = np.einsum("ks,nkd->nsd", _bern(_GS), curvas)
    dq = np.einsum("ks,nkd->nsd", _dbern(_GS), curvas)
    return float(np.sum(G(q[..., 0], q[..., 1]) * dq[..., 1] @ _GW))


def _bern(s):
    return np.array([(1 - s) ** 3, 3 * (1 - s) ** 2 * s, 3 * (1 - s) * s ** 2, s ** 3])


def _dbern(s):
    return np.array([-3 * (1 - s) ** 2, 3 * (1 - s) ** 2 - 6 * (1 - s) * s,
                     6 * (1 - s) * s - 3 * s ** 2, 3 * s ** 2])


# =============================================================================
# 2. Dominio
# =============================================================================
class Dominio:
    """Conjunto de lazos cerrados (Beziers cubicas) con regla par-impar.
    Coordenadas cartesianas (y hacia arriba), normalizadas para que el lado
    mas largo de la caja contenedora mida `tam`."""

    def __init__(self, lazos, tam=2.0, nombre=""):
        lazos = [np.asarray(l, float) for l in lazos if len(l) > 0]
        P = np.vstack([l.reshape(-1, 2) for l in lazos])
        lo, hi = P.min(axis=0), P.max(axis=0)
        esc = tam / max(hi - lo)
        self.lazos = [(l - lo) * esc for l in lazos]
        self.escala, self.origen, self.nombre = esc, lo, nombre
        self._signos()

    @classmethod
    def desde_svg(cls, archivo, seleccion=None, solo_rellenas=True, tam=2.0,
                  min_area_rel=0.0, nombre=""):
        """seleccion: funcion (indice, Forma) -> bool para elegir las formas del dominio."""
        formas = leer_formas(archivo)
        elegidas = [f for i, f in enumerate(formas)
                    if (seleccion(i, f) if seleccion else True) and (f.rellena or not solo_rellenas)]
        if not elegidas:
            raise ValueError("ninguna forma seleccionada")
        lazos = []
        for f in elegidas:
            for c, _ in f.subs:
                c = c.copy()
                c[..., 1] *= -1           # SVG: y hacia abajo
                lazos.append(c)
        dom = cls(lazos, tam=tam, nombre=nombre)
        if min_area_rel > 0:              # descartar islas diminutas (relativas al area total)
            a = np.array([abs(green_lazo(l, lambda x, y: x)) for l in dom.lazos])
            keep = a >= min_area_rel * a.max()
            dom = cls([l / dom.escala + dom.origen for l, k in zip(dom.lazos, keep) if k],
                      tam=tam, nombre=nombre)
            dom.descartados = int((~keep).sum())
        return dom

    def _signos(self):
        """Signo de cada lazo: +1 si su profundidad (cuantos lazos lo contienen) es par."""
        polis = [np.vstack([bezier(c, np.linspace(0, 1, 6)[:-1]) for c in l]) for l in self.lazos]
        cajas = [(p.min(axis=0), p.max(axis=0)) for p in polis]
        self.orient = np.array([np.sign(green_lazo(l, lambda x, y: x)) for l in self.lazos])
        prof = np.zeros(len(self.lazos), int)
        for i, p in enumerate(polis):
            q = p[0]
            for j, pj in enumerate(polis):
                if i != j and np.all(q >= cajas[j][0]) and np.all(q <= cajas[j][1]):
                    prof[i] += Path(pj).contains_point(q)
        self.signo = np.where(prof % 2 == 0, 1.0, -1.0)

    def integral_exacta(self, F):
        """int_Omega f con dF/dx = f, por Green: suma de +-oint F dy."""
        return sum(s * o * green_lazo(l, F) for l, s, o in zip(self.lazos, self.signo, self.orient))

    @property
    def area(self):
        return self.integral_exacta(lambda x, y: x)


# =============================================================================
# 3. Mallador
# =============================================================================
def _angulo(u, v):
    nu, nv = np.linalg.norm(u), np.linalg.norm(v)
    if nu < 1e-14 or nv < 1e-14:
        return 0.0
    return math.degrees(math.acos(np.clip(u @ v / (nu * nv), -1, 1)))


def _tangentes(c):
    """Tangentes de entrada y salida de una Bezier (robustas a controles repetidos)."""
    t0 = next((c[k] - c[0] for k in (1, 2, 3) if np.linalg.norm(c[k] - c[0]) > 1e-12), np.zeros(2))
    t1 = next((c[3] - c[k] for k in (2, 1, 0) if np.linalg.norm(c[3] - c[k]) > 1e-12), np.zeros(2))
    return t0, t1


def muestrear_lazo(curvas, hb, ang_esquina=25.0):
    """Puntos sobre el lazo con espaciado ~hb en longitud de arco, incluyendo las esquinas."""
    n = len(curvas)
    tramos, esquinas = [], []
    L = 0.0
    largos = []
    for i, c in enumerate(curvas):
        lc = np.sum(np.linalg.norm(np.diff(c, axis=0), axis=1))  # cota de la longitud
        m = int(np.clip(math.ceil(8 * lc / hb), 8, 400))
        s = np.linspace(0, 1, m + 1)
        q = bezier(c, s)
        seg = np.linalg.norm(np.diff(q, axis=0), axis=1)
        largos.append(seg.sum())
        tramos.append((s, np.concatenate([[0], np.cumsum(seg)]) + L, c))
        if _angulo(_tangentes(curvas[i - 1])[1], _tangentes(c)[0]) > ang_esquina:
            esquinas.append(L)
        L += seg.sum()
    if not esquinas:
        esquinas = [0.0]
    esquinas = sorted(esquinas)
    pos = []
    for k, a in enumerate(esquinas):
        b = esquinas[k + 1] if k + 1 < len(esquinas) else esquinas[0] + L
        m = max(1, int(math.ceil((b - a) / hb)))
        pos.extend(a + (b - a) * np.arange(m) / m)
    if len(pos) < 3:  # lazo diminuto: al menos un triangulo
        pos = esquinas[0] + L * np.arange(3) / 3
    pos = np.sort(np.mod(pos, L))
    inicios = np.array([Lc[0] for _, Lc, _ in tramos])
    cual = np.clip(np.searchsorted(inicios, pos, side="right") - 1, 0, n - 1)
    pts = np.empty((len(pos), 2))
    for k, (p, i) in enumerate(zip(pos, cual)):
        s, Lc, c = tramos[i]
        pts[k] = bezier(c, [np.interp(p, Lc, s)])[0]
    return pts


def _dentro(pts, poligonos, cajas):
    r = np.zeros(len(pts), dtype=bool)
    for p, (lo, hi) in zip(poligonos, cajas):
        m = np.all((pts >= lo) & (pts <= hi), axis=1)
        if m.any():
            r[m] ^= Path(p).contains_points(pts[m])
    return r


def mallar(dom, h, ruido=0.3, semilla=0, max_iter=40):
    """Triangulacion de Delaunay conforme con el poligono que aproxima la frontera."""
    hb = 0.5 * h
    poligonos = [muestrear_lazo(l, hb) for l in dom.lazos]

    todos = np.vstack(poligonos)
    x0, y0 = todos.min(axis=0)
    x1, y1 = todos.max(axis=0)
    dy = h * np.sqrt(3) / 2
    filas = []
    for k, y in enumerate(np.arange(y0, y1 + dy, dy)):
        xs = np.arange(x0 + (k % 2) * h / 2, x1 + h, h)
        filas.append(np.column_stack([xs, np.full_like(xs, y)]))
    inter = np.vstack(filas)
    inter += ruido * h * np.random.default_rng(semilla).uniform(-1, 1, inter.shape)

    for _ in range(max_iter):
        cajas = [(p.min(axis=0), p.max(axis=0)) for p in poligonos]
        frontera = np.vstack(poligonos)
        lejos = cKDTree(frontera).query(inter)[0] > 0.6 * h
        q = inter[lejos]
        q = q[_dentro(q, poligonos, cajas)]
        nodos = np.vstack([frontera, q])
        tri = Delaunay(nodos).simplices
        e = np.sort(np.vstack([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
        aristas = set(map(tuple, e))
        faltan, offset, nuevos = 0, 0, []
        for p in poligonos:
            n = len(p)
            idx = np.arange(n) + offset
            nuevo = []
            for k in range(n):
                i, j = idx[k], idx[(k + 1) % n]
                nuevo.append(p[k])
                if (min(i, j), max(i, j)) not in aristas:
                    faltan += 1
                    nuevo.append(0.5 * (p[k] + p[(k + 1) % n]))
            nuevos.append(np.array(nuevo))
            offset += n
        if faltan == 0:
            break
        poligonos = nuevos
    else:
        raise RuntimeError("no se recuperaron todas las aristas de frontera; pruebe un h menor")

    c = nodos[tri].mean(axis=1)
    tri = tri[_dentro(c, poligonos, cajas)]
    A, B, C = nodos[tri[:, 0]], nodos[tri[:, 1]], nodos[tri[:, 2]]
    det = (B[:, 0] - A[:, 0]) * (C[:, 1] - A[:, 1]) - (B[:, 1] - A[:, 1]) * (C[:, 0] - A[:, 0])
    tri[det < 0] = tri[det < 0][:, [0, 2, 1]]
    tri = tri[np.abs(det) > 1e-14 * h * h]

    # verificacion: el area de la malla debe coincidir con la del poligono (regla par-impar)
    area_pol = sum(s * abs(area_poligono(p)) for p, s in zip(poligonos, dom.signo))
    area_mal = 0.5 * np.sum(np.abs(det[np.abs(det) > 1e-14 * h * h]))
    if abs(area_mal - area_pol) > 1e-9 * max(1.0, area_pol):
        raise RuntimeError(f"malla no conforme (area malla {area_mal:.6g} vs poligono {area_pol:.6g}); "
                           "h es demasiado grande para los detalles de la geometria")
    return nodos, tri, poligonos


# =============================================================================
# 4. Cuadratura
# =============================================================================
def regla_vertices():
    return np.array([[0, 0], [1, 0], [0, 1]], float), np.full(3, 1 / 6)


def regla_puntos_medios():
    return np.array([[.5, 0], [.5, .5], [0, .5]]), np.full(3, 1 / 6)


def regla_7_puntos():
    x = np.array([[0, 0], [1, 0], [0, 1], [.5, 0], [.5, .5], [0, .5], [1 / 3, 1 / 3]])
    return x, 0.5 * np.array([3, 3, 3, 8, 8, 8, 27]) / 60


def regla_duffy(n):
    """Duffy colapsando t2 = 1 en (0,1): D(t1,t2) = (t1(1-t2), t2), jacobiano 1-t2."""
    xi, om = np.polynomial.legendre.leggauss(n)
    xi, om = (xi + 1) / 2, om / 2
    t1, t2 = np.meshgrid(xi, xi, indexing="ij")
    w1, w2 = np.meshgrid(om, om, indexing="ij")
    return np.column_stack([(t1 * (1 - t2)).ravel(), t2.ravel()]), (w1 * w2 * (1 - t2)).ravel()


REGLAS = {
    "Vértices (3 pts)": regla_vertices(),
    "Puntos medios (3 pts)": regla_puntos_medios(),
    "7 puntos": regla_7_puntos(),
    "Duffy n=3 (9 pts)": regla_duffy(3),
}


def integrar_por_triangulo(f, nodos, tri, regla):
    xr, wr = regla
    A, B, C = nodos[tri[:, 0]], nodos[tri[:, 1]], nodos[tri[:, 2]]
    det = (B[:, 0] - A[:, 0]) * (C[:, 1] - A[:, 1]) - (B[:, 1] - A[:, 1]) * (C[:, 0] - A[:, 0])
    X = (A[:, None, :] + xr[None, :, 0, None] * (B - A)[:, None, :]
         + xr[None, :, 1, None] * (C - A)[:, None, :])
    return np.abs(det) * (f(X[..., 0], X[..., 1]) @ wr)


def integral_poligono(poligonos, signos, F, ng=10):
    """Integral exacta sobre el dominio poligonal Omega_h (Green sobre los lados rectos)."""
    s, w = np.polynomial.legendre.leggauss(ng)
    s, w = (s + 1) / 2, w / 2
    tot = 0.0
    for p, sg in zip(poligonos, signos):
        a, b = p, np.roll(p, -1, axis=0)
        q = a[:, None, :] + s[None, :, None] * (b - a)[:, None, :]
        val = np.sum(F(q[..., 0], q[..., 1]) @ w * (b - a)[:, 1])
        tot += sg * np.sign(area_poligono(p)) * val
    return tot
