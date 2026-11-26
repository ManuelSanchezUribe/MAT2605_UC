"""
Genera svg/tesla_valvula.svg: geometria tipo valvula de Tesla (conducto valvular,
patente US 1,329,559, 1920) construida con curvas de Bezier cubicas.

Canal recto de ancho 1 y largo 18 con 4 lazos laterales alternados (arriba/abajo).
Dentro de cada lazo hay una isla en forma de gota cuya punta apunta aguas abajo:
en el sentido directo el flujo sigue el canal; en el inverso entra a los lazos y es
devuelto contra la corriente principal. El dominio es multiconexo (4 agujeros).
"""
import os

import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))
L, N = 18.0, 4                     # largo del canal y numero de lazos
CX = [3.0 + 4.0 * k for k in range(N)]
SIG = [1 if k % 2 == 0 else -1 for k in range(N)]   # lazo arriba (+1) o abajo (-1)
ESC, Y0 = 40.0, 160.0             # escala y desplazamiento del SVG (y hacia abajo)


def svg_xy(x, y):
    return f"{ESC * x + 20:.3f},{Y0 - ESC * y:.3f}"


def contorno():
    d = [f"M {svg_xy(0, -0.5)}"]
    # pared inferior, de izquierda a derecha, con los lazos que van hacia abajo
    for cx, s in zip(CX, SIG):
        if s < 0:
            d.append(f"L {svg_xy(cx - 1.6, -0.5)}")
            d.append(f"C {svg_xy(cx - 1.6, -2.0)} {svg_xy(cx - 1.2, -3.2)} {svg_xy(cx, -3.2)}")
            d.append(f"C {svg_xy(cx + 1.2, -3.2)} {svg_xy(cx + 1.6, -2.0)} {svg_xy(cx + 1.6, -0.5)}")
    d.append(f"L {svg_xy(L, -0.5)}")
    d.append(f"L {svg_xy(L, 0.5)}")
    # pared superior, de derecha a izquierda, con los lazos que van hacia arriba
    for cx, s in reversed(list(zip(CX, SIG))):
        if s > 0:
            d.append(f"L {svg_xy(cx + 1.6, 0.5)}")
            d.append(f"C {svg_xy(cx + 1.6, 2.0)} {svg_xy(cx + 1.2, 3.2)} {svg_xy(cx, 3.2)}")
            d.append(f"C {svg_xy(cx - 1.2, 3.2)} {svg_xy(cx - 1.6, 2.0)} {svg_xy(cx - 1.6, 0.5)}")
    d.append(f"L {svg_xy(0, 0.5)} Z")
    return " ".join(d)


def isla(cx, s):
    """Gota con la punta en (cx+1, s*1.0), en coordenadas locales (u, v)."""
    P = lambda u, v: svg_xy(cx + u, s * v)
    return (f"M {P(1.0, 1.0)} "
            f"C {P(0.7, 1.9)} {P(0.3, 2.55)} {P(-0.3, 2.55)} "
            f"C {P(-0.7, 2.55)} {P(-1.0, 2.25)} {P(-1.0, 1.85)} "
            f"C {P(-1.0, 1.45)} {P(-0.7, 1.15)} {P(-0.3, 1.15)} "
            f"C {P(0.1, 1.15)} {P(0.6, 1.0)} {P(1.0, 1.0)} Z")


def main():
    os.makedirs(os.path.join(AQUI, "svg"), exist_ok=True)
    d = contorno() + " " + " ".join(isla(cx, s) for cx, s in zip(CX, SIG))
    W, H = ESC * L + 40, 2 * Y0
    svg = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W:.0f} {H:.0f}">\n'
           f'  <title>Valvula de Tesla (geometria esquematica)</title>\n'
           f'  <path id="valvula" fill="#5b8fc7" fill-rule="evenodd" d="{d}"/>\n'
           f'  <text x="20" y="20" font-size="14">sentido directo &#8594;</text>\n'
           f'</svg>\n')
    ruta = os.path.join(AQUI, "svg", "tesla_valvula.svg")
    open(ruta, "w").write(svg)
    print("escrito", ruta)


if __name__ == "__main__":
    main()
