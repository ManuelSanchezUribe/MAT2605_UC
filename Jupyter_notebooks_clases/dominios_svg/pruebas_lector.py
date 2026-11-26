"""Pruebas del lector de SVG con casos de area conocida (python pruebas_lector.py)."""
import math
import os
import tempfile

import numpy as np

import svg_dominio as sd


def area_svg(cuerpo, viewbox="0 0 300 300", **kw):
    txt = f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="{viewbox}">{cuerpo}</svg>'
    with tempfile.NamedTemporaryFile("w", suffix=".svg", delete=False) as fh:
        fh.write(txt)
    try:
        dom = sd.Dominio.desde_svg(fh.name, **kw)
        return dom.area / dom.escala ** 2, dom          # area en unidades del SVG
    finally:
        os.unlink(fh.name)


def check(nombre, valor, esperado, rtol=1e-12):
    ok = abs(valor - esperado) <= rtol * abs(esperado)
    print(f"{'OK ' if ok else 'FALLA'} {nombre:<55} {valor:.8g}  (esperado {esperado:.8g})")
    assert ok, nombre


# 1. comandos relativos h/v y transform heredado
check("rect relativo m h v z", area_svg('<path d="m10,10 h30 v20 h-30 z"/>')[0], 600)
check("grupo translate+scale", area_svg('<g transform="translate(5,5) scale(2)">'
                                        '<path d="m10,10 h30 v20 h-30 z"/></g>')[0], 2400)
check("rect element con rotate", area_svg('<rect x="50" y="50" width="40" height="10" '
                                          'transform="rotate(30 70 55)"/>')[0], 400)
# 2. arcos (con banderas compactas) y circulos/elipses
r = 10
check("circle", area_svg(f'<circle cx="100" cy="100" r="{r}"/>')[0], math.pi * r * r, 1e-5)
check("arcos con banderas compactas a10 10 0 1020 0",
      area_svg('<path d="M50 50a10 10 0 1020 0a10 10 0 10-20 0z"/>')[0], math.pi * 100, 1e-5)
check("elipse rotada con matrix", area_svg('<ellipse cx="0" cy="0" rx="30" ry="10" '
                                           'transform="matrix(0.8,0.6,-0.6,0.8,100,100)"/>')[0],
      math.pi * 300, 1e-5)
check("arco de 90 grados exacto en extremos",
      area_svg('<path d="M0,0 L10,0 A10,10 0 0,1 0,10 Z"/>')[0], math.pi * 25, 1e-5)
# 3. cuadraticas (exactas como cubicas) y Q/T encadenadas
check("Q parabola", area_svg('<path d="M0,100 Q50,0 100,100 Z"/>')[0], 2 / 3 * 100 * 50)
cT = sd.path_a_subtrayectorias("M0,100 Q25,0 50,100 T100,100")[0][0]
assert np.allclose(cT[1][1], 50 + 2 / 3 * (np.array([75, 200]) - 50)) or \
    np.allclose(cT[1][1], np.array([50, 100]) + 2 / 3 * (np.array([75, 200]) - np.array([50, 100]))), cT
print("OK  T refleja el control cuadratico")
# 4. agujeros (par-impar) en una sola trayectoria y en trayectorias separadas
check("agujero misma trayectoria", area_svg('<path fill-rule="evenodd" '
                                            'd="M0,0 H100 V100 H0 Z M25,25 H75 V75 H25 Z"/>')[0], 7500)
check("agujero en otra trayectoria", area_svg('<path d="M0,0 H100 V100 H0 Z"/>'
                                              '<path d="M25,25 H75 V75 H25 Z"/>')[0], 7500)
# 5. elementos ignorados: texto, trazos sin relleno, defs
check("ignora texto, defs y trazos", area_svg('<defs><path d="M0,0 H500 V500 Z"/></defs>'
                                              '<text x="0" y="0">hola</text>'
                                              '<path d="M0,0 L300,300" fill="none" stroke="black"/>'
                                              '<path d="M0,0 H10 V10 H0 Z"/>')[0], 100)
# 6. icono estilo Tabler (filled): caja invisible + cuadrado redondeado con agujero circular
tabler = ('<path stroke="none" d="M0 0h24v24H0z" fill="none"/>'
          '<path d="M5 3h14a2 2 0 0 1 2 2v14a2 2 0 0 1 -2 2h-14a2 2 0 0 1 -2 -2v-14a2 2 0 0 1 2 -2z'
          'm7 6a3 3 0 1 0 0 6a3 3 0 0 0 0 -6z"/>')
check("icono tipo Tabler (redondeado - circulo)", area_svg(tabler, "0 0 24 24")[0],
      18 * 18 - (4 - math.pi) * 4 - math.pi * 9, 1e-5)
# 7. numeros pegados: 1.5.5 = 1.5 0.5 ; -2-3e0 ; exponentes
subs = sd.path_a_subtrayectorias("M1.5.5L-2-3e0l1e1,0z")
assert np.allclose(subs[0][0][0][0], [1.5, 0.5]) and np.allclose(subs[0][0][1][0], [-2, -3]), subs
print("OK  numeros compactos 1.5.5 / -2-3e0 / 1e1")
# 8. S refleja el control anterior
c = sd.path_a_subtrayectorias("M0,0 C0,50 50,50 50,0 S100,-50 100,0")[0][0]
assert np.allclose(c[1][1], [50, -50]), c
print("OK  S refleja el punto de control")
# 9. mapa sintetico: grupo con matrix, 150 islas + continente + texto + lineas de frontera
rng = np.random.default_rng(1)
islas, area_esp = [], 0.0
for k in range(150):
    cx, cy, rr = rng.uniform(20, 280), rng.uniform(20, 280), rng.uniform(0.3, 1.2)
    n = rng.integers(5, 12)
    t = np.sort(rng.uniform(0, 2 * np.pi, n))
    P = np.round(np.column_stack([cx + rr * np.cos(t), cy + rr * np.sin(t)]), 4)
    islas.append('<polygon fill="#ccc" points="' + " ".join(f"{x:.4f},{y:.4f}" for x, y in P) + '"/>')
    area_esp += abs(sd.area_poligono(P))
mapa = ('<g transform="matrix(1,0,0,1,0,0)">' + "".join(islas) +
        '<text x="10" y="10">Oceano</text><path d="M0,0 L300,300" stroke="#000" fill="none"/></g>')
a_map, d_map = area_svg(mapa)
assert len(d_map.lazos) == 150
check("mapa sintetico (150 poligonos; islas superpuestas restan)", a_map, area_esp, 1e-3)
print("\nTodas las pruebas pasaron.")
