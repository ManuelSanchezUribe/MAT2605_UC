# Cuadratura en triángulos sobre dominios definidos por SVG

Requiere solo `numpy`, `scipy` y `matplotlib` (funciona tal cual en Colab).

| Archivo | Qué hace |
|---|---|
| `svg_dominio.py` | Librería: lector de SVG → curvas de Bézier, dominio (regla par-impar), mallador, reglas de cuadratura, valor exacto por Green |
| `ejemplos.py` | Corre el estudio de convergencia para cada SVG presente en `svg/` |
| `generar_tesla.py` | Genera `svg/tesla_valvula.svg` (geometría esquemática de la válvula de Tesla) |
| `pruebas_lector.py` | Pruebas del lector con áreas conocidas (comandos relativos, arcos, transformaciones, íconos, mapas) |
| `pruebas/mapa_sintetico.svg` | Costa irregular con fiordos e islas, para probar el mallador |

## Uso

```bash
python generar_tesla.py                 # crea svg/tesla_valvula.svg
python pruebas_lector.py                # verifica el lector
python ejemplos.py                      # corre todos los ejemplos cuyo SVG exista en svg/
python ejemplos.py tesla                # solo uno
python ejemplos.py --listar svg/X.svg   # lista las formas de un SVG (id, relleno, trazo, nº de curvas, caja)
```

## Agregar un SVG nuevo

1. Copiarlo a `svg/`.
2. `python ejemplos.py --listar svg/archivo.svg` y decidir qué formas son el dominio
   (normalmente las de relleno; se ignoran texto, `defs`, y por defecto los trazos sin relleno).
3. Agregar una entrada en `EJEMPLOS` (en `ejemplos.py`) con una función `seleccion(i, forma)`,
   por ejemplo `lambda i, fm: fm.id == "continente"` o `lambda i, fm: fm.estilo.get("fill") == "#c0c0c0"`.
4. `min_area_rel` descarta islas diminutas (relativo al lazo más grande); `zoom=True` agrega un
   panel de detalle a la figura de la malla.

## Qué se calcula

* Valor exacto de ∫_Ω f con el teorema de Green sobre las curvas de Bézier (Gauss de 24 puntos por curva).
* Malla de Delaunay conforme con el polígono Ω_h que aproxima la frontera; se verifica que el
  área de la malla coincida con la del polígono.
* Para cada regla (vértices, puntos medios, 7 puntos, Duffy n=3): la suma de errores locales
  Σ_T |E_T| (tasa teórica 2, 3, 4, 5), el error global y el error geométrico |∫_{Ω_h} f − ∫_Ω f|.
* Figuras `figs/<nombre>_{dominio,malla,convergencia}.pdf` y tabla `figs/<nombre>_tabla.tex`.

Fuentes de los SVG reales (descargar el "Original file" en Wikimedia Commons):
`Airfoils.svg` (dominio público, NASA), `Control_surfaces_on_airfoil.svg` (CC BY-SA 3.0),
`Chile_location_map.svg` (GFDL / CC BY-SA), y `engine.svg` filled de Tabler Icons (MIT).
Los archivos CC BY-SA requieren atribución si se usan en material del curso.
