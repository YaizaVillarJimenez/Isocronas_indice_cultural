# Accesibilidad cultural a pie en Íllora (Granada)

Cálculo reproducible de isócronas peatonales y del Índice de Accesibilidad a la Cultura y Patrimonio (IACP) con Python (OSMnx, NetworkX, GeoPandas, Matplotlib).

![Isócronas peatonales de Íllora](resultados/mapa_isocronas.png)

## Resultados

| Servicio | Accesibilidad A_j (0–1) | Peso |
|---|---|---|
| Biblioteca | 0,224 | 0,35 |
| Centro cultural | 0,000 | 0,25 |
| Teatro | 0,277 | 0,20 |
| Museo | 0,263 | 0,20 |
| **IACP (0–100)** | **18,7** | |

## Qué hace el script

1. Lee la población (CSV del INE) detectando codificación y separador.
2. Carga las secciones censales del INE, filtra Íllora (CUMUN 18102) y disuelve el límite municipal.
3. Genera un punto representativo por sección, ponderado por su población.
4. Descarga la red peatonal de OpenStreetMap, con filtros alternativos si el primero falla.
5. Obtiene los equipamientos culturales de OpenStreetMap y de la BTN y los combina.
6. Calcula A_j con la función de decaimiento `max(0, 1 - t/T)` ponderada por población (5 km/h).
7. Construye isócronas en siete bandas: T/3, 2T/3, T, 1,5T, 2T, 2,5T y 3T.
8. Calcula IACP = 100 · Σ w_j · A_j y exporta CSV, GeoPackage y mapas PNG.

Umbrales y pesos (editables en el código):

```python
UMBRAL_MIN = {"centro": 22, "biblioteca": 17, "teatro": 28, "museo": 28}
PESOS      = {"biblioteca": 0.35, "centro": 0.25, "teatro": 0.20, "museo": 0.20}
```

## Datos de entrada (no incluidos)

Coloca estos archivos en la carpeta `datos/` o indica otra con la variable de entorno `IACP_BASE_DIR`:

| Archivo | Contenido |
|---|---|
| `69178.csv` | Población por sección censal (INE), con columna `Total` |
| `SECC_CE_20250101.shp` (y auxiliares) | Secciones censales (INE) |
| `BTN_U_Granada_shp/` | Capas de cultura y ocio de la Base Topográfica Nacional (Granada) |

## Instalación y ejecución

Python 3.11.

```bash
conda env create -f environment.yml
conda activate iacp-illora
python iacp_illora.py
```

Con `pip`: `pip install -r requirements.txt` (en Windows suele ser más sencillo usar conda). La red y parte de los equipamientos se descargan de OpenStreetMap, así que los resultados pueden variar con el tiempo.

Las salidas se guardan en `datos/Resultados/`. La carpeta `resultados/` de este repositorio contiene la tabla y el mapa general de una ejecución.

## Fuentes

Población y secciones censales: Instituto Nacional de Estadística (INE). Base Topográfica Nacional: Instituto Geográfico Nacional (IGN). Red viaria y equipamientos: © colaboradores de OpenStreetMap (ODbL).

## Autora

Yaiza Villar Jiménez
