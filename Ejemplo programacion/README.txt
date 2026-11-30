# IACP – Íllora (Granada)
Cálculo reproducible de isócronas peatonales y del Índice de Accesibilidad a la Cultura y Patrimonio (IACP) para Íllora.

El script principal realiza:
1) Lectura robusta de población (CSV INE) con autodetección de encoding y separador.
2) Carga de secciones censales del INE, filtro por CUMUN=18102 y disolución del límite municipal.
3) Generación de puntos representativos de población por sección (peso = `Total`).
4) Descarga de red caminable desde OSM con tres intentos: `custom_filter` → `network_type='walk'` → `network_type='all'`.
5) Obtención de POIs culturales desde OSM (tags) y BTN (palabras clave), recorte al municipio y deduplicación por servicio.
6) Cálculo de accesibilidad A_j por servicio (función de decaimiento `max(0, 1 - t/T)` ponderada por población).
7) Construcción de isócronas con 7 bandas por servicio: `[T/3, 2T/3, T, 1.5T, 2T, 2.5T, 3T]` y reporte de cobertura areal para ≤T.
8) Cálculo del IACP = 100 · Σ w_j · A_j y guardado de CSV, GeoPackage y PNGs con leyenda, escala, norte e inset.

---

## Estructura de archivos esperada

Debes ajustar las rutas en las constantes del script (`BASE_DIR`, etc.). Por defecto:

```
BASE_DIR = "C:\Users\custo\Downloads\Prueba GIS"
CSV_POB = BASE_DIR / "69178.csv"                 # CSV de población INE (con columna "Total" y CUSEC embebido)
SECC_SHAPE = BASE_DIR / "SECC_CE_20250101.shp"   # Secciones censales INE (Shapefile)
BTN_DIR = BASE_DIR / "BTN_U_Granada_shp"         # Carpeta con SHP del BTN (Cultura/Ocio) para Granada
OUT_DIR = BASE_DIR / "Resultados"                # Se crea automáticamente
```

Salida:
- `Resultados/iacp_illora.gpkg` → capas: `limite`, `pois`, `isocrona_<servicio>`, `isocronas_bandas_<servicio>`
- `Resultados/iacp_resultados.csv` → tabla con A_j, peso, cobertura por servicio + fila `IACP`
- `Resultados/mapa_isocronas.png` → mapa general
- `Resultados/mapa_<servicio>.png` → mapas por servicio (solo si hay POIs)

Los servicios actuales y sus umbrales/pesos (puedes editarlos en el código):
```python
UMBRAL_MIN = {"centro": 22, "biblioteca": 17, "teatro": 28, "museo": 28}
PESOS      = {"biblioteca": 0.35, "centro": 0.25, "teatro": 0.20, "museo": 0.20}
```

---

## Requisitos

**Python 3.11**. Se recomienda crear un entorno nuevo (con **conda** o **venv**).

### Instalación rápida (pip)
> En Windows, instalar paquetes geoespaciales vía `pip` puede requerir wheels precompilados. Si aparecen errores con GDAL/Fiona, usa conda (ver abajo).

```bash
python -m venv .venv
# Activar entorno:
#   Windows: .venv\Scripts\activate
#   macOS/Linux: source .venv/bin/activate
pip install -r requirements.txt
```

### Alternativa recomendada (conda/mamba)
```bash
mamba create -n iacp-py311 python=3.11 geopandas shapely=2 pyproj rtree fiona pandas numpy matplotlib networkx osmnx pyogrio
mamba activate iacp-py311
```

---

## Ejecución

1. Ajusta las rutas de entrada en las constantes del script si fuese necesario.
2. Ejecuta:
```bash
python iacp_illora.py
```
El proceso descargará la red OSM, fusionará POIs y generará GPKG, CSV y PNGs en `OUT_DIR`.

---