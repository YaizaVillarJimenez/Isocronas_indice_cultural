# -*- coding: utf-8 -*-
r"""
iacp_illora.py
---------------

Cálculo reproducible de isócronas peatonales e IACP para Íllora (Granada).

Qué hace el script:
1) Lee población de INE (CSV) de forma robusta (encoding/separador/columnas).
2) Carga secciones censales (INE), filtra Íllora (CUMUN=18102) y crea el límite.
3) Genera puntos representativos de población por sección (weights = 'Total').
4) Descarga la red peatonal desde OSM (custom_filter → walk → all).
5) Obtiene POIs culturales desde OSM y BTN (con reglas), deduplica y recorta.
6) Calcula accesibilidad A_j (ponderada por población) por servicio.
7) Construye isócronas con 7 bandas [T/3, 2T/3, T, 1.5T, 2T, 2.5T, 3T] por servicio.
8) Para la banda ≤T, reporta cobertura areal.
9) Calcula el IACP = 100·Σ w_j·A_j y guarda CSV + GeoPackage + PNGs.
10) Los mapas incluyen leyenda, escala, norte e inset.

Notas:
- Solo se dibujan servicios con POIs (no ruido en leyenda/mapas).
"""

from __future__ import annotations

#  # %% Se establecen estos limites para ejecutar el código por partes por si se requiere editar alguna de ellas 
#        y no tener que esperar a que por ejemplo se cargen los datos de nuevo
# ---------------------------------------------------------------------
# IMPORTS 
# ---------------------------------------------------------------------
import os
import warnings
from typing import Dict, List, Tuple

import pandas as pd
import numpy as np
import geopandas as gpd
from shapely.geometry import Point, LineString
try:
    from shapely.ops import unary_union  # Shapely 2.x
except Exception:
    unary_union = gpd.GeoSeries.unary_union  # Shapely 1.x (compat)

import networkx as nx
import osmnx as ox

import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
import matplotlib.cm as cm
import matplotlib.colors as mcolors

# %%
# Se conectan los directorios y se carga la información o se establecen las salidas.
# Se crean los parámetros iniciales a considerar. Velocidad media, sistema de referencia, minutos máximos aceptados, ponderaciones y colores de las isocrónas
# ---------------------------------------------------------------------
# CONSTANTES DEL ENCARGO (NO MODIFICAR) Directorio de la iformación.
# ---------------------------------------------------------------------
BASE_DIR = r"C:\Users\custo\Downloads\Prueba GIS" #Es el directorio inicial, donde se encuentran la información inicial y donde se van a guradar los resultados
CSV_POB = os.path.join(BASE_DIR, "69178.csv")
SECC_SHAPE = os.path.join(BASE_DIR, "SECC_CE_20250101.shp")
BTN_DIR = os.path.join(BASE_DIR, "BTN_U_Granada_shp")
OUT_DIR = os.path.join(BASE_DIR, "Resultados")

GPKG_PATH = os.path.join(OUT_DIR, "iacp_illora.gpkg")
CSV_OUT = os.path.join(OUT_DIR, "iacp_resultados.csv")
PNG_GENERAL = os.path.join(OUT_DIR, "mapa_isocronas.png")

CRS_WORK = "EPSG:25830"  # ETRS89/UTM 30N (metros)
CRS_OSM  = "EPSG:4326"   # WGS84 para Overpass/OSM
CUMUN_OBJ = "18102"      # Íllora

# Parámetros de red/tiempos
WALK_SPEED_MPS = 5000.0 / 3600.0  # 5 km/h (metros/segundo), es la velocidad media de un peatón. Se pasa a m/s porque el sitema de referencia tiene como unidades los metros
ISO_BUFFER_M   = 30.0             # "ancho" al pasar líneas a polígonos

# Umbrales (minutos) y pesos IACP (Tramo 5)
UMBRAL_MIN = {"centro": 22, "biblioteca": 17, "teatro": 28, "museo": 28} #
PESOS      = {"biblioteca": 0.35, "centro": 0.25, "teatro": 0.20, "museo": 0.20} #Ponderación de cada tipo de servicio, puede cambiarse en función de los intereses.

# Bandas requeridas (niveles a los que se crean las isocronas)
BAND_LEVELS_FACTOR = [1/3, 2/3, 1, 1.5, 2, 2.5, 3]  # multiplicadores de T, siendo T el tiempo máximo que se recomienda para llegar al servicio

# Colores: 7 intensidades por servicio (claro→oscuro), para ver una graduación de acceso al servicio, siendo los colores más claros las zonas más cercanas.
SERVICE_CMAP = {
    "centro":     ["#feedde","#fdbe85","#fd8d3c","#f16913","#d94801","#a63603","#7f2704"],
    "biblioteca": ["#deebf7","#9ecae1","#6baed6","#4292c6","#2171b5","#08519c","#08306b"],
    "teatro":     ["#fee5d9","#fcae91","#fb6a4a","#ef3b2c","#cb181d","#a50f15","#67000d"],
    "museo":      ["#f2e5ff","#d0b7ff","#b185ff","#8b4dff","#7628ff","#4a00b5","#2a006b"],
}


# %%
# ---------------------------------------------------------------------
# UTILIDADES / COMPATIBILIDAD OSMNX & SHAPELY
# ---------------------------------------------------------------------
def _ensure_dir(path: str) -> None:  #Se pone esta variable ya que normalmente la carpeta de resultados no esta creada, y de este modo se crea y permite guardar los resultados.
    """Crea carpeta si no existe (idempotente)."""
    if not os.path.exists(path):
        os.makedirs(path, exist_ok=True)

def _to_undirected(G: nx.Graph) -> nx.Graph: #Permite obtener el viario por el que pueden pasear los peatones, que es el medio de transporte de interes.
    """
    Devuelve un grafo no dirigido (lógico para peatones).
    Maneja diferencias entre OSMnx 1.x y 2.x.
    """
    try:
        from osmnx.utils_graph import get_undirected  # OSMnx ≥ 2.0
        return get_undirected(G)
    except Exception:
        try:
            return ox.utils_graph.get_undirected(G)   # OSMnx 1.x
        except Exception:
            return nx.Graph(G)                        # Fallback general

def _add_edge_lengths(G: nx.MultiDiGraph | nx.Graph) -> None:
    #En caso de no poder obtener el viario, para calcular las distancias se consideran los centroides de las secciones censales y la localización de los servicios de interés.
    """
    Asegura que cada arista tenga 'length' en metros.
    - Usa la función oficial si existe.
    - Si falla, calcula desde la geometría o distancia euclídea nodo a nodo.
    """
    try:
        from osmnx.utils_graph import add_edge_lengths  # OSMnx ≥ 2.0
        add_edge_lengths(G); return
    except Exception:
        try:
            ox.add_edge_lengths(G); return            # OSMnx 1.x
        except Exception:
            pass
    for u, v, k, d in G.edges(keys=True, data=True):
        if "length" not in d:
            geom = d.get("geometry")
            if geom is not None:
                d["length"] = float(geom.length)
            else:
                x1, y1 = G.nodes[u].get("x"), G.nodes[u].get("y")
                x2, y2 = G.nodes[v].get("x"), G.nodes[v].get("y")
                d["length"] = float(((x1-x2)**2 + (y1-y2)**2)**0.5) if None not in (x1,y1,x2,y2) else 0.0

def _nearest_nodes(G: nx.Graph, xs: List[float], ys: List[float]) -> List[int]:
    """Wrapper para `nearest_nodes` compatible 1.x/2.x."""
    try:
        from osmnx.distance import nearest_nodes  # OSMnx ≥ 2.0
        return list(nearest_nodes(G, xs, ys))
    except Exception:
        return list(ox.distance.nearest_nodes(G, xs, ys))  # OSMnx 1.x

def _graph_from_polygon(poly, **kwargs) -> nx.MultiDiGraph:
    """
    Wrapper de `ox.graph_from_polygon`.
    Algunas versiones no aceptan `timeout`: si da TypeError, se quita y reintenta.
    """
    try:
        return ox.graph_from_polygon(poly, **kwargs)
    except TypeError:
        kwargs.pop("timeout", None)
        return ox.graph_from_polygon(poly, **kwargs)
# %%
# ---------------------------------------------------------------------
# (1) LECTURA ROBUSTA DE POBLACIÓN (CSV)
# ---------------------------------------------------------------------
def read_population_csv(csv_path: str) -> pd.DataFrame:
    """
    Lector para CSV del INE:
      - Autodetecta encoding entre: cp1252, latin-1, utf-8-sig, utf-8. Por si el sistema de escritura se detecta como diferente.
      - Autodetecta separador entre ';' y tab.
      - Busca una columna que contenga CUSEC embebido (10 dígitos), sin requerir que se llame 'Secciones' exactamente (evita KeyError).
      Se debe a que en este caso no hay una columna o valor que sirva como primary key para hacer join con el resto de bases de datos.
      - Normaliza 'Total' a float. Se refiere a la población total de cada cels/sección censal.

    Devuelve DataFrame con columnas: ['CUSEC', 'Total'].
    """
    print("(1) Leyendo CSV de población:", csv_path)
    
    # 1) Intentamos varias codificaciones típicas en España/INE. El orden importa:
    #cp1252 y latin-1 suelen “tragar” casi todo; utf-8-sig evita BOM en cabeceras.
 
    encodings = ["cp1252", "latin-1", "utf-8-sig", "utf-8"]
    df, last_err = None, None
    for enc in encodings:
        try:
            # Leer una muestra (de alhunos kb) para conocer el separador del csv
            #    sin dejar el archivo abierto (evita ResourceWarning).
           
            with open(csv_path, "r", encoding=enc, errors="ignore") as f:
                sample = f.read(2048)
                # Si hay más ';' que '\t', asumimos ';' (es el más habitual del INE).
            sep = ";" if sample.count(";") >= sample.count("\t") else "\t"
            #Tras conocer el separador y el tipo de codificación es lee el archivo completo
            #    engine="python" tolera separadores variables y columnas con textos raros.
            df = pd.read_csv(csv_path, encoding=enc, sep=sep, engine="python")
            break
        except Exception as e:
            last_err = e
    if df is None:
        raise last_err  # type: ignore

    # --- Encontrar columna con CUSEC embebido (10 dígitos) ---
    cusec_col = None
    for col in df.columns:
        s = df[col].astype(str).str.extract(r"(\d{10})", expand=False)
        if s.notna().any():
            cusec_col = col
            break
    if cusec_col is None:
        raise ValueError(
            "No se encontró ninguna columna con un CUSEC de 10 dígitos.\n"
            f"Columnas disponibles: {list(df.columns)}"
        )

    # --- Columna 'Total' (habitantes) con nombres tolerantes ---
    total_col = None
    for col in df.columns:
        if "total" in col.lower():
            total_col = col; break
    if total_col is None:
        raise ValueError(
            "No se encontró la columna de población 'Total' en el CSV. "
            f"Columnas disponibles: {list(df.columns)}"
        )
# Construcción del DataFrame de salida normalizado
    out = pd.DataFrame()
    #Se extrae el CUSEC o id de la sección censal de 10 dígitos como string (p.ej. '1810200001').
    out["CUSEC"] = df[cusec_col].astype(str).str.extract(r"(\d{10})", expand=False)
    # Se normaliza ‘Total’ (valor de población total) a float:
    # Se qitan los puntos de miles: "1.234" → "1234"
    # Se cambia coma decimal por punto: "12,5" → "12.5"
    # Se extraen solo dígitos y puntos por si hay sufijos/ruido.
    # Se convierte a float y se rellenan nulos a 0.
    out["Total"] = (
        df[total_col].astype(str)
        .str.replace(".", "", regex=False)  # quita miles
        .str.replace(",", ".", regex=False) # coma→punto
        .str.extract(r"([0-9\.]+)", expand=False)
        .astype(float)
        .fillna(0.0)
    )
    # Se eliminan filas que hayan quedado con CUSEC o Total nulo
    #    y se resetea el índice para evitar arrastrar índices no consecutivos.
    out = out.dropna().reset_index(drop=True)
    print(f"   → {len(out)} filas con CUSEC válido. Ejemplo columnas: CUSEC={cusec_col} | Total={total_col}")
    return out[["CUSEC", "Total"]]

# ---------------------------------------------------------------------
# (2) SECCIONES & LÍMITE MUNICIPAL
# ---------------------------------------------------------------------
def load_sections(shp_path: str) -> gpd.GeoDataFrame:
    """
    Carga secciones INE, asegura CUSEC y CUMUN, y reproyecta a EPSG:25830. Se considera este EPSG ya que las distancias las considera en metros.
    Admite que la capa no tenga CRS y lo asume (aunque lo normal es que lo tenga).
    """
    print("(2) Cargando secciones censales:", shp_path)
    gdf = gpd.read_file(shp_path)

    # Normalizar nombres de campos (tolerante)
    # CUSEC: a veces viene con mayúsculas exactas
    if "CUSEC" not in gdf.columns:
        cand = [c for c in gdf.columns if c.upper() == "CUSEC"]
        if cand: gdf = gdf.rename(columns={cand[0]: "CUSEC"})
        else:    raise ValueError("No se encuentra 'CUSEC' en el shapefile de secciones.")
    for col in ("CPRO","CMUN","CUMUN"):
        if col not in gdf.columns:
            alt = [c for c in gdf.columns if c.lower() == col.lower()]
            if alt: gdf = gdf.rename(columns={alt[0]: col})

    if "CUMUN" not in gdf.columns:
        if {"CPRO","CMUN"} <= set(gdf.columns):
            gdf["CUMUN"] = gdf["CPRO"].astype(str).str.zfill(2) + gdf["CMUN"].astype(str).str.zfill(3)
        else:
            raise ValueError("No existe CUMUN ni se puede derivar desde CPRO+CMUN.")

    gdf["CUSEC"] = gdf["CUSEC"].astype(str)
    gdf["CUMUN"] = gdf["CUMUN"].astype(str).str.zfill(5)

    # Reproyección a CRS de trabajo
   # Si no hay CRS, mejor asumir 25830 (metros) para que las distancias tengan sentido.
  
    if gdf.crs is None:
        warnings.warn("Secciones sin CRS; se asume EPSG:25830.")
        gdf = gdf.set_crs(CRS_WORK)
    else:
        gdf = gdf.to_crs(CRS_WORK)
    return gdf

def subset_municipality(secc: gpd.GeoDataFrame, cumun: str) -> Tuple[gpd.GeoDataFrame, gpd.GeoDataFrame]:
    """
    Filtra secciones por CUMUN y construye el límite o polígono  municipal (disolución).
    El límite se usa para recortar POIs e isócronas y medir cobertura areal.
    """
    print(f"(3) Filtrando CUMUN={cumun} y construyendo límite municipal…")
    
    # Se filtra por el código municipal
    muni = secc[secc["CUMUN"] == cumun].copy()
    if muni.empty:
        raise ValueError(f"No hay secciones para CUMUN={cumun}.")
    
    # Se siduelven los límites de las secciones censales para obtener un único límite municipal
    limite = muni.dissolve(by="CUMUN", as_index=False)[["CUMUN", "geometry"]].set_crs(CRS_WORK)
    print(f"   → {len(muni)} secciones en el municipio.")
    return muni, limite
# %%
# ---------------------------------------------------------------------
# (3) PUNTOS REPRESENTATIVOS DE POBLACIÓN
# ---------------------------------------------------------------------
def make_population_points(secc_muni: gpd.GeoDataFrame, pop_df: pd.DataFrame) -> gpd.GeoDataFrame:
    """
    Une población a secciones por CUSEC y crea un centroide o punto representativo mediante la función representative_point()
    por sección (siempre dentro del polígono). Ese punto representa y “pesa”
    la sección con 'Total' habitantes.
    """
    print("(4) Generando puntos representativos de población…")
    joined = secc_muni.merge(pop_df, on="CUSEC", how="left")
    
    # Sustituir nulos en 'Total' por 0 (previene errores en cálculos posteriores)
    joined["Total"] = joined["Total"].fillna(0.0)
    pts = joined.copy()
    
    # .representative_point() devuelve siempre un punto dentro del área.
    pts["geometry"] = pts.geometry.representative_point()
    
    # Dejar solo las columnas necesarias (CUSEC, Total y geometría)
    pts = gpd.GeoDataFrame(pts[["CUSEC", "Total", "geometry"]], geometry="geometry", crs=CRS_WORK)
    
    # Mensaje informativo con el número total de puntos y población total 
    print(f"   → {len(pts)} puntos; población total (CSV): {pts['Total'].sum():.0f}")
    return pts

def ensure_points(gdf: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    # Esta función convierte cualquier geometría a un punto representativo dentro de ella.

    # ENTRADA: gdf : GeoDataFrame con cualquier tipo de geometría.

    #PROCESO:
    #    - Si la capa está vacía, se devuelve tal cual.
    #    - Si todas las geometrías ya son Point o MultiPoint, no se cambia nada.
    #    - En caso contrario, se aplica representative_point() a cada geometría.

    """Si no son POINT/MULTIPOINT, convierte a representative_point()."""
    if gdf.empty: return gdf
    if gdf.geom_type.isin(["Point","MultiPoint"]).all(): return gdf
    out = gdf.copy(); out["geometry"] = out.geometry.representative_point(); return out
# %%
# ---------------------------------------------------------------------
# (4) RED PEATONAL CON FALLBACKS
# ---------------------------------------------------------------------
def _pedestrian_custom_filter() -> str:
    """
    Filtro peatonal (OSM 'highway') que incluye:
      footway, path, pedestrian, steps, corridor, bridleway/track/cycleway (si foot≠no),
      living_street, residential, unclassified, service, tertiary/secondary/primary y *_link,
    y excluye explícitamente foot=no y access=no.
    """
    
    # 'network_type="walk"' de OSMnx ya trae algo listo, pero en municipios pequeños puede dejar fuera categorías útiles.
    # Este filtro amplía el abanico (residential, unclassified, service,
    
    return (
        '["highway"~"footway|path|pedestrian|steps|corridor|living_street|residential|unclassified|'
        'service|tertiary|secondary|primary|tertiary_link|secondary_link|primary_link|cycleway|bridleway|track"]'
        '["foot"!~"no"]["access"!~"no"]'
    )

def build_or_load_walk_graph(limite: gpd.GeoDataFrame) -> nx.Graph:
    """
    Construye la red caminable con tres intentos:
      1) custom_filter peatonal,
      2) si vacío → network_type='walk',
      3) si vacío → network_type='all' (todas las vías) y se trata como caminable.

    Devuelve un grafo no dirigido, proyectado a EPSG:25830,
    con longitud y tiempo en segundos `time_s = length / 5 km/h`.
    """
    print("(5) Descargando red OSM…")
    poly = limite.to_crs(CRS_OSM).geometry.iloc[0]
    G = None
    fallback = None

    # 1) custom_filter
    try:
        G = _graph_from_polygon(
            poly, custom_filter=_pedestrian_custom_filter(),
            simplify=True, retain_all=True, clean_periphery=True, timeout=120
        )
        if G.number_of_edges() == 0:
            raise ValueError("Red vacía con custom_filter.")
    except Exception:
        G = None; fallback = "walk"

    # 2) walk
    if G is None:
        try:
            G = _graph_from_polygon(
                poly, network_type="walk", simplify=True, retain_all=True, clean_periphery=True, timeout=120
            )
            if G.number_of_edges() == 0:
                raise ValueError("Red vacía con network_type=walk.")
            print("   [FALLBACK] Red peatonal con network_type='walk'.")
            fallback = "walk"
        except Exception:
            G = None; fallback = "all"

    # 3) all (cualquier calle, tratada como caminable)
    if G is None:
        G = _graph_from_polygon(
            poly, network_type="all", simplify=True, retain_all=True, clean_periphery=True, timeout=120
        )
        print("   [FALLBACK] Red con network_type='all' (todas las calles) → tratada como caminable.")
        fallback = "all"

    # Proyección + atributos de coste temporal
    
    # Proyección a CRS métrico (metros) para medir longitudes y hacer buffers
    G = ox.project_graph(G, to_crs=CRS_WORK)
    
    # Aseguramos longitudes y calculamos el coste temporal (segundos)
    _add_edge_lengths(G)
    for *_e, d in G.edges(keys=True, data=True):
        d["time_s"] = d.get("length", 0.0) / WALK_SPEED_MPS

    # Red no dirigida (lógica para desplazamientos peatonales)
    G = _to_undirected(G)


    # Mensaje final indicando el tipo de red que terminó usándose
    if fallback == "walk":
        print("   >>> Fallback usado: walk.")
    elif fallback == "all":
        print("   >>> Fallback usado: all (todas las calles caminables).")
    return G
# %%
# ---------------------------------------------------------------------
# (5) POIs: OSM + BTN (prioridad BTN) y deduplicación
# ---------------------------------------------------------------------
def fetch_osm_pois(limite: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    """
    Descarga desde OSM los POIs por tags:
      - centro: amenity=community_centre | arts_centre
      - biblioteca: amenity=library
      - teatro: amenity=theatre
      - museo: tourism=museum
    Convierte a puntos si no lo son y recorta al municipio.
    """
    print("(6) Descargando POIs OSM…")
    
    # El polígono del municipio debe estar en WGS84 para la consulta OSM
    poly = limite.to_crs(CRS_OSM).geometry.iloc[0]
    
    # Definimos las búsquedas por servicio (puedes ampliar fácilmente)
    tags = {
        "centro":     [{"amenity": "community_centre"}, {"amenity": "arts_centre"}],
        "biblioteca": [{"amenity": "library"}],
        "teatro":     [{"amenity": "theatre"}],
        "museo":      [{"tourism": "museum"}],
    }
    
    frames = []
    
    # Ejecutamos una consulta por servicio
    for key, query in tags.items():
        try:
            ox_tags = {k: v for d in query for k, v in d.items()}
            
            # Descarga de geometrías que cumplen las condiciones dentro de 'poly'
            g = ox.geometries_from_polygon(poly, tags=ox_tags)
            
            # Si no hay nada para este servicio, pasamos al siguiente
            if g.empty: continue
        
            # Volvemos al CRS de trabajo (en metros) para análisis posteriores
            g = g.to_crs(CRS_WORK)
            
            # Uniformizamos geometría: si no son puntos, generamos uno interno
            if not g.geom_type.isin(["Point","MultiPoint"]).all():
                g = g.copy(); g["geometry"] = g.geometry.representative_point()
            g["servicio"] = key
            frames.append(g[["servicio","geometry"]])
        except Exception as e:
            print(f"   Aviso OSM ({key}):", e)
            
    # Si ninguna categoría devolvió datos, regresamos un GDF vacío        
    if not frames:
        print("   OSM: sin resultados.")
        return gpd.GeoDataFrame(columns=["servicio","geometry"], geometry="geometry", crs=CRS_WORK)
    
    # Concatenamos todo y recortamos al término (por si hay fugas mínimas)
    out = gpd.GeoDataFrame(pd.concat(frames, ignore_index=True), geometry="geometry", crs=CRS_WORK)
    return gpd.clip(out, limite)

def load_btn_pois(btn_dir: str, limite: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    """
    Lee SHPs del BTN (Granada) y etiqueta filas por palabras clave en cualquier
    campo de texto: biblioteca, centro cultural/cívico/casa de cultura, teatro/auditorio,
    museo/patrimonio/interpretación.
    Convierte a puntos y recorta al municipio.
    """
    print("(7) Leyendo/categorizando BTN Cultura y Ocio…")
    shp_files = [os.path.join(btn_dir, f) for f in os.listdir(btn_dir) if f.lower().endswith(".shp")]
    frames = []
    if not shp_files:
        print("   Aviso: no hay SHP en BTN_U_Granada_shp.")
        
        
    for shp in shp_files:
        try:
            # Carga del shapefile
            g = gpd.read_file(shp)
            if g.empty: continue
        
            #Asegurar CRS y pasar a CRS_WORK
            g = g.set_crs(g.crs or CRS_WORK).to_crs(CRS_WORK)
            text_cols = g.select_dtypes(include=["object"]).columns.tolist()
            g["__txt__"] = g[text_cols].apply(
                lambda r: " ".join([str(v) for v in r.values if isinstance(v, str)]).lower(), axis=1
            ) if text_cols else ""
            # Palabras clave por servicio
            conds = {
                "biblioteca": ["biblioteca", "library"],
                "centro":     ["centro cultural", "centro civico", "casa de la cultura", "arts centre", "cívico", "civico"],
                "teatro":     ["teatro", "auditorio", "auditorium"],
                "museo":      ["museo", "museum", "patrimonio", "interpretacion"],
            }
            rows = []
            for _, row in g.iterrows():
                txt = row["__txt__"]; label = None
                for serv, kws in conds.items():
                    # “Cae” en el primer servicio cuya keyword aparezca
                    if any(kw in txt for kw in kws): label = serv; break
                if label:
                    geom = row.geometry
                    if geom is None or geom.is_empty: continue
                    if geom.geom_type not in ("Point","MultiPoint"):
                        # Geometría: si no es punto, generamos un interior representativo
                        geom = geom.representative_point()
                    rows.append((label, geom))
            
            # Añadimos a la lista si hemos encontrado algo en esta capa
            if rows:
                frames.append(gpd.GeoDataFrame(rows, columns=["servicio","geometry"], geometry="geometry", crs=CRS_WORK))
        except Exception as e:
            print("   Aviso BTN:", shp, "->", e)
    if not frames:
        # Si no hubo coincidencias en ninguna capa, devolvemos un GDF vacío
        print("   BTN: sin coincidencias claras.")
        return gpd.GeoDataFrame(columns=["servicio","geometry"], geometry="geometry", crs=CRS_WORK)
    
    # Concatenamos todo y recortamos al municipio (por seguridad)
    out = gpd.GeoDataFrame(pd.concat(frames, ignore_index=True), geometry="geometry", crs=CRS_WORK)
    return gpd.clip(out, limite)

def merge_pois(btn: gpd.GeoDataFrame, osm: gpd.GeoDataFrame, limite: gpd.GeoDataFrame,
               dedup_dist: float = 15.0) -> gpd.GeoDataFrame:
    """
    Funde BTN (prioridad) + OSM y deduplica por servicio si distancia < 15 m,
    para evitar duplicidades del mismo recurso en ambas fuentes.
    """
    print("(8) Fusionando POIs BTN + OSM con deduplicación…")
    all_pois = pd.concat([btn, osm], ignore_index=True) if (not btn.empty or not osm.empty) else \
               gpd.GeoDataFrame(columns=["servicio","geometry"], geometry="geometry", crs=CRS_WORK)
    if all_pois.empty:
        print("   SIN POIs en ambas fuentes.")
        return all_pois

    # Clip al municipio (evita “fugas” por errores de reproyección o geometrías raras)
    all_pois = gpd.clip(gpd.GeoDataFrame(all_pois, geometry="geometry", crs=CRS_WORK), limite)

    out_rows = []
    for serv, sub in all_pois.groupby("servicio"):
        sub = sub.reset_index(drop=True)
        try:
            # Índice espacial STRtree: muy eficiente para vecindad geométrica
            from shapely.strtree import STRtree
            geoms = list(sub.geometry.values); tree = STRtree(geoms)
            visited = set()
            for i, geom in enumerate(geoms):
                if i in visited: continue
                near = tree.query(geom.buffer(dedup_dist))
                idxs = [geoms.index(g) for g in near]
                chosen = min(idxs, key=lambda j: geom.distance(geoms[j]))
                visited.update(idxs); out_rows.append((serv, geoms[chosen]))
        except Exception:
            # Fallback: deduplicación simple por coordenada redondeada
            sub["x"] = sub.geometry.x.round(3); sub["y"] = sub.geometry.y.round(3)
            sub = sub.drop_duplicates(subset=["x","y"])
            for _, r in sub.iterrows(): out_rows.append((serv, r.geometry))

    out = gpd.GeoDataFrame(out_rows, columns=["servicio","geometry"], geometry="geometry", crs=CRS_WORK)
    print(f"   → {len(out)} POIs finales tras deduplicación.")
    return out
# %%
# ---------------------------------------------------------------------
# (6) ACCESIBILIDAD: tiempos y A_j
# ---------------------------------------------------------------------
def _ox_nearest_series(G: nx.Graph, gdf: gpd.GeoDataFrame) -> pd.Series:
    """Devuelve Serie(index=gdf.index) con el id de nodo OSM más cercano por punto."""
    # Garantiza que todas las geometrías sean puntos (para poder buscar nodo más cercano).
    pts = ensure_points(gdf)
    return pd.Series(_nearest_nodes(G, pts.geometry.x.tolist(), pts.geometry.y.tolist()), index=pts.index)

def componentwise_times(G: nx.Graph, dest_nodes: List[int], weight: str = "time_s") -> Dict[int, float]:
    """
    Dijkstra multi-origen por componente de la red.
    ¿Por qué? Si hay islas de red sin destinos, no asignamos tiempos infinitos:
    simplemente no contabilizamos esos nodos (más realista).
    """
    times: Dict[int, float] = {}
    if not dest_nodes: return times
    for comp in nx.connected_components(G):
        comp_set = set(comp)
        comp_dests = [n for n in dest_nodes if n in comp_set]
        if not comp_dests:  # componente sin destinos → ignoramos
            continue
        H = G.subgraph(comp_set)
        lengths = nx.multi_source_dijkstra_path_length(H, sources=comp_dests, weight=weight)
        times.update(lengths)
    return times

def compute_Aj(pop_pts: gpd.GeoDataFrame, G: nx.Graph, pois: gpd.GeoDataFrame,
               servicio: str, T_min: float):
    """
    Calcula A_j para un servicio:
      A_j = Σ p_i * max(0,1 - t_i/T) / Σ p_i, con t_i en minutos (mejor destino).
    Devuelve: (A_j, serie t_i_min, cobertura_% con t≤T).
    """
    sub = pois[pois["servicio"] == servicio]
    if sub.empty:
        print(f"   {servicio}: SIN POIs → A_j = 0")
        return 0.0, pd.Series(index=pop_pts.index, dtype=float), 0.0

    dest_nodes = _ox_nearest_series(G, sub).tolist()
    times_s = componentwise_times(G, dest_nodes, weight="time_s")
    if not times_s:
        print(f"   {servicio}: destinos desconectados o red vacía → A_j = 0")
        return 0.0, pd.Series(index=pop_pts.index, dtype=float), 0.0

    pop_nodes = _ox_nearest_series(G, pop_pts).tolist()
    tmin = pd.Series([(times_s.get(nid, np.inf) / 60.0) for nid in pop_nodes], index=pop_pts.index, dtype=float)

    T = float(T_min)
    gfun = (1.0 - tmin / T).clip(lower=0.0, upper=1.0)
    p = pop_pts["Total"].astype(float)
    denom = p.sum()
    Aj = float((p * gfun).sum() / denom) if denom > 0 else 0.0
    cobertura = float((p[tmin <= T].sum() / denom) * 100.0) if denom > 0 else 0.0
    print(f"   {servicio}: A_j={Aj:.3f} | Cobertura poblacional (t≤{T:.0f}'): {cobertura:.1f}% | POIs={len(sub)}")
    return Aj, tmin, cobertura
# %%
# ---------------------------------------------------------------------
# (7) ISÓCRONAS: polígono ≤T, bandas (7 niveles) y informe de cobertura
# ---------------------------------------------------------------------
def _subgraph_within_T(G: nx.Graph, times_s: Dict[int, float], T_min: float) -> nx.Graph:
    """Subgrafo con nodos cuya distancia-tiempo ≤ T (min).
    G : nx.Graph
    Grafo de calles (ya proyectado y no dirigido)."""
    
    # Convertimos minutos → segundos para comparar con `times_s`.
    T_s = T_min * 60.0
    
    # Seleccionamos los nodos cuyo tiempo es ≤ T_s y hacemos un subgrafo copia
    return G.subgraph([n for n, t in times_s.items() if t <= T_s]).copy()

def _edges_to_lines(g: nx.Graph) -> List[LineString]:
    """
    Convierte aristas del grafo a geometrías LineString:
    - Usa 'geometry' si existe.
    - Si no, crea un segmento entre coordenadas de los nodos (x,y).
    """
    lines = []
    for u, v, data in g.edges(data=True):
        geom = data.get("geometry")
        if geom is None or getattr(geom, "is_empty", False):
            x1, y1 = g.nodes[u]["x"], g.nodes[u]["y"]; x2, y2 = g.nodes[v]["x"], g.nodes[v]["y"]
            geom = LineString([(x1, y1), (x2, y2)])
        lines.append(geom)
    return lines

def isochrone_polygon_with_report(G: nx.Graph, limite: gpd.GeoDataFrame,
                                  dest_nodes: List[int], T_min: float):
    """
    Devuelve:
      - GeoDataFrame (isócrona t≤T) clipada al municipio.
      - Informe {'method', 'coverage', 'reason'} para explicar por qué
        no cubre todo el término (normal en accesibilidad):
        * 'none'            → sin POIs.
        * 'euclidean'       → no hay tiempos de red (islas/datos vacíos) → buffer circular T·v.
        * 'network'         → subgrafo alcanzable; si no cubre 100%, suele ser por T insuficiente
                               o componentes de red sin destinos.

    Importante: las isócronas miden lo alcanzable en T minutos, no
    “todo el municipio”. Lo esperable es NO cubrir 100% salvo T muy grande.
    """
    area_muni = float(limite.geometry.area.sum())
    
    # Caso 1: no hay destinos → no hay isócrona
    if not dest_nodes:
        iso = gpd.GeoDataFrame(columns=["nivel","geometry"], crs=CRS_WORK)
        report = dict(method="none", coverage=0.0, reason="Sin POIs: no hay focos para generar isócronas.")
        return iso, report

    # Calculamos tiempos (segundos) desde destinos a todos los nodos alcanzables
    times = componentwise_times(G, dest_nodes, weight="time_s")
    
    # Caso 2: si no hay tiempos, usamos fallback euclídeo
    if not times:
        # Fallback euclídeo: círculos de radio r = T·v (aprox) en torno a destinos
        # r = T (min) * 60 (s/min) * velocidad (m/s)
        r = T_min * 60.0 * WALK_SPEED_MPS
        poly = unary_union([Point(G.nodes[n]["x"], G.nodes[n]["y"]).buffer(r) for n in dest_nodes])
        
        # Recorte al municipio (no queremos polígonos fuera del término)
        iso = gpd.clip(gpd.GeoDataFrame({"nivel":[T_min], "geometry":[poly]}, crs=CRS_WORK), limite)
        cov = float(iso.geometry.area.sum() / area_muni) if not iso.empty else 0.0
        return iso, dict(method="euclidean", coverage=cov,
                         reason="Red sin tiempos (islas o datos vacíos). Se usa fallback euclídeo (aprox).")

    sub = _subgraph_within_T(G, times, T_min)
    
    # Caso 3: hay tiempos → subgrafo alcanzable en T
    if sub.number_of_edges() == 0:
        # No hay aristas alcanzables en T (T muy bajo o destinos aislados)
        r = T_min * 60.0 * WALK_SPEED_MPS
        poly = unary_union([Point(G.nodes[n]["x"], G.nodes[n]["y"]).buffer(r) for n in dest_nodes])
        iso = gpd.clip(gpd.GeoDataFrame({"nivel":[T_min], "geometry":[poly]}, crs=CRS_WORK), limite)
        cov = float(iso.geometry.area.sum() / area_muni) if not iso.empty else 0.0
        return iso, dict(method="euclidean", coverage=cov,
                         reason="Subgrafo vacío con t≤T: T muy bajo o destinos en islas. Fallback euclídeo.")

    merged = unary_union(_edges_to_lines(sub))
    poly   = gpd.GeoSeries(merged, crs=CRS_WORK).buffer(ISO_BUFFER_M).unary_union
    # Recortamos la isócrona al término municipal
    iso    = gpd.clip(gpd.GeoDataFrame({"nivel":[T_min], "geometry":[poly]}, crs=CRS_WORK), limite)
    cov    = float(iso.geometry.area.sum() / area_muni) if not iso.empty else 0.0

    # Motivo de no cobertura total (~100%) — lo normal por accesibilidad
    reason = ""
    if cov < 0.999:
        comps = list(nx.connected_components(G))
        comps_without_dest = sum(1 for comp in comps if all(n not in set(dest_nodes) for n in comp))
        if comps_without_dest > 0:
            reason += f"{comps_without_dest} componente(s) sin destinos (islas OSM). "
        reason += ("El umbral T limita el alcance: las isócronas representan lo alcanzable "
                   "en T minutos, no el 100% del término salvo T muy grande.")
    return iso, dict(method="network", coverage=cov, reason=reason or "Cobertura condicionada por T.")

def isochrone_bands(G: nx.Graph, limite: gpd.GeoDataFrame, dest_nodes: List[int], T_min: float) -> gpd.GeoDataFrame:
    """
    Genera 7 bandas: [T/3, 2T/3, T, 1.5T, 2T, 2.5T, 3T].
    Cada banda es la diferencia entre la isócrona acumulada actual y la anterior.
    """
    levels = [T_min * f for f in BAND_LEVELS_FACTOR]
    polys, prev = [], None
    for L in levels:
        iso = isochrone_polygon_with_report(G, limite, dest_nodes, L)[0].geometry.unary_union
        geom = iso if prev is None else iso.difference(prev)
        polys.append((L, geom)); prev = iso
    return gpd.GeoDataFrame(polys, columns=["nivel","geometry"], crs=CRS_WORK)
# %%
# ---------------------------------------------------------------------
# (8) CARTOGRAFÍA: escala, norte, inset y leyenda con tiempos por banda
# ---------------------------------------------------------------------
def _nice_125(x: float) -> float:
    """Redondeo agradable a {1,2,5}·10^n para la barra de escala."""
    # Permite que se genere una escala proporcional al mapa que se representa
    if x <= 0: return 0
    import math
    p = 10 ** math.floor(math.log10(x))
    n = x / p
    n = 1 if n < 1.5 else (2 if n < 3.5 else (5 if n < 7.5 else 10))
    return n * p

def add_scalebar(ax, length_m: float | None = None, loc=(0.1, 0.07), lw=3, text_kwargs=None):
    """Barra de escala en metros proporcional al zoom (CRS en metros)."""
    if text_kwargs is None:
        text_kwargs = dict(ha="center", va="bottom", fontsize=9, color="black")
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
    width, height = x1-x0, y1-y0
    if width <= 0 or height <= 0: return
    if length_m is None: length_m = _nice_125(width/5.0)
    X = x0 + loc[0]*width; Y = y0 + loc[1]*height
    ax.plot([X, X+length_m], [Y, Y], color="black", linewidth=lw, solid_capstyle="butt")
    ax.plot([X, X], [Y-height*0.005, Y+height*0.005], color="black", linewidth=lw)
    ax.plot([X+length_m, X+length_m], [Y-height*0.005, Y+height*0.005], color="black", linewidth=lw)
    label = f"{int(length_m)} m" if length_m < 1000 else f"{length_m/1000:.1f} km"
    ax.text(X + length_m/2, Y + height*0.01, label, **text_kwargs)

def add_north_arrow(ax, loc=(0.95, 0.15), size=0.08):
    """Flecha de norte en coordenadas del eje (posición relativa)."""
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
    width, height = x1-x0, y1-y0
    X = x0 + loc[0]*width; Y = y0 + loc[1]*height
    ax.annotate("N", xy=(X, Y+height*size), xytext=(X, Y),
                arrowprops=dict(facecolor="black", width=3, headwidth=10),
                ha="center", va="center", fontsize=9, color="black")

def _service_band_colors(service: str) -> List[str]:
    """Devuelve 7 colores (claro→oscuro) para el servicio dado."""
    # Si quisieras generar desde colormap: cm.get_cmap("Reds")(linspace...), etc.
    return SERVICE_CMAP.get(service, ["#dddddd"]*7)

def _legend_handles_with_times(present_services: List[str]) -> List:
    """
    Crea la leyenda completa: para cada servicio presente (con POIs),
    añade 7 parches (uno por banda) indicando el tiempo máximo (en min)
    de esa banda, y un símbolo para los POIs.
    """
    handles = []
    for k in present_services:
        T = UMBRAL_MIN[k]
        levels = [T*f for f in BAND_LEVELS_FACTOR]
        shades = _service_band_colors(k)
        for nivel, col in zip(levels, shades):
            handles.append(Patch(facecolor=col, edgecolor=col, alpha=0.6,
                                 label=f"{k.capitalize()} ≤ {nivel:.0f} min"))
        handles.append(
            Line2D([0], [0], marker="o", color="w", label=f"POI {k.capitalize()}",
                   markerfacecolor=shades[-1], markersize=7)
        )
    return handles

def _bbox_of_interest(limite: gpd.GeoDataFrame, pois: gpd.GeoDataFrame, iso_dict: dict):
    """
    Caja de zoom (inset): usa preferentemente la unión de isócronas,
    si no hay → POIs, y si tampoco → límite municipal. Añade margen 15%.
    """
    geom = None
    try:
        geoms = [iso.geometry.unary_union for iso in iso_dict.values() if iso is not None and not iso.empty]
        if geoms:
            from shapely.ops import unary_union as _uu
            geom = _uu(geoms)
    except Exception:
        geom = None
    if geom is None or geom.is_empty:
        geom = (pois.geometry.unary_union if pois is not None and not pois.empty else limite.geometry.unary_union)
    minx, miny, maxx, maxy = geom.bounds
    dx, dy = (maxx-minx)*0.15, (maxy-miny)*0.15
    return (minx-dx, maxx+dx, miny-dy, maxy+dy)
# %%
# ---------------------------------------------------------------------
# (9) GUARDADO DE SALIDAS (GPKG / CSV / PNGs)
# ---------------------------------------------------------------------
def _save_layer(gdf: gpd.GeoDataFrame, layer: str, gpkg: str) -> None:
    """Guarda una capa en GPKG (si hay datos)."""
    if gdf is None or gdf.empty: return
    gdf.to_file(gpkg, layer=layer, driver="GPKG")
    

def save_outputs(limite, pois, iso_por_serv, bandas_por_serv, resultados_df):
    """
    Escribe:
      - GeoPackage con: limite, pois, isocrona_<servicio>, isocronas_bandas_<servicio>
      - CSV con A_j por servicio + fila 'IACP'
      - PNG general y PNG por servicio (solo si hay POIs).
    DISEÑO CARTOGRÁFICO (pedidos):
      • Norte:     esquina superior derecha.
      • Leyenda:   esquina superior izquierda.
      • Escala:    bien a la izquierda y baja para no estorbar.
      • Inset:     en la parte baja derecha, desplazado un poco más a la derecha.
    """
    print("(11) Guardando salidas (GPKG/CSV/PNGs)…")

    # GPKG limpio
    if os.path.exists(GPKG_PATH):
        try: os.remove(GPKG_PATH)
        except Exception: pass
    _save_layer(limite, "limite", GPKG_PATH)
    _save_layer(pois, "pois", GPKG_PATH)
    for k, iso in iso_por_serv.items():
        _save_layer(iso, f"isocrona_{k}", GPKG_PATH)
    for k, b in bandas_por_serv.items():
        _save_layer(b, f"isocronas_bandas_{k}", GPKG_PATH)

    # CSV de resultados
    resultados_df.to_csv(CSV_OUT, index=False, encoding="utf-8-sig")

    # Servicios presentes (para mapa/leyenda)
    present_services = sorted([k for k in UMBRAL_MIN if not pois.empty and not pois[pois["servicio"] == k].empty])
    if not present_services:
        print("   No hay servicios con POIs: no se generan PNGs.")
        return

    # ====== MAPA GENERAL ======
    fig, ax = plt.subplots(1, 1, figsize=(11, 11), dpi=160)# Se establece el tamaño y la resolución de salida de la imagen que contiene el mapa
    # Supone una imagen de 11x11 cm y con una resolución de 160 puntos por pulgada (dots per inch/dpi)
    limite.boundary.plot(ax=ax, linewidth=1.0, color="black")

    # Bandas (7) y POIs
    for k in present_services:
        b = bandas_por_serv.get(k)
        if b is not None and not b.empty:
            b = b.sort_values("nivel")
            shades = _service_band_colors(k)
            for (_, row), col in zip(b.iterrows(), shades):
                gpd.GeoDataFrame(geometry=[row.geometry], crs=CRS_WORK).plot(
                    ax=ax, facecolor=col, edgecolor=col, alpha=0.45
                )
        sub = pois[pois["servicio"] == k]
        if not sub.empty:
            sub.plot(ax=ax, markersize=18, color=_service_band_colors(k)[-1])

    ax.set_title("Íllora – Isócronas peatonales", fontsize=12)
    ax.set_axis_off()

    # --- Posicionamiento solicitado ---
    # Escala: zona inferior izquierda (loc=(x_frac, y_frac) en coordenadas del eje)
    add_scalebar(ax, loc=(0.02, 0.05))
    
    # Norte: esquina superior derecha (x≈0.97, y≈0.92)
    add_north_arrow(ax, loc=(0.97, 0.92))

    # Leyenda: parte superior izquierda. MUESTRA TODOS los servicios presentes
    # (cada uno con sus 7 bandas y su símbolo de POI).
    handles = _legend_handles_with_times(present_services)
    leg = ax.legend(
        handles=handles,
        loc="upper left",
        bbox_to_anchor=(-0.15, 1.02),
        bbox_transform=ax.transAxes,  # usa coords relativas del eje (0–1)
        fontsize=11,       # más grande = mejor legibilidad
        frameon=True,
        handlelength=2.7,  # longitud de las muestras de color
        handletextpad=0.9, # separación color–texto
        labelspacing=0.6,  # separación vertical entre líneas
        borderpad=0.9      # margen interior del cuadro
    )
    if leg:
        leg.get_frame().set_alpha(0.9)   # fondo semitransparente
        leg.get_frame().set_linewidth(0.8)    
        
        # Inset (zoom) desplazado un poco a la derecha:
        #  - Usamos bbox_to_anchor con loc='lower left' para “anclar” el inset fuera del centro del eje
        #    (x=0.70 desplaza hacia la derecha respecto al eje; y=0.02 lo mantiene bajo).
        minx, maxx, miny, maxy = _bbox_of_interest(limite, pois, iso_por_serv)
        axins = inset_axes(
            ax,
            width="32%", height="32%",
            loc="lower left",
            bbox_to_anchor=(0.70, 0.02, 1, 1),   # <- más a la derecha que el 'lower right' por defecto
            bbox_transform=ax.transAxes,
            borderpad=0.2
        )
    limite.boundary.plot(ax=axins, linewidth=0.8, color="black")
    for k in present_services:
        b = bandas_por_serv.get(k)
        if b is not None and not b.empty:
            b = b.sort_values("nivel")
            shades = _service_band_colors(k)
            for (_, row), col in zip(b.iterrows(), shades):
                gpd.GeoDataFrame(geometry=[row.geometry], crs=CRS_WORK).plot(
                    ax=axins, facecolor=col, edgecolor=col, alpha=0.45
                )
        pois[pois["servicio"] == k].plot(ax=axins, markersize=12, color=_service_band_colors(k)[-1])
    axins.set_xlim(minx, maxx); axins.set_ylim(miny, maxy)
    axins.set_xticks([]); axins.set_yticks([]); axins.set_title("Zoom", fontsize=9)
    add_scalebar(axins, loc=(0.14, 0.08))  # escala del inset

    fig.tight_layout()
    fig.savefig(PNG_GENERAL)
    plt.close(fig)

    # ====== MAPAS POR SERVICIO ======
    for k in present_services:
        fig, ax = plt.subplots(1, 1, figsize=(11, 11), dpi=160)# Se establece el tamaño y la resolución de salida de la imagen que contiene el mapa
        # Supone una imagen de 11x11 cm y con una resolución de 160 puntos por pulgada (dots per inch/dpi)
        limite.boundary.plot(ax=ax, linewidth=1.0, color="black")# Se establece que el mapa tenga una linea limite negra
        b = bandas_por_serv.get(k)
        if b is not None and not b.empty:
            b = b.sort_values("nivel")
            shades = _service_band_colors(k)
            for (_, row), col in zip(b.iterrows(), shades):
                gpd.GeoDataFrame(geometry=[row.geometry], crs=CRS_WORK).plot(
                    ax=ax, facecolor=col, edgecolor=col, alpha=0.45
                )
        sub = pois[pois["servicio"] == k]
        if not sub.empty:
            sub.plot(ax=ax, markersize=20, color=_service_band_colors(k)[-1])

        ax.set_title(f"Íllora – {k.capitalize()}", fontsize=12)
        ax.set_axis_off()

        # Misma lógica de posiciones que en el general:
        add_scalebar(ax, loc=(0.02, 0.05))
        add_north_arrow(ax, loc=(0.97, 0.92))
        
        leg = ax.legend(
        handles=_legend_handles_with_times([k]), 
        loc="upper left", 
        fontsize=11,               
        frameon=True, 
        handlelength=2.5,          # longitud de la muestra de color
        handletextpad=0.8,         # separación entre color y texto
        labelspacing=0.6           # separación vertical entre ítems
        )
        
        if leg: leg.get_frame().set_alpha(0.9)

        # Inset más hacia la derecha para el servicio y que se vea el mapa general: 
        bbox_iso = {k: bandas_por_serv.get(k)}
        minx, maxx, miny, maxy = _bbox_of_interest(limite, sub, bbox_iso)
        axins = inset_axes(
            ax,
            width="32%", height="32%",
            loc="lower left",
            bbox_to_anchor=(0.70, 0.02, 1, 1),
            bbox_transform=ax.transAxes,
            borderpad=0.2
        )
        limite.boundary.plot(ax=axins, linewidth=0.8, color="black")
        if b is not None and not b.empty:
            for (_, row), col in zip(b.iterrows(), _service_band_colors(k)):
                gpd.GeoDataFrame(geometry=[row.geometry], crs=CRS_WORK).plot(
                    ax=axins, facecolor=col, edgecolor=col, alpha=0.45
                )
        if not sub.empty:
            sub.plot(ax=axins, markersize=12, color=_service_band_colors(k)[-1])
        axins.set_xlim(minx, maxx); axins.set_ylim(miny, maxy)
        axins.set_xticks([]); axins.set_yticks([]); axins.set_title("Zoom", fontsize=9)
        add_scalebar(axins, loc=(0.14, 0.08))

        fig.tight_layout()
        fig.savefig(os.path.join(OUT_DIR, f"mapa_{k}.png"))
        plt.close(fig)

# %%
# ---------------------------------------------------------------------
# (10) PIPELINE PRINCIPAL
# ---------------------------------------------------------------------

"""
    Estructura general:
      1) Entrada de datos (población, secciones).
      2) Preparación del ámbito de estudio (límite municipal) y representación de población.
      3) Descarga/preparación de la red caminable (OSM) con mecanismos de “fallback”.
      4) Obtención/fusión de POIs desde BTN y OSM (y recorte al municipio).
      5) Cálculo de accesibilidad por servicio (A_j) y generación de isócronas/bandas.
      6) Cálculo del IACP global (combinación ponderada de A_j).
      7) Salidas: GPKG/CSV/PNGs.
"""

def run_pipeline():
    print("============================================================")
    print("IACP – Íllora (Granada) | Isócronas peatonales e indicador")
    print("============================================================")
    _ensure_dir(OUT_DIR)

    # (1) Población CSV
    pop_df = read_population_csv(CSV_POB)

    # (2) Secciones + límite municipal
    secc = load_sections(SECC_SHAPE)
    secc_muni, limite = subset_municipality(secc, CUMUN_OBJ)

    # (3) Puntos de población (weights por sección)
    #    Por cada sección, se obtiene un “representative_point” (siempre dentro del polígono).
    #    Estos puntos se usan como “demanda” ponderada por la columna Total.

    pop_pts = make_population_points(secc_muni, pop_df)

    # (4) Red peatonal con fallbacks
    G = build_or_load_walk_graph(limite)

    # (5) POIs BTN + OSM (deduplicación y recorte)
    #    - BTN (fuente cartográfica oficial): categorización por palabras clave.
    #    - OSM (colaborativa): por “tags” temáticos.
    #    Después se fusionan, se deduplican por cercanía y se recortan al municipio.
    btn = load_btn_pois(BTN_DIR, limite)
    osm = fetch_osm_pois(limite)
    pois = merge_pois(btn, osm, limite)
    
    
    #    Si no hay POIs para ningún servicio, lo avisamos, pero seguimos:
    #    (el pipeline producirá A_j=0 y mapas solo de límite municipal)

    if pois.empty:
        print("   Advertencia: no hay POIs de ningún servicio en el municipio.")

    # (6) Accesibilidad y A_j por servicio
    
    #    Para cada clave en UMBRAL_MIN (biblioteca/centro/teatro/museo) se calcula:
    #       • A_j (0–1): accesibilidad ponderada por población mediante la función decaimiento max(0, 1 - t/T).
    #       • tmin por punto de población (no se guarda aquí pero podría usarse para diagnósticos).
    #       • % de población bajo el umbral T (cobertura poblacional).
    #    Además, generamos:
    #       • Isócrona acumulada ≤T con un “informe de cobertura areal” (porcentaje de superficie municipal cubierta).
    #       • Las isocronasrequeridas: [T/3, 2T/3, T, 1.5T, 2T, 2.5T, 3T].
     
    resultados = []
    iso_por_serv, bandas_por_serv = {}, {}
    for serv, T in UMBRAL_MIN.items():
        Aj, tmin, cobertura = compute_Aj(pop_pts, G, pois, serv, T)
        
        #Se guarda un resumen por servicio (A_j, peso, % cobertura)
        resultados.append({"servicio": serv, "A_j": Aj, "peso": PESOS.get(serv, 0.0), "cobertura_pct": cobertura})
     
        # Si no hay POIs de este servicio, no se pueden generar isócronas/bandas.
        sub = pois[pois["servicio"] == serv]
        if sub.empty:
            print(f"   {serv}: SIN POIs → no se generan isócronas ni PNG individual.")
            iso_por_serv[serv] = gpd.GeoDataFrame(columns=["nivel","geometry","servicio"], crs=CRS_WORK)
            bandas_por_serv[serv] = gpd.GeoDataFrame(columns=["nivel","geometry","servicio"], crs=CRS_WORK)
            continue

        dest_nodes = _ox_nearest_series(G, sub).tolist()

        # Isócrona ≤T con informe de cobertura areal
        #      El informe menciona si NO se cubre todo el término (opcional el explicar por qué no se cubre todo el termino):
        #      Si se quiere saber por qué NO las razones pueden ser:
        #      umbral T insuficiente, componentes de red sin destinos, etc.

        iso, report = isochrone_polygon_with_report(G, limite, dest_nodes, T)
        iso["servicio"] = serv
        iso_por_serv[serv] = iso

        cov_pct = report["coverage"] * 100.0
        print(f"   {serv}: cobertura areal de la isócrona ≤T = {cov_pct:.1f}% (método: {report['method']}).")
        if cov_pct < 99.9:
            print("      → No cubre todo el término") 
            # Si nos interesase conocer porque no cubre todo el termino el print seria como la siguiente linea:
                #print("      → No cubre todo el término porque:", report["reason"])

        # Bandas o siocronas(7 niveles de distancia)
        b = isochrone_bands(G, limite, dest_nodes, T); b["servicio"] = serv
        bandas_por_serv[serv] = b

    # (7) IACP global (0–100) Se calcula el índice propuesto, distancia, cobertura... cuyo valor se añade al csv, que se exporta posteriormente.
    #    Se suman las contribuciones A_j * peso_j y se escala a 0–100.
    #    Se crea el DataFrame que se escribirá a CSV (incluimos una fila “IACP”).
    df_res = pd.DataFrame(resultados)
    df_res["contrib"] = df_res["A_j"] * df_res["peso"]
    iacp = 100.0 * df_res["contrib"].sum()  #Se define la variable que calcula el índice.Índice global en escala 0–100
    df_iacp = pd.DataFrame([{"servicio":"IACP", "A_j": iacp/100.0, "peso":1.0, "cobertura_pct": np.nan}])   # peso ficticio para la fila resumen 
    
    resultados_df = pd.concat([df_res[["servicio","A_j","peso","cobertura_pct"]], df_iacp], ignore_index=True)
    print(f"(10) IACP final (0–100): {iacp:.1f}")

    # (8) Guardar salidas
    save_outputs(limite, pois, iso_por_serv, bandas_por_serv, resultados_df)  # Solo se crean mapas por servicio si hay POIs (se vita “ruido”).

    print("------------------------------------------------------------")
    print("Listo. Salidas en:", OUT_DIR)
    print("Capas GPKG: limite, pois, isocrona_<servicio>, isocronas_bandas_<servicio>")
    print("CSV:", CSV_OUT)
    print("PNGs: mapa_isocronas.png + mapa_<servicio>.png (solo servicios con POIs)")
    print("------------------------------------------------------------")
# %%
# ---------------------------------------------------------------------
# (11) MAIN
# ---------------------------------------------------------------------
# Se ejecuta la función que hace que el código corra y se generen los resultados
def main():
    try:
        run_pipeline()
    except Exception as e:
        print("ERROR FATAL:", e)
        raise

if __name__ == "__main__":
    main()
