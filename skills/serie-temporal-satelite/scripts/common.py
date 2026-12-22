"""Utilitários compartilhados para geração de séries temporais Landsat/Sentinel-2."""

import json
import math
import pathlib
import threading
import xml.etree.ElementTree as ET
import zipfile

import requests
import shapefile
from pyproj import Transformer
from shapely.geometry import Polygon, MultiPolygon, shape, mapping
from shapely.ops import transform as shapely_transform, unary_union
from shapely.validation import make_valid

MPC_STAC_URL = "https://planetarycomputer.microsoft.com/api/stac/v1/search"
MPC_SIGN_URL = "https://planetarycomputer.microsoft.com/api/sas/v1/sign"
ES_STAC_URL = "https://earth-search.aws.element84.com/v1/search"

ALBERS_BRAZIL_EPSG = "EPSG:5880"  # SIRGAS 2000 / Brazil Polyconic (IBGE)

GDAL_ENV = {
    "GDAL_DISABLE_READDIR_ON_OPEN": "EMPTY_DIR",
    "CPL_VSIL_CURL_ALLOWED_EXTENSIONS": ".tif,.TIF",
    "GDAL_HTTP_MERGE_CONSECUTIVE_RANGES": "YES",
    "GDAL_HTTP_TIMEOUT": "30",
    "GDAL_HTTP_MAX_RETRY": "3",
    "GDAL_HTTP_RETRY_DELAY": "1",
    "AWS_NO_SIGN_REQUEST": "YES",
}

# Prioridade de meses (menor índice = maior preferência) por bioma brasileiro
BIOME_MONTH_PRIORITY = {
    "pampa": [11, 10, 12, 1, 2, 3, 9, 4, 8, 5, 7, 6],
    "cerrado": [7, 6, 8, 5, 9, 10, 4, 11, 3, 12, 2, 1],
    "amazonia": [8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 1, 2],
    "caatinga": [9, 8, 10, 7, 11, 6, 12, 5, 1, 4, 2, 3],
    "mata_atlantica": [7, 8, 6, 9, 5, 10, 4, 11, 3, 12, 2, 1],
    "pantanal": [8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 1, 2],
}

# Chander, Markham & Helder (2009) ESUN [W/(m2*sr*um)] fallback for MSS L1-L5 TOA
MSS_ESUN = {
    "landsat-1": {"4": 1823.0, "5": 1559.0, "6": 1276.0, "7": 880.1},
    "landsat-2": {"4": 1829.0, "5": 1539.0, "6": 1268.0, "7": 886.6},
    "landsat-3": {"4": 1839.0, "5": 1555.0, "6": 1291.0, "7": 887.9},
    "landsat-4": {"1": 1827.0, "2": 1569.0, "3": 1260.0, "4": 866.4},
    "landsat-5": {"1": 1824.0, "2": 1570.0, "3": 1249.0, "4": 853.4},
}

_token_lock = threading.Lock()
_container_tokens = {}


def make_dirs(out_dir: pathlib.Path) -> dict:
    paths = {
        "out": out_dir,
        "meta": out_dir / "_metadata",
        "vec": out_dir / "vetores",
        "tif_mss": out_dir / "geotiff" / "landsat_mss",
        "tif_ls": out_dir / "geotiff" / "landsat_l2",
        "tif_s2": out_dir / "geotiff" / "sentinel2",
        "prancha": out_dir / "pranchas",
        "prancha_mss": out_dir / "pranchas" / "landsat_mss",
        "prancha_ls": out_dir / "pranchas" / "landsat_l2",
        "prancha_s2": out_dir / "pranchas" / "sentinel2",
    }
    for p in paths.values():
        p.mkdir(parents=True, exist_ok=True)
    return paths


def detect_target_crs(lon: float, lat: float) -> str:
    """Detecta automaticamente SIRGAS 2000 / UTM no Brasil ou WGS84 UTM fora."""
    zone = int(math.floor((lon + 180.0) / 6.0)) + 1
    in_brazil = (-74.5 <= lon <= -32.0) and (-34.5 <= lat <= 5.5)
    if in_brazil:
        epsg = (31960 + zone) if lat < 0 else (31954 + zone)
    else:
        epsg = (32700 + zone) if lat < 0 else (32600 + zone)
    return f"EPSG:{epsg}"


def guess_biome(lon: float, lat: float) -> str:
    """Heurística geográfica simples — sempre registrar no log e permitir override."""
    if lat <= -28.0:
        return "pampa"
    if lat >= -10.5 and lon <= -48.0:
        return "amazonia"
    if -22.5 <= lat <= -16.0 and lon <= -54.5:
        return "pantanal"
    if lat >= -17.0 and lon >= -45.5:
        return "caatinga"
    if lat >= -24.5 and -60.5 <= lon <= -44.0:
        return "cerrado"
    return "mata_atlantica"


def _repair(g):
    if g is None or g.is_empty:
        return g
    if not g.is_valid:
        g = make_valid(g)
    if g.geom_type == "GeometryCollection":
        polys = [p for p in g.geoms if p.geom_type in ("Polygon", "MultiPolygon")]
        return unary_union(polys) if polys else g
    return g


def _parse_kml_bytes(data: bytes) -> tuple[list, list]:
    """Extrai polígonos (2D lon/lat) e propriedades SimpleData de KML."""
    root = ET.fromstring(data)
    geoms, props_list = [], []
    # Match ignoring XML namespace
    def local(tag):
        return tag.split("}", 1)[-1] if "}" in tag else tag

    for pm in root.iter():
        if local(pm.tag) != "Placemark":
            continue
        props = {}
        for el in pm.iter():
            t = local(el.tag)
            if t == "SimpleData" and el.attrib.get("name"):
                props[el.attrib["name"]] = (el.text or "").strip()
            elif t == "name" and "name" not in props and el.text:
                props["name"] = el.text.strip()
        pm_polys = []
        for poly_el in pm.iter():
            if local(poly_el.tag) != "Polygon":
                continue
            outer = None
            inners = []
            for child in poly_el:
                ct = local(child.tag)
                if ct == "outerBoundaryIs":
                    for sub in child.iter():
                        if local(sub.tag) == "coordinates" and sub.text:
                            pts = [(float(c.split(",")[0]), float(c.split(",")[1]))
                                   for c in sub.text.strip().split() if "," in c]
                            if len(pts) >= 3:
                                outer = pts
                elif ct == "innerBoundaryIs":
                    for sub in child.iter():
                        if local(sub.tag) == "coordinates" and sub.text:
                            pts = [(float(c.split(",")[0]), float(c.split(",")[1]))
                                   for c in sub.text.strip().split() if "," in c]
                            if len(pts) >= 3:
                                inners.append(pts)
            if outer:
                pm_polys.append(_repair(Polygon(outer, inners)))
        if pm_polys:
            g = pm_polys[0] if len(pm_polys) == 1 else unary_union(pm_polys)
            geoms.append(g)
            props_list.append(props)
    return geoms, props_list


def _detect_shp_crs(shp_path: pathlib.Path) -> str:
    prj = shp_path.with_suffix(".prj")
    if prj.exists():
        txt = prj.read_text(encoding="utf-8", errors="ignore")
        from pyproj import CRS
        try:
            c = CRS.from_wkt(txt)
            epsg = c.to_epsg()
            return f"EPSG:{epsg}" if epsg else c.to_string()
        except Exception:
            return txt
    return "EPSG:4326"


def read_vector_features(path: pathlib.Path) -> tuple[list[dict], str]:
    """Lê polígonos de .kml, .kmz, .shp ou .geojson/.json e retorna em EPSG:4326."""
    ext = path.suffix.lower()
    raw_feats = []
    src_crs = "EPSG:4326"

    if ext == ".kml":
        geoms, plist = _parse_kml_bytes(path.read_bytes())
        raw_feats = [{"geom": g, "props": p} for g, p in zip(geoms, plist)]
    elif ext == ".kmz":
        with zipfile.ZipFile(path) as z:
            kmls = [n for n in z.namelist() if n.lower().endswith(".kml")]
            if not kmls:
                raise ValueError(f"KMZ sem arquivo .kml interno: {path}")
            geoms, plist = _parse_kml_bytes(z.read(kmls[0]))
            raw_feats = [{"geom": g, "props": p} for g, p in zip(geoms, plist)]
    elif ext == ".shp":
        src_crs = _detect_shp_crs(path)
        sf = shapefile.Reader(str(path), encoding="utf-8", encodingErrors="replace")
        fields = [f[0] for f in sf.fields[1:]]
        for sr in sf.shapeRecords():
            g = _repair(shape(sr.shape.__geo_interface__))
            if g and not g.is_empty:
                props = {k: (v.isoformat() if hasattr(v, "isoformat") else v)
                         for k, v in zip(fields, sr.record)}
                raw_feats.append({"geom": g, "props": props})
    elif ext in (".geojson", ".json"):
        data = json.loads(path.read_text(encoding="utf-8"))
        if data.get("crs", {}).get("properties", {}).get("name"):
            nm = data["crs"]["properties"]["name"]
            if "EPSG::" in nm:
                src_crs = "EPSG:" + nm.split("EPSG::")[-1]
            elif "EPSG:" in nm:
                src_crs = nm
        for ft in data.get("features", []):
            g = _repair(shape(ft["geometry"]))
            if g and not g.is_empty:
                raw_feats.append({"geom": g, "props": ft.get("properties") or {}})
    else:
        raise ValueError(f"Formato vetorial não suportado: {ext} (use .kml, .kmz, .shp ou .geojson)")

    if not raw_feats:
        raise ValueError(f"Nenhum polígono encontrado em {path}")

    if src_crs not in ("EPSG:4326", "urn:ogc:def:crs:OGC:1.3:CRS84"):
        tr = Transformer.from_crs(src_crs, "EPSG:4326", always_xy=True).transform
        for ft in raw_feats:
            ft["geom"] = _repair(shapely_transform(tr, ft["geom"]))

    # Strip Z coordinates if present
    def drop_z(g):
        if g.has_z:
            return shapely_transform(lambda x, y, z=None: (x, y), g)
        return g

    for ft in raw_feats:
        ft["geom"] = drop_z(ft["geom"])
    return raw_feats, src_crs


def load_property(imovel_path: str | None = None, lat: float | None = None,
                  lon: float | None = None, raio_m: float = 1000.0,
                  epsg_override: str | None = None) -> dict:
    """Retorna metadados e geometria do imóvel em EPSG:4326 e no CRS métrico alvo."""
    if imovel_path:
        p = pathlib.Path(imovel_path)
        feats, src_crs = read_vector_features(p)
        poly_wgs = _repair(unary_union([f["geom"] for f in feats]))
        props = feats[0]["props"] if feats else {}
        label = (props.get("cod_imovel") or props.get("name") or p.stem)
    elif lat is not None and lon is not None:
        target = epsg_override or detect_target_crs(lon, lat)
        t_to = Transformer.from_crs("EPSG:4326", target, always_xy=True).transform
        t_back = Transformer.from_crs(target, "EPSG:4326", always_xy=True).transform
        from shapely.geometry import Point
        pt_utm = shapely_transform(t_to, Point(lon, lat))
        poly_utm_tmp = pt_utm.buffer(raio_m, quad_segs=32)
        poly_wgs = shapely_transform(t_back, poly_utm_tmp)
        props = {"lat": lat, "lon": lon, "raio_m": raio_m}
        label = f"Ponto_{lat:.4f}_{lon:.4f}"
        src_crs = "EPSG:4326"
    else:
        raise ValueError("Informe --imovel OU --lat e --lon.")

    c = poly_wgs.centroid
    target_crs = epsg_override or detect_target_crs(c.x, c.y)
    t_wgs_utm = Transformer.from_crs("EPSG:4326", target_crs, always_xy=True).transform
    t_wgs_alb = Transformer.from_crs("EPSG:4326", ALBERS_BRAZIL_EPSG, always_xy=True).transform
    poly_utm = _repair(shapely_transform(t_wgs_utm, poly_wgs))
    poly_alb = _repair(shapely_transform(t_wgs_alb, poly_wgs))

    return {
        "label": str(label),
        "props": props,
        "src_crs": src_crs,
        "target_crs": target_crs,
        "lon_c": round(c.x, 6),
        "lat_c": round(c.y, 6),
        "geom_wgs": poly_wgs,
        "geom_utm": poly_utm,
        "area_utm_ha": round(poly_utm.area / 10000.0, 4),
        "area_albers_ha": round(poly_alb.area / 10000.0, 4),
    }


def _extract_attr(props: dict, keys: list[str], default=""):
    low = {k.lower(): v for k, v in props.items()}
    for k in keys:
        if k.lower() in low and low[k.lower()] not in (None, ""):
            return low[k.lower()]
    return default


def _norm_date(val) -> str:
    s = str(val or "").strip()
    if not s:
        return ""
    digits = "".join(ch for ch in s if ch.isdigit())
    if len(s) >= 10 and s[4] == "-" and s[7] == "-":
        return s[:10]
    if len(digits) == 8:
        return f"{digits[:4]}-{digits[4:6]}-{digits[6:8]}"
    return s


def load_alertas(alertas_path: str | None, prop: dict, min_interior_ha: float = 0.5) -> tuple[list[dict], dict]:
    """Carrega alertas/polígonos de interesse (ex.: PRODES, embargos) e recalcula áreas reais."""
    if not alertas_path:
        return [], {"total_feicoes": 0, "area_tabela_orig_ha": 0.0,
                    "area_clip_bruta_utm_ha": 0.0, "area_clip_liquida_utm_ha": 0.0,
                    "area_clip_liquida_albers_ha": 0.0, "n_interiores": 0, "n_bordas": 0}

    p = pathlib.Path(alertas_path)
    feats, _ = read_vector_features(p)
    target_crs = prop["target_crs"]
    t_wgs_utm = Transformer.from_crs("EPSG:4326", target_crs, always_xy=True).transform
    t_wgs_alb = Transformer.from_crs("EPSG:4326", ALBERS_BRAZIL_EPSG, always_xy=True).transform
    poly_utm = prop["geom_utm"]
    poly_alb = _repair(shapely_transform(t_wgs_alb, prop["geom_wgs"]))

    alertas = []
    clip_geoms_utm = []
    clip_geoms_alb = []
    for idx, ft in enumerate(feats, start=1):
        pr = ft["props"]
        g_utm = _repair(shapely_transform(t_wgs_utm, ft["geom"]))
        g_alb = _repair(shapely_transform(t_wgs_alb, ft["geom"]))
        g_clip_utm = _repair(g_utm.intersection(poly_utm))
        g_clip_alb = _repair(g_alb.intersection(poly_alb))
        if g_clip_utm.is_empty or g_clip_utm.area <= 0:
            continue
        clip_geoms_utm.append(g_clip_utm)
        clip_geoms_alb.append(g_clip_alb)

        fid_val = _extract_attr(pr, ["fid", "gid", "id", "objectid", "cod"], idx)
        year_val = _extract_attr(pr, ["year", "ano"], "")
        date_val = _norm_date(_extract_attr(pr, ["image_date", "data_img", "data", "date"], ""))
        cls_val = str(_extract_attr(pr, ["class_name", "classe", "main_class", "tema", "tipo"], ""))
        sat_val = str(_extract_attr(pr, ["satellite", "satelite"], ""))
        area_km_raw = _extract_attr(pr, ["area_km", "area_km2"], None)
        area_ha_raw = _extract_attr(pr, ["area_ha", "num_area"], None)
        area_tab_ha = None
        try:
            if area_km_raw is not None:
                area_tab_ha = round(float(area_km_raw) * 100.0, 4)
            elif area_ha_raw is not None:
                area_tab_ha = round(float(area_ha_raw), 4)
        except Exception:
            area_tab_ha = None

        a_utm_ha = round(g_utm.area / 10000.0, 4)
        a_clip_utm_ha = round(g_clip_utm.area / 10000.0, 4)
        a_clip_alb_ha = round(g_clip_alb.area / 10000.0, 4)
        tipo = "INTERIOR" if a_clip_utm_ha >= min_interior_ha else "BORDA_RESIDUAL"
        alertas.append({
            "fid": str(fid_val),
            "year": str(year_val),
            "image_date": date_val,
            "class_name": cls_val,
            "satellite": sat_val,
            "area_tabela_orig_ha": area_tab_ha,
            "area_geom_utm_ha": a_utm_ha,
            "area_clip_imovel_ha": a_clip_utm_ha,
            "area_clip_albers_ha": a_clip_alb_ha,
            "tipo_feicao": tipo,
            "geom": g_utm,
            "geom_clip": g_clip_utm,
        })

    alertas.sort(key=lambda d: (d["tipo_feicao"] != "INTERIOR", -d["area_clip_imovel_ha"]))
    net_utm = unary_union(clip_geoms_utm).area / 10000.0 if clip_geoms_utm else 0.0
    net_alb = unary_union(clip_geoms_alb).area / 10000.0 if clip_geoms_alb else 0.0
    tot_tab = sum(a["area_tabela_orig_ha"] for a in alertas if a["area_tabela_orig_ha"] is not None)
    audit = {
        "total_feicoes": len(alertas),
        "area_tabela_orig_ha": round(tot_tab, 4) if any(a["area_tabela_orig_ha"] is not None for a in alertas) else None,
        "area_clip_bruta_utm_ha": round(sum(a["area_clip_imovel_ha"] for a in alertas), 4),
        "area_clip_liquida_utm_ha": round(net_utm, 4),
        "area_clip_liquida_albers_ha": round(net_alb, 4),
        "n_interiores": sum(1 for a in alertas if a["tipo_feicao"] == "INTERIOR"),
        "n_bordas": sum(1 for a in alertas if a["tipo_feicao"] == "BORDA_RESIDUAL"),
        "min_interior_ha": min_interior_ha,
        "possui_sobreposicao": (sum(a["area_clip_imovel_ha"] for a in alertas) - net_utm) > 0.05,
    }
    return alertas, audit


def compute_grid(prop: dict, buffer_m: float = 600.0) -> tuple[tuple[float, float, float, float], tuple[float, float, float, float]]:
    """Grade métrica alinhada a múltiplos exatos de 60 m (MMC de 10, 20, 30 e 60 m)."""
    x0, y0, x1, y1 = prop["geom_utm"].bounds
    gx0 = math.floor((x0 - buffer_m) / 60.0) * 60.0
    gy0 = math.floor((y0 - buffer_m) / 60.0) * 60.0
    gx1 = math.ceil((x1 + buffer_m) / 60.0) * 60.0
    gy1 = math.ceil((y1 + buffer_m) / 60.0) * 60.0
    tr = Transformer.from_crs(prop["target_crs"], "EPSG:4326", always_xy=True)
    lons, lats = zip(*[tr.transform(x, y) for x, y in [(gx0, gy0), (gx0, gy1), (gx1, gy0), (gx1, gy1)]])
    bbox_wgs = (round(min(lons) - 0.002, 5), round(min(lats) - 0.002, 5),
                round(max(lons) + 0.002, 5), round(max(lats) + 0.002, 5))
    return (gx0, gy0, gx1, gy1), bbox_wgs


def save_vectors_geojson(paths: dict, prop: dict, alertas: list[dict], audit: dict):
    epsg_num = prop["target_crs"].split(":")[-1]
    car_fc = {
        "type": "FeatureCollection",
        "name": "imovel_utm",
        "crs": {"type": "name", "properties": {"name": f"urn:ogc:def:crs:EPSG::{epsg_num}"}},
        "features": [{
            "type": "Feature",
            "properties": {
                "label": prop["label"],
                "area_utm_ha": prop["area_utm_ha"],
                "area_albers_ha": prop["area_albers_ha"],
                "crs_utm": prop["target_crs"],
            },
            "geometry": mapping(prop["geom_utm"]),
        }],
    }
    (paths["vec"] / "imovel_utm.geojson").write_text(
        json.dumps(car_fc, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    if alertas:
        feats = []
        for a in alertas:
            pr = {k: v for k, v in a.items() if k not in ("geom", "geom_clip")}
            feats.append({"type": "Feature", "properties": pr, "geometry": mapping(a["geom"])})
        al_fc = {
            "type": "FeatureCollection",
            "name": "alertas_utm",
            "crs": {"type": "name", "properties": {"name": f"urn:ogc:def:crs:EPSG::{epsg_num}"}},
            "features": feats,
        }
        (paths["vec"] / "alertas_utm.geojson").write_text(
            json.dumps(al_fc, ensure_ascii=False, indent=2), encoding="utf-8"
        )
    (paths["vec"] / "auditoria_alertas.json").write_text(
        json.dumps(audit, ensure_ascii=False, indent=2), encoding="utf-8"
    )


def sign_mpc_url(href: str) -> str:
    """Assina URL Azure Blob do Microsoft Planetary Computer com cache por container."""
    if "blob.core.windows.net" not in href:
        return href
    parts = href.split("?", 1)[0].split("/")
    container_key = "/".join(parts[:4])
    with _token_lock:
        tok = _container_tokens.get(container_key)
    if tok is None:
        r = requests.get(MPC_SIGN_URL, params={"href": href}, timeout=20)
        r.raise_for_status()
        signed = r.json()["href"]
        if "?" in signed:
            tok = signed.split("?", 1)[1]
            with _token_lock:
                _container_tokens[container_key] = tok
        return signed
    return href.split("?", 1)[0] + "?" + tok


def stac_search(url: str, payload: dict, max_pages: int = 25) -> list:
    items = []
    body = dict(payload)
    for _ in range(max_pages):
        r = requests.post(url, json=body, timeout=30)
        r.raise_for_status()
        data = r.json()
        items.extend(data.get("features", []))
        nxt = next((lk for lk in data.get("links", []) if lk.get("rel") == "next"), None)
        if not nxt:
            break
        if nxt.get("method", "GET").upper() == "POST" and nxt.get("body"):
            body = nxt["body"]
        else:
            break
    return items
