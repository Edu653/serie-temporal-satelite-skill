"""Download via janela COG remota, calibração radiométrica, QA automático e estatísticas."""

import csv
import datetime as dt
import json
import math
import pathlib
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np
import rasterio
from rasterio.crs import CRS
from rasterio.features import geometry_mask
from rasterio.transform import from_bounds as transform_from_bounds
from rasterio.warp import reproject, Resampling, transform_bounds
from rasterio.windows import from_bounds as window_from_bounds, Window
import requests
from shapely.geometry import mapping

import common


def make_grid(bounds, res: float):
    L, B, R, T = bounds
    w = int(round((R - L) / res))
    h = int(round((T - B) / res))
    return w, h, transform_from_bounds(L, B, R, T, w, h)


def read_and_warp(href: str, bounds, target_crs: str, dst_w: int, dst_h: int, dst_transform,
                  resampling=Resampling.bilinear, is_mpc: bool = False, src_nodata=0, pad_px: int = 12):
    L, B, R, T = bounds
    url = common.sign_mpc_url(href) if is_mpc else href
    dst_crs = CRS.from_string(target_crs)
    with rasterio.Env(**common.GDAL_ENV):
        with rasterio.open(url) as src:
            wb = transform_bounds(target_crs, src.crs, L, B, R, T)
            win = window_from_bounds(*wb, src.transform)
            col_off = max(0, int(math.floor(win.col_off)) - pad_px)
            row_off = max(0, int(math.floor(win.row_off)) - pad_px)
            col_end = min(src.width, int(math.ceil(win.col_off + win.width)) + pad_px)
            row_end = min(src.height, int(math.ceil(win.row_off + win.height)) + pad_px)
            pwin = Window(col_off, row_off, max(1, col_end - col_off), max(1, row_end - row_off))
            src_arr = src.read(1, window=pwin)
            src_tr = src.window_transform(pwin)
            is_near = resampling == Resampling.nearest
            dst_arr = np.full(
                (dst_h, dst_w),
                src_nodata if is_near else np.nan,
                dtype=src_arr.dtype if is_near else np.float32,
            )
            reproject(
                source=src_arr,
                destination=dst_arr,
                src_transform=src_tr,
                src_crs=src.crs,
                dst_transform=dst_transform,
                dst_crs=dst_crs,
                resampling=resampling,
                src_nodata=src_nodata,
                dst_nodata=src_nodata if is_near else np.nan,
            )
            return dst_arr


def save_geotiff(path: pathlib.Path, bands: list, descriptions: list, dst_transform, target_crs: str, tags: dict):
    arr = np.stack(bands, axis=0).astype(np.float32)
    profile = {
        "driver": "GTiff",
        "height": arr.shape[1],
        "width": arr.shape[2],
        "count": len(bands),
        "dtype": "float32",
        "crs": CRS.from_string(target_crs),
        "transform": dst_transform,
        "compress": "deflate",
        "predictor": 2,
        "nodata": np.nan,
    }
    tmp = path.with_suffix(".tmp.tif")
    with rasterio.open(tmp, "w", **profile) as dst:
        dst.write(arr)
        for i, desc in enumerate(descriptions, start=1):
            dst.set_band_description(i, desc)
        dst.update_tags(**{k: str(v) for k, v in tags.items()})
    tmp.replace(path)


def norm_diff(b1, b2, qa_mask):
    out = np.full(b1.shape, np.nan, dtype=np.float32)
    valid = (qa_mask != 2) & np.isfinite(b1) & np.isfinite(b2) & (b1 >= -0.05) & (b2 >= -0.05)
    denom = b1 + b2
    good = valid & (denom > 1e-4)
    out[good] = np.clip((b1[good] - b2[good]) / denom[good], -1.0, 1.0)
    return out


def qa_mask_landsat(qa_arr):
    qa_u = np.nan_to_num(qa_arr, nan=1).astype(np.uint16)
    is_fill = (qa_u == 0) | ((qa_u & (1 << 0)) != 0)
    is_cloud = (
        ((qa_u & (1 << 1)) != 0)
        | ((qa_u & (1 << 2)) != 0)
        | ((qa_u & (1 << 3)) != 0)
        | ((qa_u & (1 << 4)) != 0)
        | ((qa_u & (1 << 5)) != 0)
    ) & (~is_fill)
    out = np.zeros(qa_u.shape, dtype=np.float32)
    out[is_cloud] = 1.0
    out[is_fill] = 2.0
    return out


def qa_mask_s2(scl_arr):
    scl_u = np.nan_to_num(scl_arr, nan=0).astype(np.uint8)
    is_fill = scl_u == 0
    is_cloud = np.isin(scl_u, [1, 3, 8, 9, 10, 11])
    out = np.zeros(scl_u.shape, dtype=np.float32)
    out[is_cloud] = 1.0
    out[is_fill] = 2.0
    return out


def process_mss(rec: dict, bounds, target_crs: str, out_path: pathlib.Path):
    w, h, tr = make_grid(bounds, 60.0)
    mtl_url = common.sign_mpc_url(rec["assets"]["mtl.json"])
    r = requests.get(mtl_url, timeout=25)
    r.raise_for_status()
    mtl = r.json()["LANDSAT_METADATA_FILE"]
    rr = mtl["LEVEL1_RADIOMETRIC_RESCALING"]
    ia = mtl["IMAGE_ATTRIBUTES"]
    sun_el = float(ia["SUN_ELEVATION"])
    sin_el = math.sin(math.radians(max(sun_el, 5.0)))
    bmap = {"green": "1", "red": "2", "nir08": "3", "nir09": "4"} if "REFLECTANCE_MULT_BAND_1" in rr else \
           {"green": "4", "red": "5", "nir08": "6", "nir09": "7"}
    doy = dt.date.fromisoformat(rec["date"]).timetuple().tm_yday
    d_au = float(ia.get("EARTH_SUN_DISTANCE", 1.0 - 0.01672 * math.cos(math.radians(0.9856 * (doy - 4)))))

    qa_raw = read_and_warp(rec["assets"]["qa_pixel"], bounds, target_crs, w, h, tr,
                           Resampling.nearest, is_mpc=True, src_nodata=1)
    qa = qa_mask_landsat(qa_raw)
    bands = {}
    calib_mode = "TOA_REFLECTANCE_MULT"
    for k in ("green", "red", "nir08", "nir09"):
        dn = read_and_warp(rec["assets"][k], bounds, target_crs, w, h, tr,
                           Resampling.bilinear, is_mpc=True, src_nodata=0)
        bnum = bmap[k]
        if f"REFLECTANCE_MULT_BAND_{bnum}" in rr:
            ref = (dn * float(rr[f"REFLECTANCE_MULT_BAND_{bnum}"]) + float(rr[f"REFLECTANCE_ADD_BAND_{bnum}"])) / sin_el
        else:
            calib_mode = "TOA_RADIANCE_ESUN_CHANDER2009"
            rad = dn * float(rr[f"RADIANCE_MULT_BAND_{bnum}"]) + float(rr[f"RADIANCE_ADD_BAND_{bnum}"])
            esun = common.MSS_ESUN[rec["platform"]][bnum]
            ref = (math.pi * rad * (d_au ** 2)) / (esun * sin_el)
        ref[qa == 2] = np.nan
        bands[k] = ref.astype(np.float32)

    ndvi = norm_diff(bands["nir08"], bands["red"], qa)
    tags = {
        "slot": rec["slot"], "date": rec["date"], "platform": rec["platform"],
        "tier": rec["tier"], "path_row": rec["path_row_tile"], "scene_id": rec["id"],
        "calibration": calib_mode, "sun_elevation": round(sun_el, 2),
        "prop_cloud_pct": rec["prop_cloud_pct"],
    }
    save_geotiff(out_path,
                 [bands["green"], bands["red"], bands["nir08"], bands["nir09"], ndvi, qa],
                 ["green", "red", "nir08", "nir09", "ndvi", "qa_mask"], tr, target_crs, tags)


def process_landsat_l2(rec: dict, bounds, target_crs: str, out_path: pathlib.Path):
    w, h, tr = make_grid(bounds, 30.0)
    qa_raw = read_and_warp(rec["assets"]["qa_pixel"], bounds, target_crs, w, h, tr,
                           Resampling.nearest, is_mpc=True, src_nodata=1)
    qa = qa_mask_landsat(qa_raw)
    bands = {}
    for k in ("blue", "green", "red", "nir08", "swir16"):
        dn = read_and_warp(rec["assets"][k], bounds, target_crs, w, h, tr,
                           Resampling.bilinear, is_mpc=True, src_nodata=0)
        ref = dn * 2.75e-5 - 0.2
        ref[qa == 2] = np.nan
        bands[k] = ref.astype(np.float32)
    ndvi = norm_diff(bands["nir08"], bands["red"], qa)
    tags = {
        "slot": rec["slot"], "date": rec["date"], "platform": rec["platform"],
        "tier": rec["tier"], "path_row": rec["path_row_tile"], "scene_id": rec["id"],
        "slc_off": rec["slc_off"], "calibration": "USGS_C2_L2_SR (DN*2.75e-5-0.2)",
        "prop_cloud_pct": rec["prop_cloud_pct"],
    }
    save_geotiff(out_path,
                 [bands["blue"], bands["green"], bands["red"], bands["nir08"], bands["swir16"], ndvi, qa],
                 ["blue", "green", "red", "nir08", "swir16", "ndvi", "qa_mask"], tr, target_crs, tags)


def s2_offset_for_item(rec: dict) -> float:
    """Earth Search v1 já remove o offset +1000 quando boa_offset_applied=True.
    Só aplicar -0.1 se processing_baseline >= 4.0 E boa_offset_applied for explicitamente False.
    """
    boa = rec.get("boa_offset_applied")
    pb_raw = rec.get("processing_baseline")
    try:
        pb = float(pb_raw) if pb_raw not in (None, "") else 0.0
    except Exception:
        pb = 0.0
    if pb >= 4.0 and boa is False:
        return -0.1
    return 0.0


def process_s2(rec: dict, bounds, target_crs: str, out_path: pathlib.Path):
    w, h, tr = make_grid(bounds, 10.0)
    scl_raw = read_and_warp(rec["assets"]["scl"], bounds, target_crs, w, h, tr,
                            Resampling.nearest, is_mpc=False, src_nodata=0)
    qa = qa_mask_s2(scl_raw)
    off = s2_offset_for_item(rec)
    bands = {}
    for k in ("blue", "green", "red", "nir", "swir16"):
        dn = read_and_warp(rec["assets"][k], bounds, target_crs, w, h, tr,
                           Resampling.bilinear, is_mpc=False, src_nodata=0)
        ref = dn * 0.0001 + off
        ref[qa == 2] = np.nan
        bands[k] = ref.astype(np.float32)
    ndvi = norm_diff(bands["nir"], bands["red"], qa)
    tags = {
        "slot": rec["slot"], "date": rec["date"], "platform": rec["platform"],
        "tile": rec["path_row_tile"], "scene_id": rec["id"],
        "baseline": rec.get("processing_baseline", ""),
        "boa_offset_applied": rec.get("boa_offset_applied", ""),
        "applied_offset": off,
        "calibration": f"EarthSearch_S2_L2A_SR (DN*0.0001+{off})",
        "prop_cloud_pct": rec["prop_cloud_pct"],
    }
    save_geotiff(out_path,
                 [bands["blue"], bands["green"], bands["red"], bands["nir"], bands["swir16"], ndvi, qa],
                 ["blue", "green", "red", "nir", "swir16", "ndvi", "qa_mask"], tr, target_crs, tags)


def detect_anomalies(data, descs, qa, clear_mask, p_ndvi, rec: dict) -> list[str]:
    """Detecta automaticamente defeitos radiométricos, listras de comissionamento e erro de offset."""
    flags = []
    pv = p_ndvi[np.isfinite(p_ndvi)]
    if pv.size > 20:
        if float(np.percentile(pv, 90)) >= 0.985:
            flags.append("ANOMALIA_NDVI_SATURADO(p90>=0.985)")
    red = data[descs.index("red")]
    rv = red[clear_mask & np.isfinite(red)]
    if rv.size > 50:
        med_r = float(np.median(rv))
        if med_r < -0.005:
            flags.append(f"POSSIVEL_OFFSET_NEGATIVO(red_p50={med_r:.3f})")
        elif med_r > 0.55 and rec["sensor_group"] != "landsat_mss":
            flags.append(f"RED_EXTREMAMENTE_ALTO(red_p50={med_r:.3f})")
    # Detector de listras direcionais (ex.: comissionamento Landsat-9 nov/2021)
    if not rec.get("slc_off"):
        dx = np.abs(np.diff(red, axis=1))
        dy = np.abs(np.diff(red, axis=0))
        cx = clear_mask[:, :-1] & clear_mask[:, 1:] & np.isfinite(dx)
        cy = clear_mask[:-1, :] & clear_mask[1:, :] & np.isfinite(dy)
        if cx.sum() > 200 and cy.sum() > 200:
            mx = float(np.median(dx[cx]))
            my = float(np.median(dy[cy]))
            if max(mx, my) > 1e-4:
                ratio = mx / max(my, 1e-6)
                if ratio > 2.2 or ratio < 0.45:
                    flags.append(f"SUSPEITA_LISTRAS(dx/dy={ratio:.2f})")
    return flags


def _stats(arr):
    v = arr[np.isfinite(arr)]
    if v.size == 0:
        return None, None, None, None
    return (round(float(v.mean()), 4), round(float(np.percentile(v, 10)), 4),
            round(float(np.percentile(v, 50)), 4), round(float(np.percentile(v, 90)), 4))


def run_download(out_dir: pathlib.Path, max_workers: int = 4) -> tuple[pathlib.Path, list[dict]]:
    paths = common.make_dirs(out_dir)
    meta = json.loads((paths["meta"] / "cenas_selecionadas.json").read_text(encoding="utf-8"))
    bounds = tuple(meta["grid_bounds_utm"])
    target_crs = meta["grid_crs"]

    # Recarrega vetores salvos em vetores/ para independência entre subcomandos
    imovel_gj = json.loads((paths["vec"] / "imovel_utm.geojson").read_text(encoding="utf-8"))
    from shapely.geometry import shape
    poly_utm = shape(imovel_gj["features"][0]["geometry"])

    alertas = []
    al_path = paths["vec"] / "alertas_utm.geojson"
    if al_path.exists():
        al_gj = json.loads(al_path.read_text(encoding="utf-8"))
        for ft in al_gj.get("features", []):
            g = shape(ft["geometry"])
            pr = ft["properties"]
            alertas.append({**pr, "geom": g, "geom_clip": g.intersection(poly_utm)})
    interior_top = [a for a in alertas if a.get("tipo_feicao") == "INTERIOR"][:6]

    jobs = []
    for rec in meta["landsat_mss"]:
        jobs.append(("landsat_mss", rec, paths["tif_mss"] / f"MSS_{rec['date'].replace('-','')}_{rec['slot']}_{rec['platform']}.tif"))
    for rec in meta["landsat_l2"]:
        jobs.append(("landsat_l2", rec, paths["tif_ls"] / f"LS_{rec['date'].replace('-','')}_{rec['slot']}_{rec['platform']}.tif"))
    for rec in meta["sentinel2"]:
        jobs.append(("sentinel2", rec, paths["tif_s2"] / f"S2_{rec['date'].replace('-','')}_{rec['slot']}_{rec['platform']}.tif"))

    print(f"Total de recortes GeoTIFF: {len(jobs)}", flush=True)

    def run_job(job):
        grp, rec, fp = job
        if fp.exists() and fp.stat().st_size > 8000:
            return grp, rec, fp, "cached"
        if grp == "landsat_mss":
            process_mss(rec, bounds, target_crs, fp)
        elif grp == "landsat_l2":
            process_landsat_l2(rec, bounds, target_crs, fp)
        else:
            process_s2(rec, bounds, target_crs, fp)
        return grp, rec, fp, "downloaded"

    done, failed = [], []
    with ThreadPoolExecutor(max_workers=max_workers) as ex:
        futs = {ex.submit(run_job, j): j for j in jobs}
        for i, fut in enumerate(as_completed(futs), start=1):
            j = futs[fut]
            try:
                grp, rec, fp, st = fut.result()
                done.append((grp, rec, fp))
                print(f"[{i}/{len(jobs)}] {st.upper():10s} {fp.name}", flush=True)
            except Exception as e:
                print(f"[{i}/{len(jobs)}] FAIL {j[2].name}: {e}", flush=True)
                failed.append(j)

    if failed:
        print(f"Retentando {len(failed)} falhas sequencialmente...", flush=True)
        for j in failed:
            try:
                grp, rec, fp, st = run_job(j)
                done.append((grp, rec, fp))
                print(f"RETRY OK {fp.name}", flush=True)
            except Exception as e:
                print(f"RETRY FAIL {j[2].name}: {e}", flush=True)

    # Máscaras por resolução
    masks_cache = {}
    for res in (10.0, 30.0, 60.0):
        w, h, tr = make_grid(bounds, res)
        d = {"imovel": geometry_mask([mapping(poly_utm)], out_shape=(h, w), transform=tr, invert=True)}
        for a in alertas:
            touched = float(a.get("area_clip_imovel_ha", 0.0)) < 0.5
            d[a["fid"]] = geometry_mask([mapping(a["geom_clip"])], out_shape=(h, w), transform=tr,
                                        invert=True, all_touched=touched)
        masks_cache[res] = d

    done.sort(key=lambda x: (x[0], x[1]["date"], x[1]["slot"]))
    rows = []
    zonal_rows = []
    anomalies_found = []

    for grp, rec, fp in done:
        with rasterio.open(fp) as src:
            descs = list(src.descriptions)
            data = src.read()
            res = abs(src.transform.a)
        ndvi = data[descs.index("ndvi")]
        qa = data[descs.index("qa_mask")]
        clear = qa == 0
        ndvi_c = np.where(clear, ndvi, np.nan)
        pm = masks_cache[res]["imovel"]
        p_qa = qa[pm]
        pn = p_qa.size
        cloud_pct = round(100.0 * float((p_qa == 1).sum()) / pn, 2) if pn else None
        nodata_pct = round(100.0 * float((p_qa == 2).sum()) / pn, 2) if pn else None

        p_ndvi = ndvi_c[pm]
        mean_i, p10_i, p50_i, p90_i = _stats(p_ndvi)
        pv = p_ndvi[np.isfinite(p_ndvi)]
        pct_veg = round(100.0 * float((pv >= 0.50).sum()) / pv.size, 2) if pv.size else None
        pct_solo = round(100.0 * float((pv < 0.25).sum()) / pv.size, 2) if pv.size else None

        pct_agua = ""
        if "green" in descs and "swir16" in descs:
            mndwi = norm_diff(data[descs.index("green")], data[descs.index("swir16")], qa)
            pmw = np.where(clear, mndwi, np.nan)[pm]
            pmwv = pmw[np.isfinite(pmw)]
            if pmwv.size:
                pct_agua = round(100.0 * float((pmwv > 0.0).sum()) / pmwv.size, 2)
        elif "green" in descs and "nir08" in descs:
            ndwi = norm_diff(data[descs.index("green")], data[descs.index("nir08")], qa)
            pmw = np.where(clear, ndwi, np.nan)[pm]
            pmwv = pmw[np.isfinite(pmw)]
            if pmwv.size:
                pct_agua = f"ndwi:{round(100.0 * float((pmwv > 0.05).sum()) / pmwv.size, 2)}"

        anom = detect_anomalies(data, descs, qa, clear, p_ndvi, rec)
        obs = []
        if rec.get("slc_off"):
            obs.append("Landsat 7 SLC-off (listras nodata)")
        if cloud_pct is not None and cloud_pct > 2.0:
            obs.append(f"nuvem/sombra residual {cloud_pct}%")
        if nodata_pct is not None and nodata_pct > 1.0:
            obs.append(f"nodata {nodata_pct}%")
        if grp == "landsat_mss":
            obs.append("MSS 60m TOA (sem azul/SWIR)")
        if anom:
            anomalies_found.append((rec["id"], rec["date"], anom))

        row = {
            "grupo": grp,
            "slot": rec["slot"],
            "slots_extra": ",".join(rec.get("extra_slots", [])),
            "data": rec["date"],
            "ano": rec["year"],
            "plataforma": rec["platform"],
            "tier": rec["tier"],
            "slc_off": "SIM" if rec.get("slc_off") else "NAO",
            "orbita_tile": rec["path_row_tile"],
            "resolucao_m": int(round(res)),
            "id_cena": rec["id"],
            "nuvem_cena_pct": rec["scene_cloud_pct"],
            "nuvem_imovel_pct": cloud_pct,
            "nodata_imovel_pct": nodata_pct,
            "ndvi_imovel_medio": mean_i if mean_i is not None else "",
            "ndvi_imovel_p10": p10_i if p10_i is not None else "",
            "ndvi_imovel_p50": p50_i if p50_i is not None else "",
            "ndvi_imovel_p90": p90_i if p90_i is not None else "",
            "pct_agua_mndwi": pct_agua,
            "pct_solo_ralo_ndvi_lt025": pct_solo if pct_solo is not None else "",
            "pct_veg_densa_ndvi_ge050": pct_veg if pct_veg is not None else "",
        }
        for a in interior_top:
            fm = masks_cache[res][a["fid"]]
            m, _, p50, _ = _stats(ndvi_c[fm])
            row[f"ndvi_fid{a['fid']}_medio"] = m if m is not None else ""
            row[f"ndvi_fid{a['fid']}_p50"] = p50 if p50 is not None else ""

        row["arquivo_geotiff"] = str(fp.relative_to(paths["out"])).replace("\\", "/")
        row["alertas_qualidade"] = " | ".join(anom)
        row["observacoes"] = " | ".join(obs)
        rows.append(row)

        for a in alertas:
            fm = masks_cache[res][a["fid"]]
            m, p10, p50, p90 = _stats(ndvi_c[fm])
            zonal_rows.append({
                "grupo": grp, "data": rec["date"], "slot": rec["slot"], "fid": a["fid"],
                "tipo_feicao": a["tipo_feicao"], "classe": a.get("class_name", ""),
                "area_clip_ha": a.get("area_clip_imovel_ha", ""),
                "ndvi_medio": m if m is not None else "",
                "ndvi_p10": p10 if p10 is not None else "",
                "ndvi_p50": p50 if p50 is not None else "",
                "ndvi_p90": p90 if p90 is not None else "",
            })

    csv_path = paths["out"] / "catalogo_serie_temporal.csv"
    if rows:
        with csv_path.open("w", newline="", encoding="utf-8-sig") as f:
            wtr = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter=";")
            wtr.writeheader()
            wtr.writerows(rows)
    if zonal_rows:
        z_path = paths["out"] / "alertas_resumo_zonais.csv"
        with z_path.open("w", newline="", encoding="utf-8-sig") as f:
            wtr = csv.DictWriter(f, fieldnames=list(zonal_rows[0].keys()), delimiter=";")
            wtr.writeheader()
            wtr.writerows(zonal_rows)

    print(f"\nCSV salvo: {csv_path} ({len(rows)} registros)", flush=True)
    if anomalies_found:
        print("\n[ATENÇÃO] Anomalias radiométricas detectadas (considere excluir e rebuscar):", flush=True)
        for cid, dt_s, fl in anomalies_found:
            print(f"  - {dt_s} | {cid} | {', '.join(fl)}", flush=True)
    return csv_path, anomalies_found
