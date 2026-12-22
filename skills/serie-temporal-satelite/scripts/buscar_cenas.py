"""Busca e seleção de cenas sem nuvem *dentro do polígono do imóvel* (1972-presente)."""

import datetime as dt
import json
import pathlib
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np
import rasterio
from rasterio.features import geometry_mask
from rasterio.warp import transform_geom, transform_bounds
from rasterio.windows import from_bounds, Window
from shapely.geometry import mapping

import common


def check_landsat_qa(item: dict, poly_utm, target_crs: str) -> dict:
    qa_href = common.sign_mpc_url(item["assets"]["qa_pixel"]["href"])
    with rasterio.Env(**common.GDAL_ENV):
        with rasterio.open(qa_href) as src:
            wb = transform_bounds(target_crs, src.crs, *poly_utm.bounds)
            win = from_bounds(*wb, src.transform).round_offsets().round_lengths()
            win = win.intersection(Window(0, 0, src.width, src.height))
            if win.width < 2 or win.height < 2:
                return {"prop_cloud_pct": 100.0, "prop_nodata_pct": 100.0, "prop_invalid_pct": 100.0}
            arr = src.read(1, window=win)
            g = transform_geom(target_crs, src.crs.to_string(), mapping(poly_utm))
            pmask = geometry_mask([g], out_shape=arr.shape, transform=src.window_transform(win),
                                  invert=True, all_touched=True)
            vals = arr[pmask]
            n = vals.size
            if n == 0:
                return {"prop_cloud_pct": 100.0, "prop_nodata_pct": 100.0, "prop_invalid_pct": 100.0}
            is_fill = (vals & (1 << 0)) != 0
            is_cloud = (
                ((vals & (1 << 1)) != 0)
                | ((vals & (1 << 2)) != 0)
                | ((vals & (1 << 3)) != 0)
                | ((vals & (1 << 4)) != 0)
                | ((vals & (1 << 5)) != 0)
            ) & (~is_fill)
            fill_pct = 100.0 * float(is_fill.sum()) / n
            cloud_pct = 100.0 * float(is_cloud.sum()) / n
            return {
                "prop_cloud_pct": round(cloud_pct, 2),
                "prop_nodata_pct": round(fill_pct, 2),
                "prop_invalid_pct": round(cloud_pct + fill_pct, 2),
            }


def check_s2_scl(item: dict, poly_utm, target_crs: str) -> dict:
    scl_href = item["assets"]["scl"]["href"]
    with rasterio.Env(**common.GDAL_ENV):
        with rasterio.open(scl_href) as src:
            wb = transform_bounds(target_crs, src.crs, *poly_utm.bounds)
            win = from_bounds(*wb, src.transform).round_offsets().round_lengths()
            win = win.intersection(Window(0, 0, src.width, src.height))
            if win.width < 2 or win.height < 2:
                return {"prop_cloud_pct": 100.0, "prop_nodata_pct": 100.0, "prop_invalid_pct": 100.0}
            arr = src.read(1, window=win)
            g = transform_geom(target_crs, src.crs.to_string(), mapping(poly_utm))
            pmask = geometry_mask([g], out_shape=arr.shape, transform=src.window_transform(win),
                                  invert=True, all_touched=True)
            vals = arr[pmask]
            n = vals.size
            if n == 0:
                return {"prop_cloud_pct": 100.0, "prop_nodata_pct": 100.0, "prop_invalid_pct": 100.0}
            is_fill = vals == 0
            is_cloud = np.isin(vals, [1, 3, 8, 9, 10, 11])
            fill_pct = 100.0 * float(is_fill.sum()) / n
            cloud_pct = 100.0 * float(is_cloud.sum()) / n
            return {
                "prop_cloud_pct": round(cloud_pct, 2),
                "prop_nodata_pct": round(fill_pct, 2),
                "prop_invalid_pct": round(cloud_pct + fill_pct, 2),
            }


def month_rank_fn(month_priority: list[int]):
    rank = {m: i for i, m in enumerate(month_priority)}
    def _score(date_str: str) -> int:
        m = int(date_str[5:7])
        return rank.get(m, 12)
    return _score


def pick_best_wave(items, poly_utm, target_crs, checker, prefer_fn, max_check=12, good_thresh=1.5):
    ordered = sorted(items, key=prefer_fn)[:max_check]
    best, best_key = None, None
    idx, wave_size = 0, 2
    while idx < len(ordered):
        wave = ordered[idx : idx + wave_size]
        idx += wave_size
        wave_size = 4
        results = {}
        with ThreadPoolExecutor(max_workers=len(wave)) as ex:
            futs = {ex.submit(checker, it, poly_utm, target_crs): j for j, it in enumerate(wave)}
            for fut in as_completed(futs):
                j = futs[fut]
                try:
                    results[j] = fut.result()
                except Exception as e:
                    results[j] = {"prop_cloud_pct": 100.0, "prop_nodata_pct": 100.0, "prop_invalid_pct": 100.0, "err": str(e)}
        for j, it in enumerate(wave):
            qa = results[j]
            inv = qa["prop_invalid_pct"]
            inv_bucket = 0 if inv <= good_thresh else (1 if inv <= 10.0 else 2)
            key = (inv_bucket, prefer_fn(it), inv)
            if best_key is None or key < best_key:
                best_key = key
                best = (it, qa)
        if best and best[1]["prop_invalid_pct"] <= good_thresh:
            break
    return best


def item_summary(item: dict, qa: dict, slot: str, sensor_group: str) -> dict:
    props = item["properties"]
    dt_str = props["datetime"][:10]
    plat = props.get("platform", "")
    tier = props.get("landsat:collection_category", "")
    slc_off = (plat == "landsat-7" and dt_str >= "2003-06-01")
    pr = ""
    if "landsat:wrs_path" in props and "landsat:wrs_row" in props:
        pr = f"{int(props['landsat:wrs_path']):03d}/{int(props['landsat:wrs_row']):03d}"
    elif "mgrs:utm_zone" in props:
        pr = f"{props.get('mgrs:utm_zone')}{props.get('mgrs:latitude_band')}{props.get('mgrs:grid_square')}"
    keys_map = {
        "sentinel2": ("blue", "green", "red", "nir", "swir16", "scl"),
        "landsat_l2": ("blue", "green", "red", "nir08", "swir16", "qa_pixel"),
        "landsat_mss": ("green", "red", "nir08", "nir09", "qa_pixel", "mtl.json"),
    }
    assets = {k: item["assets"][k]["href"] for k in keys_map[sensor_group] if k in item["assets"]}
    return {
        "slot": slot,
        "sensor_group": sensor_group,
        "id": item["id"],
        "date": dt_str,
        "year": int(dt_str[:4]),
        "platform": plat,
        "tier": tier,
        "slc_off": slc_off,
        "path_row_tile": pr,
        "scene_cloud_pct": round(float(props.get("eo:cloud_cover", -1.0)), 2),
        "prop_cloud_pct": qa["prop_cloud_pct"],
        "prop_nodata_pct": qa["prop_nodata_pct"],
        "prop_invalid_pct": qa["prop_invalid_pct"],
        "boa_offset_applied": props.get("earthsearch:boa_offset_applied"),
        "processing_baseline": props.get("s2:processing_baseline"),
        "sun_elevation": props.get("view:sun_elevation"),
        "assets": assets,
    }


def _build_event_specs(marcos: list[str], data_fim: str) -> list[tuple[str, str, str, str]]:
    specs = []
    seen = set()
    for m in marcos:
        if not m or m in seen:
            continue
        seen.add(m)
        d = dt.date.fromisoformat(m)
        tag = f"{d.year}" if sum(1 for x in marcos if x[:4] == m[:4]) == 1 else d.strftime("%Y%m%d")
        pre_start = (d - dt.timedelta(days=180)).isoformat()
        pre_end = (d - dt.timedelta(days=1)).isoformat()
        pos_start = d.isoformat()
        pos_end = min(dt.date.fromisoformat(data_fim), d + dt.timedelta(days=160)).isoformat()
        # Alvo pré em -45 dias para capturar vegetação anterior à detecção PRODES (que ocorre após o corte)
        specs.append((f"{tag}_pre", pre_start, pre_end, (d - dt.timedelta(days=45)).isoformat()))
        specs.append((f"{tag}_pos", pos_start, pos_end, (d + dt.timedelta(days=25)).isoformat()))
    # Sempre adicionar janela mais recente se data_fim >= últimos 75 dias
    df = dt.date.fromisoformat(data_fim)
    specs.append((f"{df.year}_atual", (df - dt.timedelta(days=75)).isoformat(), data_fim, data_fim))
    return specs


def _ls_penalties(it: dict) -> tuple[int, int, int]:
    d = it["properties"]["datetime"][:10]
    plat = it["properties"].get("platform", "")
    tier_pen = 0 if it["properties"].get("landsat:collection_category") == "T1" else 1
    slc_pen = 1 if (plat == "landsat-7" and d >= "2003-06-01") else 0
    # Penaliza Landsat-9 antes de 01/02/2022 (fase de comissionamento sujeita a listras de calibração)
    l9_comm_pen = 2 if (plat == "landsat-9" and d < "2022-02-01") else 0
    return (tier_pen, l9_comm_pen, slc_pen)


def run_search(
    out_dir: pathlib.Path,
    imovel: str | None = None,
    lat: float | None = None,
    lon: float | None = None,
    raio_m: float = 1000.0,
    alertas_path: str | None = None,
    min_interior_ha: float = 0.5,
    epsg_override: str | None = None,
    buffer_m: float = 600.0,
    bioma: str = "auto",
    meses: list[int] | None = None,
    ano_inicio: int = 1972,
    ano_fim: int | None = None,
    data_fim: str | None = None,
    marcos: list[str] | None = None,
    auto_marcos_alertas: bool = True,
    incluir_mss: bool = True,
    incluir_sentinel: bool = True,
    excluir_cenas: set[str] | None = None,
    max_nuvem_global: float = 35.0,
) -> pathlib.Path:
    paths = common.make_dirs(out_dir)
    excluir = excluir_cenas or set()
    today = dt.date.today()
    ano_fim = ano_fim or today.year
    data_fim = data_fim or min(today, dt.date(ano_fim, 12, 31)).isoformat()

    prop = common.load_property(imovel, lat, lon, raio_m, epsg_override)
    alertas, audit = common.load_alertas(alertas_path, prop, min_interior_ha=min_interior_ha)
    grid_utm, bbox_wgs = common.compute_grid(prop, buffer_m=buffer_m)
    common.save_vectors_geojson(paths, prop, alertas, audit)

    if bioma == "auto":
        bioma = common.guess_biome(prop["lon_c"], prop["lat_c"])
    if meses:
        rest = [m for m in range(1, 13) if m not in meses]
        month_prio = list(meses) + rest
    else:
        month_prio = common.BIOME_MONTH_PRIORITY.get(bioma, common.BIOME_MONTH_PRIORITY["cerrado"])
    mscore = month_rank_fn(month_prio)

    # Marcos críticos (informados + auto-detectados em alertas interiores)
    marcos_final = list(marcos or [])
    if auto_marcos_alertas and alertas:
        for a in alertas:
            if a["tipo_feicao"] == "INTERIOR" and len(a["image_date"]) == 10:
                marcos_final.append(a["image_date"])
    marcos_final = sorted(set(marcos_final))
    # Limitar pares a no máximo 4 marcos distintos mais relevantes (sem perder o mais recente)
    if len(marcos_final) > 4:
        marcos_final = marcos_final[-4:]
    event_specs = _build_event_specs(marcos_final, data_fim)

    print(f"Imóvel: {prop['label']} | {prop['area_utm_ha']:.4f} ha (Albers: {prop['area_albers_ha']:.4f} ha)", flush=True)
    print(f"SRC: {prop['target_crs']} | Centro: ({prop['lon_c']}, {prop['lat_c']}) | Bioma: {bioma} | Meses top: {month_prio[:6]}", flush=True)
    if alertas:
        print(f"Alertas: {audit['total_feicoes']} feições ({audit['n_interiores']} interiores >= {min_interior_ha} ha, {audit['n_bordas']} bordas) | "
              f"Área real líquida: {audit['area_clip_liquida_utm_ha']:.4f} ha (Albers: {audit['area_clip_liquida_albers_ha']:.4f} ha) | "
              f"Tabela orig.: {audit['area_tabela_orig_ha']} ha", flush=True)
    if marcos_final:
        print(f"Marcos críticos (pré/pós): {marcos_final}", flush=True)

    # 1) Landsat MSS (1972-1983)
    selected_mss = []
    if incluir_mss and ano_inicio <= 1983:
        print("\n--- Buscando Landsat MSS (1972-1983) ---", flush=True)
        mss_all = common.stac_search(common.MPC_STAC_URL, {
            "collections": ["landsat-c2-l1"],
            "bbox": list(bbox_wgs),
            "datetime": f"{max(1972, ano_inicio)}-01-01T00:00:00Z/1983-12-31T23:59:59Z",
            "limit": 100,
            "query": {"eo:cloud_cover": {"lt": max(45.0, max_nuvem_global)}},
        })
        mss_all = [it for it in mss_all if it["id"] not in excluir and it["id"].startswith("LM")]
        by_y = {}
        for it in mss_all:
            by_y.setdefault(int(it["properties"]["datetime"][:4]), []).append(it)
        for y in range(max(1972, ano_inicio), min(1983, ano_fim) + 1):
            cands = by_y.get(y, [])
            if not cands:
                continue
            def pref_mss(it):
                d = it["properties"]["datetime"][:10]
                tier_pen = 0 if it["properties"].get("landsat:collection_category") == "T1" else 1
                return (tier_pen, mscore(d) // 2, float(it["properties"].get("eo:cloud_cover", 99)))
            best = pick_best_wave(cands, prop["geom_utm"], prop["target_crs"], check_landsat_qa,
                                  pref_mss, max_check=8, good_thresh=5.0)
            if best and best[1]["prop_invalid_pct"] <= 20.0:
                rec = item_summary(best[0], best[1], f"{y}", "landsat_mss")
                selected_mss.append(rec)
                print(f"MSS {y}: {rec['date']} {rec['platform']} pr={rec['path_row_tile']} sc={rec['scene_cloud_pct']}% prop_inv={rec['prop_invalid_pct']}%", flush=True)

    # 2) Landsat C2 L2 (1984+)
    selected_ls = []
    ls_start = max(1984, ano_inicio)
    if ls_start <= ano_fim:
        print(f"\n--- Buscando Landsat C2 L2 ({ls_start}-{ano_fim}) ---", flush=True)
        ls_all = common.stac_search(common.MPC_STAC_URL, {
            "collections": ["landsat-c2-l2"],
            "bbox": list(bbox_wgs),
            "datetime": f"{ls_start}-01-01T00:00:00Z/{data_fim}T23:59:59Z",
            "limit": 100,
            "query": {"eo:cloud_cover": {"lt": max_nuvem_global}},
        }, max_pages=30)
        ls_all = [it for it in ls_all if it["id"] not in excluir]
        print(f"Candidatos Landsat L2 (<{max_nuvem_global}% nuvem global): {len(ls_all)}", flush=True)
        by_y = {}
        for it in ls_all:
            by_y.setdefault(int(it["properties"]["datetime"][:4]), []).append(it)
        seen_ids = set()
        for y in range(ls_start, ano_fim + 1):
            cands = by_y.get(y, [])
            if not cands:
                print(f"LS  {y}: SEM CANDIDATOS", flush=True)
                continue
            def pref_ls(it):
                d = it["properties"]["datetime"][:10]
                t_pen, l9_pen, s_pen = _ls_penalties(it)
                return (t_pen, l9_pen, s_pen, mscore(d) // 2, float(it["properties"].get("eo:cloud_cover", 99)))
            best = pick_best_wave(cands, prop["geom_utm"], prop["target_crs"], check_landsat_qa,
                                  pref_ls, max_check=12, good_thresh=2.0)
            if best:
                rec = item_summary(best[0], best[1], f"{y}", "landsat_l2")
                selected_ls.append(rec)
                seen_ids.add(rec["id"])
                fl = " [SLC-OFF]" if rec["slc_off"] else ""
                print(f"LS  {y}: {rec['date']} {rec['platform']} pr={rec['path_row_tile']} sc={rec['scene_cloud_pct']}% prop_inv={rec['prop_invalid_pct']}%{fl}", flush=True)

        for slot, d0, d1, target in event_specs:
            td = dt.date.fromisoformat(target)
            cands = [it for it in ls_all if d0 <= it["properties"]["datetime"][:10] <= d1]
            if not cands:
                continue
            def pref_ev(it, _td=td):
                d = it["properties"]["datetime"][:10]
                t_pen, l9_pen, s_pen = _ls_penalties(it)
                dist = abs((dt.date.fromisoformat(d) - _td).days)
                return (t_pen, l9_pen, s_pen, dist // 10, float(it["properties"].get("eo:cloud_cover", 99)))
            best = pick_best_wave(cands, prop["geom_utm"], prop["target_crs"], check_landsat_qa,
                                  pref_ev, max_check=10, good_thresh=2.0)
            if best:
                it, qa = best
                if it["id"] in seen_ids:
                    for r in selected_ls:
                        if r["id"] == it["id"]:
                            r.setdefault("extra_slots", []).append(slot)
                else:
                    rec = item_summary(it, qa, slot, "landsat_l2")
                    selected_ls.append(rec)
                    seen_ids.add(rec["id"])
                    print(f"LS EV {slot}: {rec['date']} {rec['platform']} sc={rec['scene_cloud_pct']}% prop_inv={rec['prop_invalid_pct']}%", flush=True)

    # 3) Sentinel-2 L2A (2017+)
    selected_s2 = []
    if incluir_sentinel and ano_fim >= 2017:
        s2_start = max(2017, ano_inicio)
        print(f"\n--- Buscando Sentinel-2 L2A ({s2_start}-{ano_fim}) ---", flush=True)
        s2_all = common.stac_search(common.ES_STAC_URL, {
            "collections": ["sentinel-2-l2a"],
            "bbox": list(bbox_wgs),
            "datetime": f"{s2_start}-01-01T00:00:00Z/{data_fim}T23:59:59Z",
            "limit": 100,
            "query": {"eo:cloud_cover": {"lt": min(35.0, max_nuvem_global)}},
        }, max_pages=20)
        s2_all = [it for it in s2_all if it["id"] not in excluir]
        print(f"Candidatos Sentinel-2 (<35% nuvem global): {len(s2_all)}", flush=True)
        by_y = {}
        for it in s2_all:
            by_y.setdefault(int(it["properties"]["datetime"][:4]), []).append(it)
        seen_s2 = set()
        for y in range(s2_start, ano_fim + 1):
            cands = by_y.get(y, [])
            if not cands:
                print(f"S2  {y}: SEM CANDIDATOS", flush=True)
                continue
            def pref_s2(it):
                d = it["properties"]["datetime"][:10]
                return (mscore(d) // 2, float(it["properties"].get("eo:cloud_cover", 99)))
            best = pick_best_wave(cands, prop["geom_utm"], prop["target_crs"], check_s2_scl,
                                  pref_s2, max_check=12, good_thresh=1.0)
            if best:
                rec = item_summary(best[0], best[1], f"{y}", "sentinel2")
                selected_s2.append(rec)
                seen_s2.add(rec["id"])
                print(f"S2  {y}: {rec['date']} {rec['platform']} sc={rec['scene_cloud_pct']}% prop_inv={rec['prop_invalid_pct']}%", flush=True)

        for slot, d0, d1, target in event_specs:
            if d1 < "2017-01-01":
                continue
            td = dt.date.fromisoformat(target)
            cands = [it for it in s2_all if d0 <= it["properties"]["datetime"][:10] <= d1]
            if not cands:
                continue
            def pref_s2_ev(it, _td=td):
                d = it["properties"]["datetime"][:10]
                dist = abs((dt.date.fromisoformat(d) - _td).days)
                return (dist // 7, float(it["properties"].get("eo:cloud_cover", 99)))
            best = pick_best_wave(cands, prop["geom_utm"], prop["target_crs"], check_s2_scl,
                                  pref_s2_ev, max_check=12, good_thresh=1.0)
            if best:
                it, qa = best
                if it["id"] in seen_s2:
                    for r in selected_s2:
                        if r["id"] == it["id"]:
                            r.setdefault("extra_slots", []).append(slot)
                else:
                    rec = item_summary(it, qa, slot, "sentinel2")
                    selected_s2.append(rec)
                    seen_s2.add(rec["id"])
                    print(f"S2 EV {slot}: {rec['date']} {rec['platform']} sc={rec['scene_cloud_pct']}% prop_inv={rec['prop_invalid_pct']}%", flush=True)

    selected_mss.sort(key=lambda r: r["date"])
    selected_ls.sort(key=lambda r: r["date"])
    selected_s2.sort(key=lambda r: r["date"])

    meta = {
        "generated_at": dt.datetime.now().isoformat(timespec="seconds"),
        "imovel_label": prop["label"],
        "imovel_area_utm_ha": prop["area_utm_ha"],
        "imovel_area_albers_ha": prop["area_albers_ha"],
        "imovel_lon_lat": [prop["lon_c"], prop["lat_c"]],
        "grid_crs": prop["target_crs"],
        "grid_bounds_utm": list(grid_utm),
        "buffer_m": buffer_m,
        "bioma": bioma,
        "month_priority": month_prio,
        "ano_inicio": ano_inicio,
        "ano_fim": ano_fim,
        "data_fim": data_fim,
        "marcos": marcos_final,
        "excluir_cenas": sorted(excluir),
        "alertas_audit": audit,
        "landsat_mss": selected_mss,
        "landsat_l2": selected_ls,
        "sentinel2": selected_s2,
    }
    out_json = paths["meta"] / "cenas_selecionadas.json"
    out_json.write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"\nBUSCA CONCLUÍDA: MSS={len(selected_mss)} | Landsat L2={len(selected_ls)} | Sentinel-2={len(selected_s2)} -> {out_json}", flush=True)
    return out_json
