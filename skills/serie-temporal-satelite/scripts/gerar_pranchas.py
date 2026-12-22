"""Geração de pranchas individuais, mosaicos, zooms, pares antes/depois, gráfico NDVI e README."""

import csv
import datetime as dt
import json
import math
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
import numpy as np
import rasterio
from shapely.geometry import shape

import common

plt.rcParams["font.family"] = "DejaVu Sans"
plt.rcParams["axes.unicode_minus"] = False

NDVI_CMAP = LinearSegmentedColormap.from_list(
    "ndvi_padrao",
    [
        (0.00, "#1d3b66"),
        (0.18, "#4b79a1"),
        (0.24, "#b58d63"),
        (0.36, "#dfc37a"),
        (0.50, "#e8ee86"),
        (0.64, "#92c95d"),
        (0.80, "#2f8f3b"),
        (1.00, "#0b4220"),
    ],
)
NDVI_MIN, NDVI_MAX = -0.20, 0.90


def fmt_pt(val, nd=2):
    if val is None or val == "":
        return "-"
    try:
        return f"{float(val):.{nd}f}".replace(".", ",")
    except Exception:
        return str(val)


def fmt_date_br(d_str: str):
    y, m, d = d_str.split("-")
    return f"{d}/{m}/{y}"


def stretch(arr, vmin, vmax, gamma=1.0):
    x = np.clip((np.nan_to_num(arr, nan=vmin) - vmin) / (vmax - vmin), 0.0, 1.0)
    return np.power(x, gamma) if gamma != 1.0 else x


def make_rgb(data, descs, is_mss=False):
    if is_mss:
        rgb = np.dstack([
            stretch(data[descs.index("nir08")], 0.04, 0.48, 0.92),
            stretch(data[descs.index("red")], 0.03, 0.30, 0.92),
            stretch(data[descs.index("green")], 0.03, 0.25, 0.92),
        ])
    else:
        rgb = np.dstack([
            stretch(data[descs.index("red")], 0.015, 0.26, 0.82),
            stretch(data[descs.index("green")], 0.015, 0.25, 0.82),
            stretch(data[descs.index("blue")], 0.015, 0.22, 0.82),
        ])
    rgb[data[descs.index("qa_mask")] == 2] = [0.12, 0.12, 0.12]
    return rgb


def make_swir(data, descs):
    nir_name = "nir" if "nir" in descs else "nir08"
    rgb = np.dstack([
        stretch(data[descs.index("swir16")], 0.02, 0.46, 0.90),
        stretch(data[descs.index(nir_name)], 0.03, 0.52, 0.90),
        stretch(data[descs.index("red")], 0.015, 0.26, 0.90),
    ])
    rgb[data[descs.index("qa_mask")] == 2] = [0.12, 0.12, 0.12]
    return rgb


def plot_geom(ax, geom, **kwargs):
    if geom.is_empty:
        return
    if geom.geom_type == "Polygon":
        xs, ys = geom.exterior.xy
        ax.plot(xs, ys, **kwargs)
        for ring in geom.interiors:
            ix, iy = ring.xy
            ax.plot(ix, iy, **kwargs)
    elif geom.geom_type in ("MultiPolygon", "GeometryCollection"):
        for g in geom.geoms:
            if g.geom_type in ("Polygon", "MultiPolygon"):
                plot_geom(ax, g, **kwargs)


def overlay_vectors(ax, poly_utm, alertas, lw_car=1.2, lw_al=1.1, show_slivers=True):
    plot_geom(ax, poly_utm, color="#FFD400", linewidth=lw_car, zorder=5)
    for a in alertas:
        if a.get("tipo_feicao") == "INTERIOR":
            plot_geom(ax, a["geom"], color="#FF1E56", linewidth=lw_al, zorder=6)
        elif show_slivers:
            plot_geom(ax, a["geom"], color="#FF8C00", linewidth=max(0.7, lw_al * 0.8),
                      linestyle="--", zorder=6)


def add_scale_north(ax, bounds, fontsize=7):
    x0, y0, x1, y1 = bounds
    w, h = x1 - x0, y1 - y0
    # Barra de escala dinâmica (~20% da largura)
    target = 0.22 * w
    nice = [100, 200, 250, 500, 1000, 2000, 5000, 10000]
    bar_m = min(nice, key=lambda v: abs(v - target))
    sx, sy = x0 + 0.04 * w, y0 + 0.045 * h
    ax.plot([sx, sx + bar_m], [sy, sy], color="white", lw=3.0, zorder=10, solid_capstyle="butt")
    ax.plot([sx, sx + bar_m], [sy, sy], color="#111111", lw=1.4, zorder=11, solid_capstyle="butt")
    lbl = f"{int(bar_m)} m" if bar_m < 1000 else f"{bar_m/1000:g} km"
    ax.text(sx + bar_m / 2, sy + 0.018 * h, lbl, color="white", fontsize=fontsize,
            ha="center", va="bottom", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.12", facecolor="#00000088", edgecolor="none"), zorder=12)
    nx, ny = x1 - 0.055 * w, y1 - 0.095 * h
    ax.annotate("N", xy=(nx, ny + 0.065 * h), xytext=(nx, ny),
                color="white", fontsize=fontsize + 1, fontweight="bold", ha="center", va="top",
                arrowprops=dict(arrowstyle="-|>", color="white", lw=1.6, mutation_scale=11),
                bbox=dict(boxstyle="round,pad=0.1", facecolor="#00000066", edgecolor="none"), zorder=12)


def render_individual_plate(row, meta, poly_utm, alertas, out_dir: pathlib.Path, out_path: pathlib.Path):
    with rasterio.open(out_dir / row["arquivo_geotiff"]) as src:
        descs = list(src.descriptions)
        data = src.read()
        b = src.bounds
    extent = [b.left, b.right, b.bottom, b.top]
    is_mss = row["grupo"] == "landsat_mss"
    if is_mss:
        fig, axes = plt.subplots(1, 2, figsize=(10.5, 6.2), dpi=150)
        panels = [(axes[0], make_rgb(data, descs, True), "Falsa-Cor (NIR – Red – Green)"),
                  (axes[1], None, "NDVI (escala fixa -0,2 a 0,9)")]
    else:
        fig, axes = plt.subplots(1, 3, figsize=(15.0, 6.2), dpi=150)
        panels = [(axes[0], make_rgb(data, descs, False), "Cor Verdadeira (RGB)"),
                  (axes[1], make_swir(data, descs), "Falsa-Cor (SWIR1 – NIR – Red)"),
                  (axes[2], None, "NDVI (escala fixa -0,2 a 0,9)")]
    ndvi = data[descs.index("ndvi")]
    qa = data[descs.index("qa_mask")]
    ndvi_plot = np.ma.masked_where((qa == 2) | (~np.isfinite(ndvi)), ndvi)
    im_ndvi = None
    for ax, img, title in panels:
        if img is not None:
            ax.imshow(img, extent=extent, origin="upper", interpolation="nearest")
        else:
            ax.set_facecolor("#1e1e1e")
            im_ndvi = ax.imshow(ndvi_plot, extent=extent, origin="upper", cmap=NDVI_CMAP,
                                vmin=NDVI_MIN, vmax=NDVI_MAX, interpolation="nearest")
        overlay_vectors(ax, poly_utm, alertas, lw_car=1.15, lw_al=1.1)
        ax.set_xlim(b.left, b.right)
        ax.set_ylim(b.bottom, b.top)
        ax.set_title(title, fontsize=10, fontweight="bold", pad=6)
        ax.set_xticks([])
        ax.set_yticks([])
        add_scale_north(ax, (b.left, b.bottom, b.right, b.top), fontsize=7)

    nax = axes[-1]
    cax = fig.add_axes([nax.get_position().x0, 0.085, nax.get_position().width, 0.022])
    cb = fig.colorbar(im_ndvi, cax=cax, orientation="horizontal")
    cb.set_ticks([-0.2, 0.0, 0.25, 0.5, 0.7, 0.9])
    cb.set_ticklabels(["-0,2\n(água)", "0,0", "0,25\n(solo/ralo)", "0,50\n(veg.)", "0,70", "0,90\n(densa)"])
    cb.ax.tick_params(labelsize=7)

    slc_tag = "  [SLC-OFF]" if row["slc_off"] == "SIM" else ""
    slot_tag = f"  ({row['slot']})" if "_" in row["slot"] else ""
    fig.suptitle(
        f"{meta['imovel_label']} ({fmt_pt(meta['imovel_area_utm_ha'],2)} ha)  |  {fmt_date_br(row['data'])}{slot_tag}  |  "
        f"{row['plataforma'].upper()} ({row['resolucao_m']} m, {row['orbita_tile']}){slc_tag}",
        fontsize=11.0, fontweight="bold", y=0.975,
    )
    sub = f"Nuvem no imóvel: {fmt_pt(row['nuvem_imovel_pct'],1)}%   |   NDVI médio imóvel: {fmt_pt(row['ndvi_imovel_medio'],3)}"
    if row.get("alertas_qualidade"):
        sub += f"   |   ALERTA: {row['alertas_qualidade']}"
    fig.text(0.5, 0.925, sub, ha="center", fontsize=8.6, color="#b00020" if row.get("alertas_qualidade") else "#333333")

    handles = [Line2D([0], [0], color="#FFD400", lw=1.6, label=f"Limite do imóvel ({fmt_pt(meta['imovel_area_utm_ha'],2)} ha)")]
    n_int = sum(1 for a in alertas if a.get("tipo_feicao") == "INTERIOR")
    n_brd = sum(1 for a in alertas if a.get("tipo_feicao") != "INTERIOR")
    if n_int:
        a_int = sum(float(a["area_clip_imovel_ha"]) for a in alertas if a.get("tipo_feicao") == "INTERIOR")
        handles.append(Line2D([0], [0], color="#FF1E56", lw=1.5, label=f"Alertas interiores ({n_int} feições – {fmt_pt(a_int,2)} ha)"))
    if n_brd:
        a_brd = sum(float(a["area_clip_imovel_ha"]) for a in alertas if a.get("tipo_feicao") != "INTERIOR")
        handles.append(Line2D([0], [0], color="#FF8C00", lw=1.3, ls="--", label=f"Bordas residuais ({n_brd} faixas – {fmt_pt(a_brd,2)} ha)"))
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.03, 0.025),
               ncol=1 if is_mss else 2, frameon=True, facecolor="white", edgecolor="#cccccc", fontsize=7.6)
    fig.text(0.985, 0.015, f"CRS: {meta['grid_crs']} | Cena: {row['id_cena']}", ha="right", fontsize=6.4, color="#666666")
    plt.subplots_adjust(left=0.02, right=0.98, top=0.88, bottom=0.145, wspace=0.04)
    fig.savefig(out_path, dpi=150, facecolor="white")
    plt.close(fig)


def render_mosaic(rows, out_dir: pathlib.Path, poly_utm, alertas, mode: str, title: str,
                  out_path: pathlib.Path, cols: int = 8, zoom_bounds=None, show_slivers=False):
    if not rows:
        return
    n = len(rows)
    nrows = math.ceil(n / cols)
    fig_w, fig_h = cols * 2.15, nrows * 2.45 + 1.05
    fig, axes = plt.subplots(nrows, cols, figsize=(fig_w, fig_h), dpi=135)
    axes_flat = np.atleast_1d(axes).ravel()
    im_ndvi = None
    for idx, row in enumerate(rows):
        ax = axes_flat[idx]
        with rasterio.open(out_dir / row["arquivo_geotiff"]) as src:
            descs = list(src.descriptions)
            data = src.read()
            b = src.bounds
        extent = [b.left, b.right, b.bottom, b.top]
        if mode == "rgb":
            ax.imshow(make_rgb(data, descs, row["grupo"] == "landsat_mss"), extent=extent, origin="upper", interpolation="nearest")
        elif mode == "swir":
            ax.imshow(make_swir(data, descs), extent=extent, origin="upper", interpolation="nearest")
        else:
            ndvi = data[descs.index("ndvi")]
            qa = data[descs.index("qa_mask")]
            ax.set_facecolor("#1e1e1e")
            im_ndvi = ax.imshow(np.ma.masked_where((qa == 2) | (~np.isfinite(ndvi)), ndvi),
                                extent=extent, origin="upper", cmap=NDVI_CMAP, vmin=NDVI_MIN, vmax=NDVI_MAX, interpolation="nearest")
        overlay_vectors(ax, poly_utm, alertas, lw_car=0.75, lw_al=0.85, show_slivers=show_slivers)
        if zoom_bounds:
            ax.set_xlim(zoom_bounds[0], zoom_bounds[2])
            ax.set_ylim(zoom_bounds[1], zoom_bounds[3])
        else:
            ax.set_xlim(b.left, b.right)
            ax.set_ylim(b.bottom, b.top)
        ax.set_xticks([])
        ax.set_yticks([])
        short_plat = row["plataforma"].replace("landsat-", "L").replace("sentinel-", "S")
        slc = "*" if row["slc_off"] == "SIM" else ""
        anom = "!" if row.get("alertas_qualidade") else ""
        cl = f" ({fmt_pt(row['nuvem_imovel_pct'],0)}%n)" if float(row["nuvem_imovel_pct"] or 0) >= 3.0 else ""
        ax.set_title(f"{row['data'][:4]} · {row['data'][8:10]}/{row['data'][5:7]} {short_plat}{slc}{anom}{cl}",
                     fontsize=6.9, fontweight="bold", pad=2.5,
                     color="#b00020" if anom else "#111111")
        for sp in ax.spines.values():
            sp.set_edgecolor("#b00020" if anom else "#444444")
            sp.set_linewidth(1.2 if anom else 0.5)

    for idx in range(n, len(axes_flat)):
        axes_flat[idx].axis("off")

    fig.suptitle(title, fontsize=12.5, fontweight="bold", y=1.0 - 0.30 / fig_h)
    sub = "Amarelo: limite imóvel | Vermelho: alertas interiores | * = Landsat 7 SLC-off | ! = alerta radiométrico | (%n) = nuvem residual"
    if mode == "ndvi" and im_ndvi is not None:
        cax = fig.add_axes([0.32, 0.015, 0.36, 0.012])
        cb = fig.colorbar(im_ndvi, cax=cax, orientation="horizontal")
        cb.set_ticks([-0.2, 0.0, 0.25, 0.5, 0.7, 0.9])
        cb.ax.tick_params(labelsize=7)
        fig.text(0.5, 0.042, sub, ha="center", fontsize=7.4, color="#444444")
        plt.subplots_adjust(left=0.015, right=0.985, top=1.0 - 0.65 / fig_h, bottom=0.068, wspace=0.06, hspace=0.18)
    else:
        fig.text(0.5, 0.014, sub, ha="center", fontsize=7.4, color="#444444")
        plt.subplots_adjust(left=0.015, right=0.985, top=1.0 - 0.65 / fig_h, bottom=0.04, wspace=0.06, hspace=0.18)
    fig.savefig(out_path, dpi=140, facecolor="white")
    plt.close(fig)


def render_event_pairs(meta, ls_rows, s2_rows, out_dir: pathlib.Path, poly_utm, alertas, out_path: pathlib.Path):
    marcos = meta.get("marcos", [])
    if not marcos:
        return
    def pick(rows, slot_name):
        for r in rows:
            ex = r["slots_extra"].split(",") if r["slots_extra"] else []
            if r["slot"] == slot_name or slot_name in ex:
                return r
        return None
    pairs = []
    for m in marcos:
        tag = f"{m[:4]}" if sum(1 for x in marcos if x[:4] == m[:4]) == 1 else m.replace("-", "")
        s_pre, s_pos = pick(s2_rows, f"{tag}_pre"), pick(s2_rows, f"{tag}_pos")
        l_pre, l_pos = pick(ls_rows, f"{tag}_pre"), pick(ls_rows, f"{tag}_pos")
        if m >= "2017-07-01" and (s_pre and s_pos):
            pairs.append((f"Corte {fmt_date_br(m)}\nSentinel-2 10 m", s_pre, s_pos))
        elif l_pre and l_pos:
            pairs.append((f"Corte {fmt_date_br(m)}\nLandsat 30 m", l_pre, l_pos))
    if not pairs:
        return
    fig, axes = plt.subplots(len(pairs), 4, figsize=(15.5, 4.35 * len(pairs) + 0.8), dpi=150, squeeze=False)
    for r_idx, (ptitle, r_pre, r_pos) in enumerate(pairs):
        for c_idx, (row, lbl, mode) in enumerate([
            (r_pre, "ANTES – RGB", "rgb"), (r_pos, "DEPOIS – RGB", "rgb"),
            (r_pre, "ANTES – SWIR1/NIR/Red", "swir"), (r_pos, "DEPOIS – SWIR1/NIR/Red", "swir"),
        ]):
            ax = axes[r_idx, c_idx]
            with rasterio.open(out_dir / row["arquivo_geotiff"]) as src:
                descs = list(src.descriptions)
                data = src.read()
                b = src.bounds
            img = make_rgb(data, descs) if mode == "rgb" else make_swir(data, descs)
            ax.imshow(img, extent=[b.left, b.right, b.bottom, b.top], origin="upper", interpolation="nearest")
            overlay_vectors(ax, poly_utm, alertas, lw_car=1.0, lw_al=1.1, show_slivers=True)
            ax.set_xlim(b.left, b.right)
            ax.set_ylim(b.bottom, b.top)
            ax.set_xticks([])
            ax.set_yticks([])
            ax.set_title(f"{lbl}\n{fmt_date_br(row['data'])} ({row['plataforma'].upper()})", fontsize=8.4, fontweight="bold")
            add_scale_north(ax, (b.left, b.bottom, b.right, b.top), fontsize=6.5)
        axes[r_idx, 0].set_ylabel(ptitle, fontsize=8.8, fontweight="bold", labelpad=10)
    fig.suptitle("Comparação Antes × Depois nos Marcos Críticos", fontsize=13.5, fontweight="bold", y=0.985)
    plt.subplots_adjust(left=0.055, right=0.985, top=0.915, bottom=0.035, wspace=0.05, hspace=0.26)
    fig.savefig(out_path, dpi=150, facecolor="white")
    plt.close(fig)


def render_ndvi_chart(meta, rows, alertas, out_path: pathlib.Path):
    ls = [r for r in rows if r["grupo"] == "landsat_l2" and r["ndvi_imovel_medio"] != "" and float(r["nuvem_imovel_pct"] or 0) <= 10.0 and not r.get("alertas_qualidade")]
    s2 = [r for r in rows if r["grupo"] == "sentinel2" and r["ndvi_imovel_medio"] != "" and float(r["nuvem_imovel_pct"] or 0) <= 10.0 and not r.get("alertas_qualidade")]
    if not ls and not s2:
        return
    interior_cols = [c for c in (rows[0].keys() if rows else []) if c.startswith("ndvi_fid") and c.endswith("_medio")][:4]
    has_bottom = bool(interior_cols)
    fig, axes = plt.subplots(2 if has_bottom else 1, 1, figsize=(13.5, 8.2 if has_bottom else 4.8), dpi=150, sharex=True)
    axes_l = list(np.atleast_1d(axes))
    ax1 = axes_l[0]

    def td(sub):
        return [dt.date.fromisoformat(r["data"]) for r in sub]

    if ls:
        d_ls = td(ls)
        ax1.plot(d_ls, [float(r["ndvi_imovel_medio"]) for r in ls], "-o", color="#2c7fb8", ms=3.8, lw=1.3, label="Landsat L2 (30 m) – Imóvel médio")
        ax1.fill_between(d_ls, [float(r["ndvi_imovel_p10"]) for r in ls], [float(r["ndvi_imovel_p90"]) for r in ls],
                         color="#2c7fb8", alpha=0.14, label="Faixa p10–p90 (Landsat)")
    if s2:
        ax1.plot(td(s2), [float(r["ndvi_imovel_medio"]) for r in s2], "-s", color="#1b7837", ms=4.2, lw=1.4, label="Sentinel-2 L2A (10 m) – Imóvel médio")
    ax1.set_ylabel(f"NDVI (Imóvel – {fmt_pt(meta['imovel_area_utm_ha'],1)} ha)", fontsize=9.5, fontweight="bold")
    ax1.set_ylim(-0.08, 0.96)
    ax1.grid(True, linestyle=":", alpha=0.55)
    ax1.legend(loc="lower left", bbox_to_anchor=(0.0, 1.01), fontsize=8.3, ncol=3, frameon=True)

    if has_bottom:
        ax2 = axes_l[1]
        palette = ["#e31a1c", "#ff7f00", "#6a3d9a", "#1f78b4"]
        for i, col in enumerate(interior_cols):
            fid = col.replace("ndvi_fid", "").replace("_medio", "")
            sub_l = [r for r in ls if r.get(col) not in ("", None)]
            sub_s = [r for r in s2 if r.get(col) not in ("", None)]
            if sub_l:
                ax2.plot(td(sub_l), [float(r[col]) for r in sub_l], "-o", color=palette[i % 4], ms=3.4, lw=1.2, alpha=0.88, label=f"fid {fid} – Landsat")
            if sub_s:
                ax2.plot(td(sub_s), [float(r[col]) for r in sub_s], "--s", color=palette[i % 4], ms=3.6, lw=1.2, alpha=0.88, label=f"fid {fid} – Sentinel-2")
        ax2.set_ylabel("NDVI (Alertas interiores)", fontsize=9.5, fontweight="bold")
        ax2.set_ylim(0.10, 0.92)
        ax2.grid(True, linestyle=":", alpha=0.55)
        ax2.legend(loc="lower left", bbox_to_anchor=(0.0, 1.01), fontsize=8.0, ncol=4, frameon=True)

    marcos = meta.get("marcos", [])
    all_dates = [dt.date.fromisoformat(r["data"]) for r in (ls + s2)]
    d_min, d_max = min(all_dates), max(all_dates)
    span_days = max(30, (d_max - d_min).days)
    for idx_m, m_iso in enumerate(marcos):
        dv = dt.date.fromisoformat(m_iso)
        col = ["#444444", "#7b3294", "#b2182b", "#0868ac"][idx_m % 4]
        for ax in axes_l:
            ax.axvline(dv, color=col, ls="--", lw=1.15, alpha=0.8)
        frac = (dv - d_min).days / span_days
        close_next = (idx_m + 1 < len(marcos) and (dt.date.fromisoformat(marcos[idx_m + 1]) - dv).days < 0.14 * span_days)
        ha = "right" if (frac > 0.78 or close_next) else "left"
        dx = dt.timedelta(days=int((-0.012 if ha == "right" else 0.012) * span_days))
        ax1.text(dv + dx, 0.93 - (idx_m % 2) * 0.08, fmt_date_br(m_iso), color=col, fontsize=7.5, fontweight="bold",
                 ha=ha, va="top", bbox=dict(boxstyle="round,pad=0.14", facecolor="white", alpha=0.9, edgecolor="#dddddd", lw=0.6))

    fig.suptitle(f"Série Temporal de NDVI – {meta['imovel_label']}", fontsize=13, fontweight="bold", y=0.975)
    fig.text(0.5, 0.014, "Apenas cenas com ≤10% de nuvem no imóvel e sem alertas radiométricos.", ha="center", fontsize=8.0, color="#444444")
    plt.subplots_adjust(left=0.065, right=0.98, top=0.885 if has_bottom else 0.82, bottom=0.075, hspace=0.23)
    fig.savefig(out_path, dpi=150, facecolor="white")
    plt.close(fig)


def write_readme(meta: dict, rows: list[dict], alertas: list[dict], out_dir: pathlib.Path):
    audit = meta.get("alertas_audit", {})
    lines = [
        f"# Série Temporal de Sensoriamento Remoto — {meta['imovel_label']}",
        "",
        f"- **Área do imóvel:** `{fmt_pt(meta['imovel_area_utm_ha'],4)} ha` (`{meta['grid_crs']}`) | Albers IBGE (`EPSG:5880`): `{fmt_pt(meta['imovel_area_albers_ha'],4)} ha`",
        f"- **Bioma / janela preferencial:** `{meta['bioma']}` (meses prioritários: `{meta['month_priority'][:6]}`)",
        f"- **Período solicitado:** `{meta['ano_inicio']}` a `{meta['data_fim']}`",
        f"- **Total de cenas processadas:** `{len(rows)}` (`MSS={sum(1 for r in rows if r['grupo']=='landsat_mss')}`, `Landsat L2={sum(1 for r in rows if r['grupo']=='landsat_l2')}`, `Sentinel-2={sum(1 for r in rows if r['grupo']=='sentinel2')}`)",
        "",
    ]
    if alertas:
        lines += [
            "## Auditoria de área dos polígonos de alerta (ex.: PRODES)",
            "",
            f"- **Soma tabela original (`area_km`/`area_ha`):** `{fmt_pt(audit.get('area_tabela_orig_ha'),4)} ha`",
            f"- **Área real recortada bruta (`{meta['grid_crs']}`):** `{fmt_pt(audit.get('area_clip_bruta_utm_ha'),4)} ha`",
            f"- **Área real recortada líquida (sem sobreposição):** `{fmt_pt(audit.get('area_clip_liquida_utm_ha'),4)} ha` (Albers `EPSG:5880`: `{fmt_pt(audit.get('area_clip_liquida_albers_ha'),4)} ha`)",
            f"- **Classificação:** `{audit.get('n_interiores')}` feições interiores (≥ `{fmt_pt(audit.get('min_interior_ha'),2)} ha`) | `{audit.get('n_bordas')}` bordas residuais",
            "",
            "| `fid` | Ano / Classe | Data ref. | Tabela orig. (ha) | **Real clipada UTM (ha)** | Albers (ha) | Tipo |",
            "|---|---|---|---:|---:|---:|---|",
        ]
        for a in alertas:
            lines.append(
                f"| `{a['fid']}` | {a.get('year','')} `{a.get('class_name','')}` | {a.get('image_date','')} | "
                f"{fmt_pt(a.get('area_tabela_orig_ha'),4)} | **{fmt_pt(a.get('area_clip_imovel_ha'),4)}** | "
                f"{fmt_pt(a.get('area_clip_albers_ha'),4)} | {a.get('tipo_feicao','')} |"
            )
        lines.append("")
    lines += [
        "## Como abrir no QGIS",
        f"1. Arraste `vetores/imovel_utm.geojson` (e `vetores/alertas_utm.geojson`, se existir). CRS: `{meta['grid_crs']}`.",
        "2. Arraste os `.tif` de `geotiff/`. Todas as cenas estão alinhadas em grade múltipla de `60 m`.",
        "3. Bandas (`landsat_l2` e `sentinel2`): `1=blue, 2=green, 3=red, 4=nir, 5=swir16, 6=ndvi, 7=qa_mask`.",
        "4. Bandas (`landsat_mss`): `1=green, 2=red, 3=nir08, 4=nir09, 5=ndvi, 6=qa_mask`.",
        "5. `qa_mask`: `0=claro`, `1=nuvem/sombra/cirrus/neve`, `2=nodata/fill`.",
        "",
    ]
    anom = [r for r in rows if r.get("alertas_qualidade")]
    if anom:
        lines += ["## Alertas radiométricos pendentes", ""]
        for r in anom:
            lines.append(f"- `{r['data']}` `{r['id_cena']}` — {r['alertas_qualidade']}")
        lines.append("")
    (out_dir / "README_SERIE_TEMPORAL.md").write_text("\n".join(lines), encoding="utf-8")


def run_plates(out_dir: pathlib.Path):
    paths = common.make_dirs(out_dir)
    meta = json.loads((paths["meta"] / "cenas_selecionadas.json").read_text(encoding="utf-8"))
    with (paths["out"] / "catalogo_serie_temporal.csv").open("r", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f, delimiter=";"))

    poly_utm = shape(json.loads((paths["vec"] / "imovel_utm.geojson").read_text(encoding="utf-8"))["features"][0]["geometry"])
    alertas = []
    al_path = paths["vec"] / "alertas_utm.geojson"
    if al_path.exists():
        for ft in json.loads(al_path.read_text(encoding="utf-8")).get("features", []):
            alertas.append({**ft["properties"], "geom": shape(ft["geometry"])})

    print(f"Gerando {len(rows)} pranchas individuais...", flush=True)
    dir_map = {"landsat_mss": paths["prancha_mss"], "landsat_l2": paths["prancha_ls"], "sentinel2": paths["prancha_s2"]}
    for i, r in enumerate(rows, start=1):
        out_p = dir_map[r["grupo"]] / (pathlib.Path(r["arquivo_geotiff"]).stem + ".png")
        render_individual_plate(r, meta, poly_utm, alertas, paths["out"], out_p)
        if i % 15 == 0 or i == len(rows):
            print(f"  [{i}/{len(rows)}] pranchas prontas", flush=True)

    mss_r = [r for r in rows if r["grupo"] == "landsat_mss"]
    ls_r = [r for r in rows if r["grupo"] == "landsat_l2"]
    s2_r = [r for r in rows if r["grupo"] == "sentinel2"]
    ls_ann = [r for r in ls_r if "_" not in r["slot"]]
    s2_ann = [r for r in s2_r if "_" not in r["slot"]]

    render_mosaic(mss_r, paths["out"], poly_utm, alertas, "rgb", "Série Histórica Landsat MSS (60 m) – NIR/Red/Green",
                  paths["prancha"] / "mosaico_mss_historico.png", cols=5)
    render_mosaic(ls_ann, paths["out"], poly_utm, alertas, "rgb", "Linha do Tempo Anual Landsat (30 m) – RGB",
                  paths["prancha"] / "mosaico_landsat_rgb.png", cols=8)
    render_mosaic(ls_ann, paths["out"], poly_utm, alertas, "swir", "Linha do Tempo Anual Landsat (30 m) – SWIR1/NIR/Red",
                  paths["prancha"] / "mosaico_landsat_swir.png", cols=8)
    render_mosaic(ls_ann, paths["out"], poly_utm, alertas, "ndvi", "Linha do Tempo Anual Landsat (30 m) – NDVI (-0,2 a 0,9)",
                  paths["prancha"] / "mosaico_landsat_ndvi.png", cols=8)
    render_mosaic(s2_ann, paths["out"], poly_utm, alertas, "rgb", "Linha do Tempo Anual Sentinel-2 (10 m) – RGB",
                  paths["prancha"] / "mosaico_sentinel2_rgb.png", cols=5)
    render_mosaic(s2_ann, paths["out"], poly_utm, alertas, "swir", "Linha do Tempo Anual Sentinel-2 (10 m) – SWIR1/NIR/Red",
                  paths["prancha"] / "mosaico_sentinel2_swir.png", cols=5)
    render_mosaic(s2_ann, paths["out"], poly_utm, alertas, "ndvi", "Linha do Tempo Anual Sentinel-2 (10 m) – NDVI (-0,2 a 0,9)",
                  paths["prancha"] / "mosaico_sentinel2_ndvi.png", cols=5)

    interior = [a["geom"] for a in alertas if a.get("tipo_feicao") == "INTERIOR"]
    if interior:
        xs = [g.bounds[0] for g in interior] + [g.bounds[2] for g in interior]
        ys = [g.bounds[1] for g in interior] + [g.bounds[3] for g in interior]
        pad = max(300.0, 0.25 * max(max(xs) - min(xs), max(ys) - min(ys)))
        zb = (min(xs) - pad, min(ys) - pad, max(xs) + pad, max(ys) + pad)
        render_mosaic(s2_ann, paths["out"], poly_utm, alertas, "rgb", "Zoom Alertas Interiores – Sentinel-2 (10 m) RGB",
                      paths["prancha"] / "foco_alertas_interiores_s2_rgb.png", cols=5, zoom_bounds=zb)
        render_mosaic(s2_ann, paths["out"], poly_utm, alertas, "swir", "Zoom Alertas Interiores – Sentinel-2 (10 m) SWIR/NIR/Red",
                      paths["prancha"] / "foco_alertas_interiores_s2_swir.png", cols=5, zoom_bounds=zb)
        render_mosaic(ls_ann, paths["out"], poly_utm, alertas, "swir", "Zoom Histórico Alertas Interiores – Landsat (30 m) SWIR/NIR/Red",
                      paths["prancha"] / "foco_alertas_interiores_ls_swir.png", cols=8, zoom_bounds=zb)

    render_event_pairs(meta, ls_r, s2_r, paths["out"], poly_utm, alertas, paths["prancha"] / "foco_eventos_marcos.png")
    render_ndvi_chart(meta, rows, alertas, paths["prancha"] / "grafico_ndvi_serie_temporal.png")
    write_readme(meta, rows, alertas, paths["out"])
    print("PRANCHAS, MOSAICOS, GRÁFICO E README CONCLUÍDOS.", flush=True)
