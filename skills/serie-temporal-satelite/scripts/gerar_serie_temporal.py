"""CLI unificado para geração automatizada de séries temporais Landsat MSS/L2 + Sentinel-2."""

import argparse
import csv
import json
import pathlib
import sys

import numpy as np
import rasterio

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import buscar_cenas
import baixar_processar
import gerar_pranchas


def validate_outputs(out_dir: pathlib.Path) -> int:
    meta_p = out_dir / "_metadata" / "cenas_selecionadas.json"
    csv_p = out_dir / "catalogo_serie_temporal.csv"
    if not meta_p.exists() or not csv_p.exists():
        print("ERRO: _metadata/cenas_selecionadas.json ou catalogo_serie_temporal.csv ausentes.")
        return 1
    meta = json.loads(meta_p.read_text(encoding="utf-8"))
    expected_epsg = int(meta["grid_crs"].split(":")[-1])
    tifs = sorted((out_dir / "geotiff").rglob("*.tif"))
    pngs_ind = sorted(p for p in (out_dir / "pranchas").rglob("*.png") if p.parent != out_dir / "pranchas")
    pngs_top = sorted(p for p in (out_dir / "pranchas").glob("*.png"))
    with csv_p.open(encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f, delimiter=";"))

    bad = []
    for p in tifs:
        try:
            with rasterio.open(p) as src:
                if src.crs.to_epsg() != expected_epsg:
                    bad.append(f"{p.name}: CRS {src.crs.to_epsg()} != {expected_epsg}")
                arr = src.read()
                if not np.isfinite(arr).any():
                    bad.append(f"{p.name}: todos os pixels NaN")
                if "ndvi" in src.descriptions:
                    nv = arr[src.descriptions.index("ndvi")]
                    fv = nv[np.isfinite(nv)]
                    if fv.size and (float(fv.min()) < -1.001 or float(fv.max()) > 1.001):
                        bad.append(f"{p.name}: NDVI fora de [-1,1]")
        except Exception as e:
            bad.append(f"{p.name}: erro leitura {e}")

    anom = [r for r in rows if r.get("alertas_qualidade")]
    print(f"VALIDAÇÃO — {out_dir}")
    print(f"  CRS alvo: {meta['grid_crs']} | GeoTIFFs: {len(tifs)} ({sum(p.stat().st_size for p in tifs)/1e6:.2f} MB)")
    print(f"  CSV: {len(rows)} linhas | Pranchas individuais: {len(pngs_ind)} | Consolidados/mosaicos: {len(pngs_top)}")
    print(f"  Erros técnicos: {len(bad)} | Alertas radiométricos: {len(anom)}")
    for b in bad:
        print(f"  [ERRO] {b}")
    for r in anom:
        print(f"  [ALERTA] {r['data']} | {r['id_cena']} | {r['alertas_qualidade']}")
    if bad:
        return 2
    if anom:
        return 3
    return 0


def parse_args():
    ap = argparse.ArgumentParser(description="Série temporal de satélite (Landsat MSS/L2 + Sentinel-2, 1972-presente)")
    sub = ap.add_subparsers(dest="cmd", required=True)

    def add_search_args(p):
        p.add_argument("--imovel", help="Arquivo vetorial do imóvel (.kml, .kmz, .shp ou .geojson)")
        p.add_argument("--lat", type=float, help="Latitude (modo ponto + --raio-m)")
        p.add_argument("--lon", type=float, help="Longitude (modo ponto + --raio-m)")
        p.add_argument("--raio-m", type=float, default=1000.0, help="Raio em metros no modo ponto (padrão: 1000)")
        p.add_argument("--alertas", help="Polígonos de alerta/referência opcional (ex.: PRODES, embargos)")
        p.add_argument("--min-interior-ha", type=float, default=0.5, help="Limiar para separar interior vs borda residual (padrão: 0.5 ha)")
        p.add_argument("--saida", required=True, help="Pasta de saída (cria subpastas geotiff/, pranchas/, vetores/)")
        p.add_argument("--epsg", help="Sobrescrever CRS métrico (ex.: EPSG:31982). Padrão: autodetectado")
        p.add_argument("--buffer-m", type=float, default=600.0, help="Margem de entorno em metros (padrão: 600)")
        p.add_argument("--bioma", default="auto",
                       choices=["auto", "pampa", "cerrado", "amazonia", "caatinga", "mata_atlantica", "pantanal"],
                       help="Preset sazonal (padrão: auto)")
        p.add_argument("--meses", help="Ordem preferencial de meses separados por vírgula (ex.: 6,7,8,5,9)")
        p.add_argument("--ano-inicio", type=int, default=1972, help="Ano inicial (padrão: 1972)")
        p.add_argument("--ano-fim", type=int, help="Ano final (padrão: ano atual)")
        p.add_argument("--data-fim", help="Data máxima ISO YYYY-MM-DD (padrão: hoje)")
        p.add_argument("--marcos", help="Datas críticas ISO separadas por vírgula (ex.: 2008-07-22,2019-10-09)")
        p.add_argument("--sem-auto-marcos", action="store_true", help="Não extrair datas de marcos automaticamente de --alertas")
        p.add_argument("--sem-mss", action="store_true", help="Pular Landsat MSS (1972-1983)")
        p.add_argument("--sem-sentinel", action="store_true", help="Pular Sentinel-2 (2017+)")
        p.add_argument("--excluir-cenas", help="IDs STAC a excluir separados por vírgula (ex.: cena defeituosa)")
        p.add_argument("--max-nuvem-global", type=float, default=35.0, help="Pré-filtro STAC de nuvem global (padrão: 35)")

    p_tudo = sub.add_parser("tudo", help="Executa buscar + baixar + pranchas + validar")
    add_search_args(p_tudo)
    p_tudo.add_argument("--workers", type=int, default=4, help="Threads para download de COGs (padrão: 4)")

    p_b = sub.add_parser("buscar", help="Apenas busca cenas limpas e audita vetores")
    add_search_args(p_b)

    p_d = sub.add_parser("baixar", help="Apenas baixa recortes GeoTIFF e calcula CSV")
    p_d.add_argument("--saida", required=True)
    p_d.add_argument("--workers", type=int, default=4)

    p_p = sub.add_parser("pranchas", help="Apenas gera pranchas PNG, mosaicos, gráfico e README")
    p_p.add_argument("--saida", required=True)

    p_v = sub.add_parser("validar", help="Valida integridade dos GeoTIFFs, CSV e anomalias radiométricas")
    p_v.add_argument("--saida", required=True)

    return ap.parse_args()


def main():
    args = parse_args()
    out_dir = pathlib.Path(args.saida)
    if args.cmd in ("buscar", "tudo"):
        meses = [int(x.strip()) for x in args.meses.split(",") if x.strip()] if args.meses else None
        marcos = [x.strip() for x in args.marcos.split(",") if x.strip()] if args.marcos else None
        excluir = {x.strip() for x in args.excluir_cenas.split(",") if x.strip()} if args.excluir_cenas else None
        buscar_cenas.run_search(
            out_dir=out_dir,
            imovel=args.imovel,
            lat=args.lat,
            lon=args.lon,
            raio_m=args.raio_m,
            alertas_path=args.alertas,
            min_interior_ha=args.min_interior_ha,
            epsg_override=args.epsg,
            buffer_m=args.buffer_m,
            bioma=args.bioma,
            meses=meses,
            ano_inicio=args.ano_inicio,
            ano_fim=args.ano_fim,
            data_fim=args.data_fim,
            marcos=marcos,
            auto_marcos_alertas=not args.sem_auto_marcos,
            incluir_mss=not args.sem_mss,
            incluir_sentinel=not args.sem_sentinel,
            excluir_cenas=excluir,
            max_nuvem_global=args.max_nuvem_global,
        )
    if args.cmd in ("baixar", "tudo"):
        baixar_processar.run_download(out_dir, max_workers=args.workers)
    if args.cmd in ("pranchas", "tudo"):
        gerar_pranchas.run_plates(out_dir)
    if args.cmd in ("validar", "tudo"):
        rc = validate_outputs(out_dir)
        if args.cmd == "validar":
            sys.exit(rc)


if __name__ == "__main__":
    main()
