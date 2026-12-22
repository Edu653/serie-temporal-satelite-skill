---
name: serie-temporal-satelite
description: Use when building a remote sensing or historical satellite time series for a property, polygon, or coordinate (série temporal de satélite, sensoriamento remoto, supressão de vegetação, desmatamento, PRODES, Código Florestal, Landsat, Sentinel-2, NDVI, KML/CAR, laudo ambiental), without paid APIs.
---

# Série Temporal de Satélite (1972–presente)

## Princípio central

Construir séries históricas confiáveis usando **leitura remota por janela COG** nos catálogos públicos STAC (Microsoft Planetary Computer + AWS Earth Search, zero API keys), validando nuvem **por pixel dentro do imóvel**, recalculando áreas reais em projeção métrica e inspecionando visualmente antes de entregar.

Referências técnicas sob demanda:
- Armadilhas radiométricas, fórmulas de calibração, QA bitmasks e anomalias: [metodologia_e_armadilhas.md](./references/metodologia_e_armadilhas.md)
- Janelas sazonais por bioma, abertura no QGIS e fontes complementares: [guias_biomas_e_qgis.md](./references/guias_biomas_e_qgis.md)

## Pré-requisitos

Verifique (ou instale, se ausente) as dependências leves:
```powershell
python -c "import rasterio, pyproj, matplotlib, shapefile, shapely, numpy, requests"
# Se faltar algum:
python -m pip install rasterio pyproj matplotlib pyshp shapely numpy requests
```

## Execução (CLI único)

Chame sempre o script pelo interpretador `python` (nunca por caminho executável nu):

```powershell
python "<pasta-da-skill>\scripts\gerar_serie_temporal.py" tudo `
  --imovel "C:\caminho\imovel.kml" `
  --alertas "C:\caminho\prodes_corte.shp" `
  --marcos "2008-07-22" `
  --saida "C:\caminho\SERIE_TEMPORAL"
```

### Condicionais de uso
- **Sem polígono do imóvel (apenas ponto):** substitua `--imovel` por `--lat <lat> --lon <lon> --raio-m <metros>`.
- **Sem shapefile de alertas/PRODES:** omita `--alertas`; o script gera a série completa do imóvel normalmente.
- **Bioma / janela sazonal:** `--bioma auto` detecta pela coordenada e imprime no log; sempre confirme e use `--bioma pampa|cerrado|amazonia|caatinga|mata_atlantica|pantanal` ou `--meses "6,7,8,5,9"` se o usuário pedir outra estação.
- **Substituir cena defeituosa ou com nuvem residual:** reexecute com `--excluir-cenas "<ID_STAC_1>,<ID_STAC_2>"` (os GeoTIFFs válidos já baixados ficam em cache e não são baixados de novo).
- **Subcomandos independentes:** `buscar`, `baixar`, `pranchas`, `validar` (use `--help` para ver todas as flags).
- **Latitudes fora de ±30° (ex.: RS/SC/PR):** não prometa Planet/NICFI gratuito (restrito aos trópicos); use Landsat + Sentinel-2 (e CBERS-4A INPE se solicitado).

## Regras obrigatórias de qualidade (sem exceção)

| Regra | O que fazer |
|---|---|
| **Nuvem por polígono** | Nunca escolha cenas apenas por `eo:cloud_cover` global. Uma cena com `2,6%` global pode ter `12–60%` de nuvem sobre o imóvel (e vice-versa). |
| **Área real recalculada** | Nunca copie `area_km`/`area_ha` da tabela de um shapefile recortado para o laudo. Recalcule pela geometria intersectada em UTM SIRGAS 2000 e confira com `EPSG:5880`, separando `INTERIOR` (`>= 0,5 ha`) de `BORDA_RESIDUAL` e reportando área líquida (sem sobreposição). |
| **Calibração Earth Search S2** | Nunca aplique `offset = -0.1` cegamente lendo `raster:bands.offset`. Só aplique `-0.1` se `s2:processing_baseline >= 4.0` **E** `earthsearch:boa_offset_applied` for `False`. |
| **Landsat-9 pré-operação** | Evite cenas `landsat-9` anteriores a `01/02/2022` (mesmo com tag `T1`, há cenas com listras verticais de comissionamento). Prefira `landsat-8`. |
| **Landsat 7 SLC-off** | Use `landsat-7` pós-`01/06/2003` apenas quando faltar L5/L8/L9 (ex.: `2012`) e marque explicitamente `SLC-OFF`. |
| **Escala física fixa** | Nunca auto-escale RGB/SWIR ou `vmin/vmax` do NDVI por ano. Use sempre stretch físico fixo e NDVI `-0,2` a `0,9`. |
| **Inspeção visual obrigatória** | `exit code 0` não garante qualidade. Rode `validar` **e** abra visualmente ao menos: mosaicos `RGB`/`SWIR`/`NDVI`, `foco_eventos_marcos.png`, `grafico_ndvi_serie_temporal.png` e qualquer cena com alerta radiométrico ou nuvem residual. |

### Tabela anti-racionalização

| Tentação / pressão | Realidade |
|---|---|
| "A audiência é urgente, filtre só por `eo:cloud_cover < 5%`." | `QA_PIXEL`/`SCL` por janela HTTP leva segundos e evita entregar imagem nublada no meio do processo. |
| "O shapefile já tem `area_km`, vou usar direto no cabeçalho." | Plugins de corte (ex.: DesagregaBiomasBR) frequentemente preservam a área pré-corte (ex.: `71,52 ha` na tabela vs. `15,68 ha` reais). |
| "O script saiu com código 0 e 71 TIFFs, não preciso abrir as imagens." | Código 0 não detecta listras de calibração, neblina não mascarada, sobreposição de legenda ou defeito de offset. |
| "Vou forçar uma cena ruim para não deixar ano em branco." | Lacunas reais (ex.: MSS 1972/1976–1978, L7 2012 SLC-off) devem ser declaradas com transparência. |

### Sinais de alerta (pare e verifique)
- `ndvi_imovel_p90 >= 0.985` ou `red_p50 < -0.005` ou `SUSPEITA_LISTRAS` na saída de `validar`.
- Queda brusca de `% água (MNDWI)` fora de ano de seca severa.
- `area_tabela_orig_ha` divergindo > `2%` de `area_clip_liquida_utm_ha`.
- Diferença súbita de brilho ou NDVI `|Δ| > 0,10` exatamente na transição de sensor (`MSS→L5`, `L5→L8`, `2021→2022` no S2).

## Entregáveis obrigatórios e formato da resposta

Antes de responder, confirme a existência de:
1. `catalogo_serie_temporal.csv` (UTF-8-BOM, `;`) e `alertas_resumo_zonais.csv` (quando houver `--alertas`);
2. `vetores/imovel_utm.geojson`, `vetores/alertas_utm.geojson` (se aplicável) e `vetores/auditoria_alertas.json`;
3. `geotiff/{landsat_mss,landsat_l2,sentinel2}/*.tif` (grade alinhada múltipla de `60 m`, CRS métrico SIRGAS 2000 / UTM);
4. `pranchas/` com pranchas individuais + mosaicos `RGB`/`SWIR`/`NDVI` + zoom de alertas interiores + `foco_eventos_marcos.png` + `grafico_ndvi_serie_temporal.png`;
5. `README_SERIE_TEMPORAL.md`.

No resumo final ao usuário, reporte sempre:
- **Identificação, CRS adotado, bioma/meses preferenciais e total de cenas por sensor**;
- **Auditoria de área** (se houver `--alertas`): tabela original × área real recortada líquida (UTM e `EPSG:5880`), separando interiores de bordas residuais;
- **Janelas temporais comprovadas** de supressão/alteração (com datas exatas, sensores e NDVI) e uso anterior a marcos legais (ex.: `22/07/2008`);
- **Lacunas, ressalvas e cenas substituídas** com total transparência;
- **Links clicáveis** para pasta, CSV, GeoJSONs e mosaicos/gráficos principais.
