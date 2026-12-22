# Metodologia, Calibração e Armadilhas Reais

## 1. Catálogos STAC públicos utilizados (sem chave de API)

| Grupo | Endpoint STAC | Coleção | Período | Resolução | Bandas salvas |
|---|---|---|---|---:|---|
| **Landsat 1–4 MSS** | `planetarycomputer.microsoft.com/api/stac/v1/search` (SAS grátis) | `landsat-c2-l1` | 1972–1983 | 60 m | `green, red, nir08, nir09, ndvi, qa_mask` |
| **Landsat 5/7/8/9 L2** | `planetarycomputer.microsoft.com/api/stac/v1/search` (SAS grátis) | `landsat-c2-l2` | 1984–presente | 30 m | `blue, green, red, nir08, swir16, ndvi, qa_mask` |
| **Sentinel-2 L2A** | `earth-search.aws.element84.com/v1/search` (S3 público) | `sentinel-2-l2a` | 2017–presente | 10 m (`swir16`/`scl` de 20 m) | `blue, green, red, nir, swir16, ndvi, qa_mask` |

*(Por que Planetary Computer para Landsat e Earth Search para S2? Ambos são gratuitos e sem cadastro; no MPC o SAS signing evita `requester-pays` da AWS em Landsat, e no Earth Search os COGs de Sentinel-2 ficam abertos em `us-west-2` sem assinatura.)*

## 2. Fórmulas exatas de calibração radiométrica

### Sentinel-2 L2A (AWS Earth Search v1)
- A ESA passou a somar `+1000` DN (`+0.1` reflectância) a partir da Processing Baseline `04.00` (jan/2022).
- **Armadilha crítica:** no Earth Search v1, os COGs frequentemente **já vêm com o offset removido** (`earthsearch:boa_offset_applied: true`), mas o campo `raster:bands[0].offset` pode continuar listando `-0.1`. Aplicar `-0.1` cegamente gera reflectância negativa e corrompe o NDVI de 2021–presente.
- **Regra segura (implementada em `baixar_processar.py`):**
  - `scale = 0.0001`, `DN == 0 → NaN`
  - `offset = -0.1` **somente se** `float(s2:processing_baseline) >= 4.0` **E** `earthsearch:boa_offset_applied is False`
  - Caso contrário, `offset = 0.0` (zero-based).

### Landsat Collection 2 Level-2 (L5/L7/L8/L9)
- `DN == 0 → NaN`
- `reflectância = DN * 2.75e-5 - 0.2`
- **Não** recorte agressivamente para `[0, 1]` antes do cálculo de NDVI (pequenos valores levemente negativos de água/correção atmosférica são filtrados por `>= -0.05` e `denom > 1e-4`).

### Landsat Collection 2 Level-1 MSS (1972–1983)
- Sem banda azul e sem SWIR (falsa-cor obrigatória **`NIR08 – Red – Green`**; água via `NDWI McFeeters = (Green - NIR08)/(Green + NIR08)`).
- Numeração no `mtl.json`:
  - **Landsat 1–3 MSS:** `green=4, red=5, nir08=6, nir09=7`
  - **Landsat 4–5 MSS:** `green=1, red=2, nir08=3, nir09=4`
- Fórmula TOA preferencial (quando `REFLECTANCE_MULT_BAND_x` existe):
  $$\rho_{\text{TOA}} = \frac{M_{\rho}\cdot DN + A_{\rho}}{\sin(\text{SUN\_ELEVATION})}$$
- Fallback por radiância + tabela ESUN (Chander, Markham & Helder, 2009) em `common.py` caso `REFLECTANCE_MULT` esteja ausente.
- Sempre marcar os valores MSS como **reflectância TOA** (não comparável diretamente 1:1 com reflectância de superfície L2 BOA, mas excelente para tendência relativa e uso do solo histórico).

## 3. Máscaras de qualidade (`qa_mask`)

Nos GeoTIFFs gerados:
- `0` = pixel claro válido
- `1` = nuvem / sombra / cirrus / neve / defeituoso
- `2` = `nodata` / preenchimento (inclui faixas SLC-off do Landsat 7)

Mapeamento de origem:
- **Landsat `QA_PIXEL` (USGS C2):** bit `0` = Fill (`2`); bits `1` (dilated cloud), `2` (cirrus), `3` (cloud), `4` (cloud shadow), `5` (snow) = inválido (`1`).
- **Sentinel-2 `SCL`:** `0` = no data (`2`); `{1, 3, 8, 9, 10, 11}` = inválido (`1`); demais (`2, 4, 5, 6, 7`) = claro (`0`).

## 4. Armadilhas reais já observadas e prevenções no código

1. **Nuvem global enganosa:** cenas com `2,6%` de nuvem global podem ter `12–60%` sobre o imóvel; cenas com `20–34%` global podem ter `0,0%` sobre o imóvel. `buscar_cenas.py` verifica pixels reais em ondas (`2 → 4 → 4`) com parada antecipada.
2. **`area_km` obsoleta após corte espacial:** shapefiles cortados no QGIS (ex.: DesagregaBiomasBR) mantêm a área do polígono inteiro original. `common.load_alertas` sempre intersecta e recalcula em **UTM SIRGAS 2000** e **Albers IBGE (`EPSG:5880`)**, separando `INTERIOR` (`>= 0,5 ha`) de `BORDA_RESIDUAL`.
3. **Defeito de comissionamento Landsat-9 (nov/2021):** `LC09_L2SP_222082_20211120_02_T1` aparece como Tier 1 e baixa nuvem no MPC, mas contém listras verticais coloridas severas. Prevenção dupla: penalização de `landsat-9` antes de `2022-02-01` **e** detector automático de razão de gradiente `dx/dy` + `p90 >= 0.985` em `baixar_processar.py`.
4. **Grade desalinhada entre resoluções:** `common.compute_grid` arredonda o bbox com buffer para múltiplos exatos de `60 m` (MMC de `10, 20, 30 e 60 m`), evitando deslocamento subpixel entre sensores.
5. **Dependência pesada no Windows:** evite `geopandas`/`fiona`/`odc-stac` quando não necessários; `rasterio + pyproj + shapely + pyshp + matplotlib + numpy + requests` instala em ~20 s sem conflito binário.
6. **Subpixel em bordas residuais:** polígonos `< 0,5 ha` têm poucos pixels em 30 m (`1 px = 0,09 ha`). O script usa `all_touched=True` apenas para amostragem de bordas no resumo zonal e os omite do gráfico principal de NDVI.

## 5. Escalas visuais fixas (comparabilidade temporal)

- **RGB:** `R [0.015, 0.26]`, `G [0.015, 0.25]`, `B [0.015, 0.22]`, `gamma=0.82`.
- **Falsa-Cor SWIR1–NIR–Red (L2/S2):** `R=SWIR1 [0.02, 0.46]`, `G=NIR [0.03, 0.52]`, `B=Red [0.015, 0.26]`, `gamma=0.90` (solo exposto/arado = rosa/magenta; mata densa = verde escuro vivo; campo nativo = verde oliva; água = preto/azul marinho).
- **Falsa-Cor MSS (NIR08–Red–Green):** `R=NIR08 [0.04, 0.48]`, `G=Red [0.03, 0.30]`, `B=Green [0.03, 0.25]`, `gamma=0.92` (vegetação = vermelho/vinho; água = azul escuro/preto; solo exposto = ciano/claro).
- **NDVI:** rampa fixa `-0,20` a `+0,90`.
