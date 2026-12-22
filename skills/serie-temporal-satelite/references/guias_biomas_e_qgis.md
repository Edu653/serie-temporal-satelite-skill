# Janelas Sazonais por Bioma, QGIS e Fontes Complementares

## 1. Presets sazonais (`--bioma`)

| Bioma | Meses prioritários (ordem decrescente) | Justificativa técnica |
|---|---|---|
| `pampa` | `11, 10, 12, 1, 2, 3, 9, 4` | Primavera/verão: maior contraste entre campo nativo/APP e solo preparado/lavoura; alinhado às datas de referência do PRODES Pampa (out/nov). |
| `cerrado` | `7, 6, 8, 5, 9, 10, 4` | Estação seca: nuvens mínimas e forte contraste mata/cerradão × pasto seco/solo exposto. |
| `amazonia` | `8, 7, 9, 6, 10, 5` | Estação seca amazônica (alinhada ao período PRODES). |
| `caatinga` | `9, 8, 10, 7, 11, 6` | Estação seca para maior clareza ótica; para diferenciar vegetação decídua saudável de supressão, complemente com `--meses "3,4,5,2"` (estação chuvosa). |
| `mata_atlantica` | `7, 8, 6, 9, 5, 10` | Inverno/início da primavera com menor nebulosidade costeira. |
| `pantanal` | `8, 7, 9, 6, 10, 5` | Vazante/seca (menor lâmina d'água e pouca nuvem). |

*(Dica: em regiões de dupla safra ou transição, rode uma segunda saída em outra estação passando `--meses` e comparando os CSVs.)*

## 2. Como abrir os produtos no QGIS

1. Arraste `vetores/imovel_utm.geojson` e (se existir) `vetores/alertas_utm.geojson`. Já estão no `EPSG` métrico SIRGAS 2000 / UTM adequado ao imóvel.
2. Arraste os `.tif` desejados de `geotiff/`. Todos compartilham a mesma grade alinhada.
3. Simbologia raster recomendada:
   - **RGB (L2 / S2):** `R = banda 3`, `G = banda 2`, `B = banda 1`, mínimo `0.015`, máximo `0.26`.
   - **Falsa-Cor SWIR1–NIR–Red (L2 / S2):** `R = banda 5`, `G = banda 4`, `B = banda 3`.
   - **Falsa-Cor MSS:** `R = banda 3 (nir08)`, `G = banda 2 (red)`, `B = banda 1 (green)`.
   - **NDVI:** banda simples falsa-cor (`banda 6` em L2/S2; `banda 5` em MSS), interpolação linear fixa **`-0.2` a `0.9`**.

## 3. Fontes gratuitas complementares (quando precisar de mais detalhe)

- **INPE / Brazil Data Cube STAC (`https://data.inpe.br/bdc/stac/v1/collections`):** acervo público com `CB4A-WPM-L4-DN-1` (**CBERS-4A WPM**, `2 m` pancromático / `8 m` multiespectral) e `CB4-PAN10M-L2-DN-1`. Ótimo para detalhar eventos pós-2020.
- **MapBiomas Brasil:** mapas anuais de uso e cobertura do solo (`30 m`, desde `1985`) úteis como camada temática complementar ao sensoriamento ótico.
- **Google Earth Pro (imagens históricas) / Esri Wayback:** úteis para conferência visual em alta resolução (≤ 1 m) em cortes críticos (ex.: `2004–2008`, `2019`, `2022`), lembrando que não substituem séries calibradas com infravermelho/NDVI.
- **Limitação Planet / NICFI:** mosaicos mensais gratuitos NICFI cobrem apenas a faixa tropical (`±30°` de latitude). No extremo sul do Brasil (ex.: Pelotas/Capão do Leão em `-31,8°`), **não há cobertura NICFI**.
