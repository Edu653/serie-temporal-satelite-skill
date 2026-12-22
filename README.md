<p align="center">
  <img src="assets/logo.png" alt="Logo Sensoriamento Remoto" width="180" />
</p>

<h1 align="center">Sensoriamento Remoto & Séries Temporais</h1>

<p align="center">
  Skill portável (<code>agentskills.io</code>) e plugin para gerar linhas do tempo históricas de imagens de satélite (<strong>1972 até hoje</strong>) usando catálogos públicos STAC — <strong>sem chave de API</strong> e <strong>sem baixar cenas inteiras</strong>.
</p>

---

## O que ela faz

Automatiza a construção de séries temporais auditadas para imóveis rurais, polígonos ou coordenadas, prontas para **laudos ambientais**, análises de **supressão de vegetação / PRODES**, **Código Florestal** e projetos **QGIS**:

- **Landsat 1–4 MSS (`60 m`, 1972–1983):** reflectância TOA oficial via `mtl.json` (com fallback por radiância/ESUN de Chander et al., 2009) e `NDWI` de McFeeters.
- **Landsat 5/7/8/9 Collection 2 L2 (`30 m`, 1984–presente):** reflectância de superfície calibrada (`DN × 2,75e-5 − 0,2`), `MNDWI`, prevenção automática de `Landsat-9` em fase de comissionamento (pré-`01/02/2022`) e tratamento transparente de `Landsat 7 SLC-off`.
- **Sentinel-2 L2A (`10 m`, 2017–presente):** AWS Earth Search v1 sem assinatura, com guarda contra dupla subtração do offset `+1000` (`earthsearch:boa_offset_applied`).
- **Leitura remota por janela COG:** baixa apenas o recorte do imóvel + entorno (`~600 m`) em grade unificada múltipla de `60 m` (zero desalinhamento entre sensores).
- **CRS e bioma automáticos:** detecta `SIRGAS 2000 / UTM` para qualquer ponto do Brasil (com conferência em `EPSG:5880` Albers IBGE) e seleciona janela sazonal por bioma (`pampa`, `cerrado`, `amazonia`, `caatinga`, `mata_atlantica`, `pantanal` ou `--meses`).
- **Auditoria real de alertas (`--alertas`):** recalcula a área intersectada pela geometria (bruta e líquida sem sobreposição), separa feições `INTERIOR` (`≥ 0,5 ha`) de `BORDA_RESIDUAL` e corrige o problema clássico de `area_km` não recalculada após recorte.
- **QA de nuvem por polígono e detector de anomalias:** avalia `QA_PIXEL`/`SCL` diretamente dentro do imóvel (em ondas com parada antecipada) e detecta listras de calibração (`dx/dy`), `NDVI p90 >= 0,985` e offset negativo.

## Estrutura do repositório

```text
.
├── plugin.json                              # Manifesto de plugin (Antigravity)
├── assets/logo.png                          # Ícone 512x512 transparente
├── requirements.txt                         # Dependências Python leves
├── LICENSE                                  # Licença MIT
└── skills/
    └── serie-temporal-satelite/
        ├── SKILL.md                         # Instruções principais da skill
        ├── references/
        │   ├── metodologia_e_armadilhas.md  # Catálogos, calibração, QA e escalas fixas
        │   └── guias_biomas_e_qgis.md       # Janelas por bioma, QGIS e fontes extras
        └── scripts/
            ├── gerar_serie_temporal.py      # CLI unificado (tudo|buscar|baixar|pranchas|validar)
            ├── buscar_cenas.py              # Seleção STAC + QA por polígono
            ├── baixar_processar.py          # Recortes COG, NDVI/MNDWI, CSV e anomalias
            ├── gerar_pranchas.py            # Pranchas, mosaicos, zooms, gráfico e README
            └── common.py                    # Vetores, CRS, grade, biomas e assinatura MPC
```

## Requisitos

Python 3.10+ e as bibliotecas leves de `requirements.txt`:

```bash
python -m pip install -r requirements.txt
```

Não exige chave de API, conta no Google Earth Engine nem instalação binária pesada (`geopandas`/`fiona`).

## Instalação em agentes de IA

### Antigravity (plugin completo)
Copie a pasta do repositório para:
- Windows: `%USERPROFILE%\.gemini\config\plugins\sensoriamento-remoto`
- Linux/macOS: `~/.gemini/config/plugins/sensoriamento-remoto`

### Claude Code / Codex / Cursor / Gemini CLI (skill avulsa)
Copie apenas `skills/serie-temporal-satelite/` para a pasta de skills do seu agente:

```powershell
# Windows PowerShell
$src = ".\skills\serie-temporal-satelite"
foreach ($dst in @("$env:USERPROFILE\.claude\skills", "$env:USERPROFILE\.codex\skills", "$env:USERPROFILE\.cursor\skills", "$env:USERPROFILE\.agents\skills")) {
    New-Item -ItemType Directory -Path $dst -Force | Out-Null
    Copy-Item -LiteralPath $src -Destination (Join-Path $dst "serie-temporal-satelite") -Recurse -Force
}
```

## Uso rápido (CLI)

**Modo imóvel (`.kml`, `.kmz`, `.shp` ou `.geojson`) + alertas opcionais (ex.: PRODES):**
```bash
python skills/serie-temporal-satelite/scripts/gerar_serie_temporal.py tudo \
  --imovel "caminho/imovel.kml" \
  --alertas "caminho/prodes_corte.shp" \
  --marcos "2008-07-22" \
  --saida "caminho/SERIE_TEMPORAL"
```

**Modo ponto + raio (sem polígono):**
```bash
python skills/serie-temporal-satelite/scripts/gerar_serie_temporal.py tudo \
  --lat -15.5 --lon -55.5 --raio-m 1200 \
  --bioma cerrado \
  --saida "caminho/SERIE_TEMPORAL"
```

**Substituir uma cena específica com nuvem residual ou defeito:**
```bash
python skills/serie-temporal-satelite/scripts/gerar_serie_temporal.py tudo \
  --imovel "caminho/imovel.kml" \
  --excluir-cenas "ID_STAC_1,ID_STAC_2" \
  --saida "caminho/SERIE_TEMPORAL"
```

Use `--help` em qualquer subcomando (`tudo`, `buscar`, `baixar`, `pranchas`, `validar`).

## Saídas geradas

- `catalogo_serie_temporal.csv` (UTF-8-BOM, separador `;`, pronto para Excel PT-BR) e `alertas_resumo_zonais.csv`
- `vetores/imovel_utm.geojson`, `vetores/alertas_utm.geojson` e `vetores/auditoria_alertas.json`
- `geotiff/{landsat_mss,landsat_l2,sentinel2}/*.tif` (grade alinhada em múltiplos de `60 m`, banda `qa_mask` inclusa)
- `pranchas/` — pranchas individuais (`RGB`, `SWIR1–NIR–Red`, `NDVI` em escala fixa `-0,2` a `0,9`), mosaicos cronológicos, zooms nos alertas interiores, pares antes × depois (`foco_eventos_marcos.png`) e gráfico de NDVI (`grafico_ndvi_serie_temporal.png`)
- `README_SERIE_TEMPORAL.md` — resumo da metodologia, lacunas, auditoria de área e guia de abertura no QGIS

## Fontes de dados públicos

- **USGS / NASA Landsat Collection 2 (L1 MSS e L2 TM/ETM+/OLI)** via [Microsoft Planetary Computer STAC](https://planetarycomputer.microsoft.com/)
- **ESA Copernicus Sentinel-2 L2A** via [Element 84 Earth Search STAC](https://earth-search.aws.element84.com/v1)

> **Observação:** mosaicos gratuitos Planet/NICFI cobrem apenas a faixa tropical (`±30°`); no sul do Brasil esta skill utiliza Landsat + Sentinel-2 (e documenta o acesso complementar ao CBERS-4A do INPE em `guias_biomas_e_qgis.md`).

## Licença

[MIT](LICENSE) — Eduardo Mota.
