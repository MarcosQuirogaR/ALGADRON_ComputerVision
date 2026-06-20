# ALGADRON — Figure & Table Generation

Self-contained scripts that produce every figure and table in the manuscript directly from the raw ENVI BIP orthomosaics. No data is bundled; run locally against your cubes.

## Setup

From the repository root:

```bash
uv sync
```

## Run everything

```bash
cd scripts
uv run python run_all.py --input path/to/Zona_Captura_27-44_mosaic.bip.hdr
```

Outputs land in `mdpi-report/figures/` (PNG figures + CSV tables), overwriting the scaffolding placeholders. Re-run per flight by changing `--input`.

## Run a single stage

| Script | Produces |
|---|---|
| `01_overview.py`   | Fig. 1 true-colour ortho, Fig. 1b spectral profile |
| `02_mnf.py`        | Fig. 2 MNF scree, Fig. 3 eigenimages |
| `03_indices.py`    | Fig. 4 twelve-index facet grid |
| `04_endmembers.py` | Fig. 5 endmember spectra, Fig. 6 simplex, Table 3 spectral angles (CSV); writes `endmembers.npy` |
| `05_abundance.py`  | Fig. 7 abundance maps, Fig. 8 classification, Table 4 areas (CSV); writes `abundance.npy` |
| `06_classify_areas.py` | Separability-gated hard classification and per-class areas |
| `07_ablation.py`   | Synthetic extraction ablation benchmark (Section 4.7) |
| `08_tiles.py`      | Spatial extent / tile partitioning analysis (Section 5.1) |
| `09_stratification.py` | Paired index-stratification test (Section 4.8) |
| `10_baseline_sam.py` | SAM baseline classifier comparison (Section 5.2) |
| `11_consensus_rmse.py` | Synthetic mixture FCLS validation (Section 3.6) |
| `12_material_cover.py` | Endmember-completeness test and composition-resolved cover: residual closure figure, corrected abundance and classification maps, reconciliation figure, Tables 5–7 |

## Core Package (`algadron_hsi`)

- `algadron_hsi/io.py` — streaming ENVI BIP reader (O(B²) memory, any scene size)
- `algadron_hsi/mnf.py` — shift-difference noise + generalised-eigenproblem MNF
- `algadron_hsi/indices.py` — 12 radiometric indices, nearest-band resolution
- `algadron_hsi/unmixing.py` — VCA + simplex-projected-gradient FCLS
- `algadron_hsi/consensus.py` — half-sample resample consensus extractor
- `algadron_hsi/separability.py` — pairwise spectral angle metrics
- `algadron_hsi/synthetic.py` — synthetic scene generator
- `algadron_hsi/viz.py` — shared figure style
