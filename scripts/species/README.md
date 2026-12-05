# Species pipeline: controlled plots → beach

Four macroalgae (SP1 *Ulva* spp., SP2 *Saccorhiza polyschides*, SP3 *Codium* spp.,
SP4 *Gongolaria baccata*) mounted on a tarp following `mounting_plan_v1_0_8.csv`,
flown five times (V01–V05) plus one alternative pass of V01 (Ourense, Sep–Oct 2026),
then transferred to the Praia da Ladeira beach mosaics (April 2026).

## Data locations (override with environment variables)

| Variable | Default | Content |
|---|---|---|
| `ALGADRON_LAB` | `C:\Users\Marcos\Offline Data\ALGADRON\hyperspectral\lab` | `principales/`, `alternativas/` delivery folders (Stage-5 BIP, 1 cm) |
| `ALGADRON_BEACH` | `C:\Users\Marcos\Offline Data\ALGADRON\hyperspectral` | `flight-1/`, `flight-2/` beach mosaics (2 cm) |
| `ALGADRON_CACHE` | `C:\Users\Marcos\Offline Data\ALGADRON\cache\species` | all intermediates and JSON results |

## Run order

Run from this folder with the project virtual environment (`../../.venv/Scripts/python.exe`).

| Step | Script | Output (in cache) | Time* |
|---|---|---|---|
| 1 | `mounds.py` | `slots_*.npy`, `tarp_*.npy`, `mounds.json` (mound ↔ plan) | ~5 min |
| 2 | `qa_mounds.py` | QA figure of the slots on the RGB | <1 min |
| 3 | `extract.py` | `pixels.npz` (1 cm core pixels + tarp/soil) | ~5 min |
| 4 | `classify.py plan` | `classify_results_plan.json` (no label audit) | ~15 min |
| 5 | `audit.py` | `flagged.json` (mounds contradicting the plan) | <1 min |
| 6 | `classify.py clean` | `classify_results_clean.json` (flagged mounds out of training) | ~15 min |
| 7 | `segmap.py` | `segmap_*.npy`, `segmap_summary.json` | ~40 min |
| 8 | `beach.py` | `beach_*_classes.npy`, `beach_results.json` | ~40 min |
| 9 | `beach_check.py`, `beach_purity.py` | `beach_check.json`, `beach_purity.json` | ~5 min |
| 10 | `vis_only.py` | `vis_only_results.json` (400–700 nm model, LOVO + beach) | ~40 min |
| 11 | `openset_dist.py` | `openset_dist.npz` (d² of held-out plot and beach pixels) | ~2 min |
| 12 | `figures.py` | `../../mdpi-report/figures/sp_*.png`, `sp_table_*.csv` | ~5 min |

\*Indicative, AMD Ryzen 7 5800X, 32 GB RAM; steps 6–8 can run in parallel.

## Validation logic

- **LOVO**: train on four principal visits, test on the fifth (different day, mounting and calibration).
- **ALT**: test on the alternative V01 pass, with and without V01 in training.
- **Mound level**: majority vote over the eroded core pixels of each mound.
- **Label audit**: a mound is flagged only if SVM, RF and LDA (LOVO, plan labels) all disagree with
  the plan and the SVM vote is ≥ 0.8. Flagged mounds are never relabelled, only removed from training;
  results are reported with and without them.
- **Beach**: NDVI ≥ 0.25, open-set rejection by Mahalanobis distance (PCA-20, threshold = 99th
  percentile on held-out visits), and label-free checks with GPI, BAI and NIR slope.
