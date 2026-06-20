"""Does index stratification make a rare class recoverable, or only guarantee it?

Stratification reserves `p_vegetated` of the p vertices for the NDVI-positive
stratum, so that stratum is searched in every replicate by construction. A
recovery frequency near 1 for *some* vegetated endmember therefore proves
nothing on its own: the constraint alone produces it. The question the framework
needs answered is different, and can only be answered where the truth is known:
does stratification raise the frequency with which the search recovers the
spectrum of a specific rare class?

This script answers it on synthetic scenes built by the same generator as the
ablation (Section 3.3), with the noise covariance measured on the real
acquisition and the vegetation classes suppressed to a few per cent of the
surface. For each scene the consensus search is run twice from identical
resamples, blind and stratified, and each run is scored by the recovery
frequency of the consensus endmember nearest the injected rare-class spectrum.

Usage:
    uv run python 09_stratification.py --noise-from ../mdpi-report/figures/mnf_model_Zona_Captura_27-44_mosaic.npz
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from algadron_hsi.consensus import consensus_endmembers
from algadron_hsi.labeling import load_references
from algadron_hsi.mnf import MnfModel, fit_mnf
from algadron_hsi.perf import stage_timer
from algadron_hsi.separability import spectral_angle_matrix
from algadron_hsi.synthetic import intertidal_prevalence, make_scene
from algadron_hsi import viz

# Index of the rare class whose recovery is scored, in CLASS_ORDER. Green algae
# is the class the real acquisition resolves with the best reference match and
# the lowest recovery frequency, so it is the one the claim is about.
_TARGET_CLASS = 0

# A consensus endmember counts as a recovery of the target when its angle to the
# injected spectrum is within this bound. Wide enough to admit a genuine but
# noisy recovery, narrow enough to exclude the substrate continuum: the injected
# vegetation spectra sit 26 deg or more from every substrate reference.
_MATCH_DEG = 15.0


def target_frequency(consensus, injected: np.ndarray, wavelengths: np.ndarray
                     ) -> tuple[float, float]:
    """Recovery frequency of the consensus endmember nearest the target spectrum.

    Returns (frequency, angle). A frequency of zero means no consensus endmember
    came within `_MATCH_DEG` of the injected spectrum, i.e. the class was not
    recovered at all.
    """
    angles = spectral_angle_matrix(consensus.endmembers,
                                   injected[_TARGET_CLASS][None, :],
                                   wavelengths, metric="vnir").ravel()
    best = int(np.argmin(angles))
    if angles[best] > _MATCH_DEG:
        return 0.0, float(angles[best])
    return float(consensus.frequency[best]), float(angles[best])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", default="../mdpi-report/figures")
    parser.add_argument("--noise-from", default="")
    parser.add_argument("--size", type=int, default=128)
    parser.add_argument("--scenes", type=int, default=20)
    parser.add_argument("--replicates", type=int, default=30)
    parser.add_argument("--n-endmembers", type=int, default=7)
    parser.add_argument("--snr", type=float, default=30.0)
    parser.add_argument("--striping", type=float, default=0.01)
    args = parser.parse_args()

    viz.use_paper_style()
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    p = args.n_endmembers

    wavelengths = np.linspace(370.49, 1006.7, 300)
    _, references = load_references(wavelengths)
    prevalence = intertidal_prevalence(p)

    noise_cov = None
    if args.noise_from:
        noise_cov = MnfModel.load(args.noise_from).noise_covariance
    print(f"[09] noise covariance: "
          f"{'measured' if noise_cov is not None else 'white'}")

    rows: list[dict] = []
    with stage_timer("09_stratification", out, "synthetic"):
        for scene in range(args.scenes):
            seed = 4000 + scene
            cube, abundance, injected = make_scene(
                references, wavelengths, n_rows=args.size, n_cols=args.size,
                snr_db=args.snr, striping=args.striping, noise_cov=noise_cov,
                prevalence=prevalence, seed=seed)
            truth_cover = float(abundance[:, :, _TARGET_CLASS].mean())

            model = fit_mnf(cube, noise_estimator="shift-difference")
            k = max(model.suggest_k(), p + 1)

            for stratified in (False, True):
                # Same seed both ways, so the two arms see identical resamples
                # and the only difference is where each replicate's search looks.
                consensus = consensus_endmembers(
                    cube, model, k, p, n_replicates=args.replicates,
                    stratified=stratified, seed=seed)
                freq, angle = target_frequency(consensus, injected, wavelengths)
                rows.append(dict(scene=scene, arm="stratified" if stratified
                                 else "blind", target_cover=truth_cover,
                                 target_frequency=freq, target_angle_deg=angle))
                print(f"[09] scene {scene:2d} "
                      f"{'stratified' if stratified else 'blind     '}: "
                      f"cover {truth_cover:.3f}, frequency {freq:.2f}, "
                      f"angle {angle:.1f} deg", flush=True)

    with open(out / "table08_stratification.csv", "w", newline="",
              encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    blind = np.array([r["target_frequency"] for r in rows if r["arm"] == "blind"])
    strat = np.array([r["target_frequency"] for r in rows
                      if r["arm"] == "stratified"])
    delta = strat - blind
    half = 1.96 * delta.std(ddof=1) / np.sqrt(delta.size)
    print(f"\n[09] rare-class recovery frequency over {blind.size} scenes")
    print(f"     blind      {blind.mean():.2f} (found in "
          f"{(blind > 0).sum()}/{blind.size} scenes)")
    print(f"     stratified {strat.mean():.2f} (found in "
          f"{(strat > 0).sum()}/{strat.size} scenes)")
    print(f"     paired difference {delta.mean():+.2f} "
          f"95% CI [{delta.mean() - half:+.2f}, {delta.mean() + half:+.2f}]")

    fig, ax = plt.subplots(figsize=(5, 3.4))
    for i, (b, s) in enumerate(zip(blind, strat)):
        ax.plot([0, 1], [b, s], "-", color="#bbbbbb", lw=0.8, zorder=1)
    ax.scatter(np.zeros_like(blind), blind, s=28, color="#1f77b4", zorder=2,
               label="blind search")
    ax.scatter(np.ones_like(strat), strat, s=28, color="#d62728", zorder=2,
               label="index-stratified")
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["blind", "stratified"])
    ax.set_xlim(-0.35, 1.35)
    ax.set_ylabel("recovery frequency of the rare class")
    ax.set_title("Rare-class recovery on synthetic scenes")
    ax.legend(frameon=False, fontsize=8)
    viz.save(fig, out / "fig10_stratification.png")
    print(f"\n[09] table and figure written to {out}")


if __name__ == "__main__":
    main()
