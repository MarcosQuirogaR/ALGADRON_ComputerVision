"""Run the full ALGADRON figure pipeline end-to-end for one orthomosaic.

Every figure and table in the manuscript is produced by this runner, including
the separability-gated classification of stage 06. Nothing in the reported
results requires a manual step.

Usage:
    uv run python run_all.py --input ../data/flight-2/Zona_Captura_27-44_mosaic.bip.hdr
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

# Stage 06 reads the abundance cube written by stage 05 and produces Fig. 8 and
# Table 4. Omitting it here would leave the runner reproducing a different
# classification from the one the manuscript reports.
STAGES = ["01_overview.py", "02_mnf.py", "03_indices.py", "04_endmembers.py",
          "05_abundance.py", "06_classify_areas.py"]

# Options that only some stages accept, so the runner can pass study-wide
# settings through without handing every stage a flag it does not define.
STAGE_OPTIONS = {
    "--noise-estimator": {"02_mnf.py", "04_endmembers.py", "05_abundance.py"},
    "--report-classes": {"06_classify_areas.py"},
}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output-dir", default="../mdpi-report/figures")
    parser.add_argument("--noise-estimator", default="shift-difference",
                        choices=("shift-difference", "regression"))
    parser.add_argument("--report-classes", default="",
                        help="pin one reported taxonomy across scenes (stage 06)")
    args = parser.parse_args()

    here = Path(__file__).resolve().parent
    passthrough = {"--noise-estimator": args.noise_estimator,
                   "--report-classes": args.report_classes}

    for stage in STAGES:
        print(f"\n=== {stage} ===")
        command = [sys.executable, str(here / stage),
                   "--input", args.input, "--output-dir", args.output_dir]
        for flag, value in passthrough.items():
            if value and stage in STAGE_OPTIONS[flag]:
                command += [flag, value]
        result = subprocess.run(command, check=False)
        if result.returncode != 0:
            print(f"Stage {stage} failed (exit {result.returncode}); stopping.")
            sys.exit(result.returncode)

    print("\nAll stages complete. Figures and tables are in", args.output_dir)
    print("Per-stage wall time and peak RSS are in perf.csv.")


if __name__ == "__main__":
    main()
