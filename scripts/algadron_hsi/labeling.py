"""A-posteriori ecological labelling of unsupervised endmembers.

VCA returns endmembers in an arbitrary geometric order, so the raw index of an
endmember carries no class meaning. This module assigns each extracted
endmember to one of the target benthic classes *after* extraction, by matching
its reflectance shape against a small library of literature reference spectra
(never field-measured spectra, so the unmixing itself stays unsupervised).

Matching uses the spectral angle, which is invariant to overall brightness and
therefore compares spectral *shape* rather than magnitude. It is measured over
the pigment-diagnostic visible region rather than the full VNIR range, because
the full-range angle is dominated by the near-infrared plateau that every
photosynthetic surface shares; see `separability`. A one-to-one assignment
between the extracted endmembers and the reference classes is solved as a linear
assignment problem, minimising the total matching angle, and assignments wider
than `MAX_MATCH_ANGLE_DEG` are reported as unsupported rather than asserted.
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

from .separability import spectral_angle_matrix

# Canonical class order used throughout the figures and tables.
CLASS_ORDER = ["green algae", "brown algae", "red algae", "seagrass",
               "sediment", "water", "foam"]

# Reference-signature file stems, in canonical class order.
_REF_FILES = {
    "green algae": "green_algae",
    "brown algae": "brown_algae",
    "red algae": "red_algae",
    "seagrass": "seagrass",
    "sediment": "sediment",
    "water": "water",
    "foam": "foam_whitecap",
}


# A one-to-one assignment always returns a match for every endmember, however
# poor. Beyond this angle the "match" carries no evidence and the endmember is
# reported as unassigned rather than given a class name it does not support.
# The threshold is quoted in the units of DEFAULT_METRIC; changing the metric
# changes the scale of the angles and so requires revisiting it.
MAX_MATCH_ANGLE_DEG = 15.0

# Matching compares the shape of the pigment absorption features rather than the
# brightness of the shared near-infrared plateau. See `separability` for why the
# conventional full-VNIR angle cannot separate the vegetation classes.
DEFAULT_METRIC = "vnir"


@dataclass
class LabelResult:
    """Outcome of matching extracted endmembers to reference classes."""

    order: np.ndarray        # (p,) permutation putting endmembers in CLASS_ORDER
    labels: list[str]        # class label of each endmember after reordering
    match_angle: np.ndarray  # (p,) spectral angle (deg) to the matched reference
    accepted: np.ndarray     # (p,) whether the match is within the angle threshold

    def display_labels(self, descriptors: list[str] | None = None) -> list[str]:
        """Names to report, substituting a description where the match fails.

        A rejected assignment must not be shown under the class name the
        assignment happened to pick: printing "red algae (unassigned)" still puts
        a taxon in front of the reader for an endmember whose spectrum does not
        support one. Where `descriptors` supplies a name derived from the
        endmember's own optical properties, that name is used instead, so the
        reported class says what was actually measured.
        """
        out: list[str] = []
        for j, (name, ok) in enumerate(zip(self.labels, self.accepted)):
            if ok:
                out.append(name)
            elif descriptors is not None:
                out.append(descriptors[j])
            else:
                out.append(f"{name} (unassigned)")
        return out


def describe_endmembers(endmembers: np.ndarray,
                        wavelengths: np.ndarray) -> list[str]:
    """Optical descriptions of endmembers, for use when library matching fails.

    Deliberately coarse. These names commit only to what a single visible and
    near-infrared acquisition can actually establish about a surface: whether it
    is photosynthetically active, and how bright it is. Naming a functional group
    requires pigment discrimination the data do not support.
    """
    nir = endmembers[:, int(np.argmin(np.abs(wavelengths - 800.0)))]
    red = endmembers[:, int(np.argmin(np.abs(wavelengths - 670.0)))]
    ndvi = (nir - red) / (nir + red + 1e-9)
    brightness = endmembers.mean(axis=1)
    median_brightness = float(np.median(brightness))

    names: list[str] = []
    for value, bright in zip(ndvi, brightness):
        if value >= 0.5:
            names.append("emergent vegetation")
        elif value >= 0.2:
            names.append("mixed vegetated")
        elif bright >= median_brightness:
            names.append("bright substrate")
        else:
            names.append("dark substrate or water")

    # Descriptions are coarse by design, so several endmembers can share one.
    # Downstream stages key per-class areas by name, and duplicates would collide
    # there and report one summed area several times over, so repeated
    # descriptions are numbered to keep them distinct.
    counts: dict[str, int] = {}
    for name in names:
        counts[name] = counts.get(name, 0) + 1
    seen: dict[str, int] = {}
    unique: list[str] = []
    for name in names:
        if counts[name] == 1:
            unique.append(name)
        else:
            seen[name] = seen.get(name, 0) + 1
            unique.append(f"{name} {seen[name]}")
    return unique


def reference_dir() -> Path:
    """Locate the reference-signature library.

    The library is vendored inside the package so that labelling is reproducible
    from a clean checkout without access to the acquisition data store; an
    external copy pointed at by ALGADRON_DATA_DIR takes precedence if present.
    """
    base = os.environ.get("ALGADRON_DATA_DIR")
    if base:
        cand = Path(base) / "reference_signatures"
        if cand.is_dir():
            return cand
    here = Path(__file__).resolve()
    vendored = here.parent / "reference_signatures"
    if vendored.is_dir():
        return vendored
    for parent in here.parents:
        cand = parent / "reference_signatures"
        if cand.is_dir():
            return cand
    raise FileNotFoundError(
        "reference_signatures/ not found; set ALGADRON_DATA_DIR to the data root."
    )


def load_references(wavelengths: np.ndarray) -> tuple[list[str], np.ndarray]:
    """Load and resample the reference library onto the sensor wavelength grid.

    Returns the class names (canonical order) and a (n_classes, n_bands) array of
    reference reflectances interpolated to `wavelengths`.
    """
    ref_dir = reference_dir()
    names: list[str] = []
    spectra: list[np.ndarray] = []
    for cls in CLASS_ORDER:
        payload = json.loads((ref_dir / f"{_REF_FILES[cls]}.json").read_text())
        wl = np.asarray(payload["wavelengths"], dtype=float)
        rf = np.asarray(payload["reflectance"], dtype=float)
        names.append(cls)
        spectra.append(np.interp(wavelengths, wl, rf))
    return names, np.vstack(spectra)


def label_endmembers(endmembers: np.ndarray, wavelengths: np.ndarray,
                     max_angle_deg: float = MAX_MATCH_ANGLE_DEG,
                     metric: str = DEFAULT_METRIC) -> LabelResult:
    """Assign each VCA endmember to a benthic class by reference matching.

    Parameters
    ----------
    endmembers : (p, n_bands) extracted endmember reflectance spectra.
    wavelengths : (n_bands,) centre wavelengths of the endmember spectra.
    max_angle_deg : matches wider than this are flagged as unsupported. The
        assignment is still used to order the endmembers reproducibly, but the
        class name is not asserted.
    metric : the space in which the angle is measured; see `separability`.

    Returns
    -------
    LabelResult with the permutation that reorders `endmembers` into the
    canonical class order, the resulting per-endmember labels, the spectral
    angle to each matched reference, and whether each match is supported.
    """
    names, references = load_references(wavelengths)
    cost = spectral_angle_matrix(endmembers, references, wavelengths,
                                 metric=metric)          # (p, n_classes)

    # One-to-one endmember→class assignment minimising the total angle. The
    # assignment is forced to be injective, so it returns a class for every
    # endmember it can match no matter how wide the angle; `accepted` records
    # which of those matches the spectra actually support.
    row_ind, col_ind = linear_sum_assignment(cost)

    # With more endmembers than reference classes the assignment can only cover
    # `n_classes` of them, and the remainder have no class at all. Leaving those
    # entries unset silently indexed uninitialised memory, so a run with p above
    # the library size produced garbage labels or crashed. An unmatched
    # endmember is a real and expected outcome once p exceeds the library, and
    # is recorded as such: it takes no class, an infinite matching angle, and is
    # never accepted, so it is reported by its measured optics instead.
    n_endmembers, n_classes = cost.shape
    class_of_endmember = np.full(n_endmembers, n_classes, dtype=int)
    class_of_endmember[row_ind] = col_ind

    order = np.argsort(class_of_endmember, kind="stable")
    labels = [names[class_of_endmember[e]] if class_of_endmember[e] < n_classes
              else "unmatched" for e in order]
    match_angle = np.array([cost[e, class_of_endmember[e]]
                            if class_of_endmember[e] < n_classes else np.inf
                            for e in order])
    return LabelResult(order=order, labels=labels, match_angle=match_angle,
                       accepted=match_angle <= max_angle_deg)
