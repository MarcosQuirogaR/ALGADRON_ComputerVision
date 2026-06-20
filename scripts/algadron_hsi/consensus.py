"""Consensus endmember extraction with per-endmember recovery frequency.

Vertex component analysis returns whichever extreme pixels the data it is shown
happen to contain. On a scene where the class of interest is rare, that makes the
result contingent on the draw: over these mosaics, running the search on
independent 200 000-pixel samples recovers the emergent-vegetation endmember from
some samples and misses it entirely from others, which changes the list of
reported classes rather than merely perturbing their spectra. A single run
therefore carries no information about whether its own output is reproducible,
and reporting one is how an unstable decomposition comes to look definitive.

This module runs the search repeatedly over bootstrap resamples of the scene,
clusters the recovered vertices by spectral angle, and reports each consensus
endmember together with the fraction of replicates that recovered it. That
fraction is the quantity a reader needs in order to know how much of the result
is the scene and how much is the sample, and it lets the reporting gate require
evidence of stability rather than only of separability.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

from .separability import spectral_angle_matrix
from .unmixing import vca


@dataclass
class ConsensusResult:
    """Consensus endmembers and the evidence for each."""

    endmembers: np.ndarray    # (p, B) consensus spectra, most stable first
    frequency: np.ndarray     # (p,) fraction of replicates that recovered each
    dispersion: np.ndarray    # (p,) mean angle (deg) of members to their centroid
    members: list[int]        # (p,) number of recovered vertices in each cluster
    n_replicates: int

    def stable(self, min_frequency: float) -> np.ndarray:
        """Which consensus endmembers were recovered often enough to report."""
        return self.frequency >= min_frequency


def _project_scene(cube, model, k: int, ndvi_threshold: float = 0.25
                   ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Stream the cube once, returning (MNF scores, flat indices, vegetated flag).

    The vegetation flag is the model-free NDVI test, carried alongside the scores
    so that the vertex search can be stratified without a second pass.
    """
    nir = cube.band_index(800.0)
    red = cube.band_index(670.0)
    score_blocks: list[np.ndarray] = []
    index_blocks: list[np.ndarray] = []
    green_blocks: list[np.ndarray] = []
    for rsl, block in cube.iter_blocks():
        mask = cube.valid_mask(block)
        if not mask.any():
            continue
        valid = block[mask]
        score_blocks.append(model.transform(valid, k).astype(np.float32))
        index_blocks.append(rsl.start * cube.n_cols
                            + np.flatnonzero(mask).astype(np.int64))
        ndvi = ((valid[:, nir] - valid[:, red])
                / (valid[:, nir] + valid[:, red] + 1e-9))
        green_blocks.append(ndvi >= ndvi_threshold)
    return (np.concatenate(score_blocks), np.concatenate(index_blocks),
            np.concatenate(green_blocks))


def _stratified_vca(scores: np.ndarray, vegetated: np.ndarray, p: int,
                    p_vegetated: int, seed: int) -> np.ndarray:
    """Run the vertex search separately within the vegetated and bare strata.

    A blind search over the whole scene spends its vertices where the data are
    densest. On a mostly-bare flat that means the substrate continuum claims them
    all, and a spectrally distinct class covering a few per cent of the surface is
    recovered only when the draw happens to include its extremes. Splitting the
    search by a model-free vegetation index guarantees the vegetated stratum is
    represented, without introducing any field-measured reference: the index is
    computed from the same imagery and only decides where to look, never what the
    endmember is or what it is called.

    Returns positions into `scores`.
    """
    veg_positions = np.flatnonzero(vegetated)
    bare_positions = np.flatnonzero(~vegetated)
    take_veg = min(p_vegetated, max(veg_positions.size - 1, 0))
    take_bare = p - take_veg

    found: list[np.ndarray] = []
    if take_veg > 0:
        local, _ = vca(scores[veg_positions], take_veg, seed=seed)
        found.append(veg_positions[local])
    if take_bare > 0 and bare_positions.size > take_bare:
        local, _ = vca(scores[bare_positions], take_bare, seed=seed)
        found.append(bare_positions[local])
    return np.concatenate(found) if found else np.arange(p)


def _read_spectra(cube, flat_indices: np.ndarray) -> np.ndarray:
    """Read the full spectra of a set of pixels given their flat indices."""
    rows, cols = np.divmod(flat_indices, cube.n_cols)
    return np.stack([np.asarray(cube._memmap[r, c], dtype=np.float32)
                     for r, c in zip(rows, cols)])


def consensus_endmembers(cube, model, k: int, p: int, n_replicates: int = 30,
                         sample_fraction: float = 0.5, cluster_angle: float = 5.0,
                         metric: str = "vnir", stratified: bool = True,
                         p_vegetated: int = 2, ndvi_threshold: float = 0.25,
                         seed: int = 0) -> ConsensusResult:
    """Extract endmembers by consensus over bootstrap resamples of the scene.

    Parameters
    ----------
    cube, model : the scene and its fitted MNF transform.
    k, p : retained subspace dimension and endmembers per replicate.
    n_replicates : independent resamples of the scene to run the search on.
    sample_fraction : share of surveyed pixels drawn per replicate, without
        replacement. Values near one leave the replicates nearly identical and
        the frequencies uninformative.
    cluster_angle : single-linkage merge threshold, in degrees, for grouping
        recovered vertices into consensus endmembers.
    metric : the space in which spectral angles are measured.
    stratified : split each replicate's search between the vegetated and bare
        strata defined by `ndvi_threshold`, reserving `p_vegetated` vertices for
        the vegetated one.

    Returns
    -------
    ConsensusResult, its endmembers ordered by recovery frequency.
    """
    scores, flat_indices, vegetated = _project_scene(cube, model, k, ndvi_threshold)
    n_valid = scores.shape[0]
    take = max(p + 1, int(sample_fraction * n_valid))
    rng = np.random.default_rng(seed)

    recovered: list[np.ndarray] = []
    replicate_of: list[int] = []
    for replicate in range(n_replicates):
        drawn = rng.choice(n_valid, size=take, replace=False)
        if stratified:
            positions = _stratified_vca(scores[drawn], vegetated[drawn], p,
                                        p_vegetated, seed=replicate)
        else:
            positions, _ = vca(scores[drawn], p, seed=replicate)
        recovered.append(flat_indices[drawn[positions]])
        replicate_of.extend([replicate] * len(positions))
    del scores

    vertices = np.concatenate(recovered)
    spectra = model.denoise(_read_spectra(cube, vertices), k)
    replicate_of = np.asarray(replicate_of)

    # Group the recovered vertices into consensus endmembers. Single linkage on
    # the spectral angle merges vertices that are spectrally the same surface
    # even when they are different pixels, which is what "the same endmember was
    # recovered again" means here.
    angles = spectral_angle_matrix(spectra, spectra, cube.wavelengths, metric=metric)
    angles = 0.5 * (angles + angles.T)
    np.fill_diagonal(angles, 0.0)
    labels = fcluster(linkage(squareform(angles, checks=False), method="single"),
                      t=cluster_angle, criterion="distance")

    summaries = []
    for label in np.unique(labels):
        member = labels == label
        centroid = spectra[member].mean(axis=0)
        to_centroid = spectral_angle_matrix(spectra[member], centroid[None, :],
                                            cube.wavelengths, metric=metric)
        summaries.append((
            float(np.unique(replicate_of[member]).size) / n_replicates,
            centroid,
            float(to_centroid.mean()),
            int(member.sum()),
        ))

    summaries.sort(key=lambda item: item[0], reverse=True)
    summaries = summaries[:p]
    return ConsensusResult(
        endmembers=np.stack([s[1] for s in summaries]).astype(np.float32),
        frequency=np.array([s[0] for s in summaries]),
        dispersion=np.array([s[2] for s in summaries]),
        members=[s[3] for s in summaries],
        n_replicates=n_replicates,
    )
