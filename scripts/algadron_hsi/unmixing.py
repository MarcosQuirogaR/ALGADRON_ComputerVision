"""Spectral unmixing: VCA endmember extraction and FCLS abundance estimation.

`vca` implements vertex component analysis (Nascimento & Dias, 2005), returning
the indices of the purest pixels. `fcls` solves the fully constrained least
squares abundance problem (non-negativity and sum-to-one) exactly, by
enumerating the active sets of the constrained quadratic programme.
"""

from __future__ import annotations

from itertools import combinations

import numpy as np

# Above this many endmembers, enumerating 2^p active sets stops being cheap and
# the iterative solver is used instead.
_MAX_EXACT_ENDMEMBERS = 12


def vca(data: np.ndarray, n_endmembers: int,
        seed: int = 0) -> tuple[np.ndarray, np.ndarray]:
    """Vertex component analysis.

    Parameters
    ----------
    data : (n_pixels, n_features) array of spectra (or MNF scores).
    n_endmembers : number of endmembers (simplex vertices) to extract.
    seed : fixes the random projections, so extraction is reproducible.

    Returns
    -------
    (indices, endmembers) : pixel indices of the extracted vertices and the
    corresponding feature vectors, shape (p,) and (p, n_features).
    """
    rng = np.random.default_rng(seed)
    y = data.T.astype(np.float64)          # work in (features, pixels) layout
    n_features, n_pixels = y.shape
    p = n_endmembers

    y_mean = y.mean(axis=1, keepdims=True)
    y_centered = y - y_mean
    # Signal subspace of dimension p via SVD of the correlation matrix.
    u, _, _ = np.linalg.svd(y_centered @ y_centered.T / n_pixels)
    ud = u[:, :p]
    x = ud.T @ y_centered                  # (p, n_pixels)

    # Projective projection: divide by the projection onto the mean direction.
    projected_mean = ud.T @ y_mean
    scale = x.T @ projected_mean
    scale[np.abs(scale) < 1e-12] = 1e-12
    y_proj = x / scale.T                    # (p, n_pixels)

    indices = np.zeros(p, dtype=int)
    basis = np.zeros((p, p))
    basis[p - 1, 0] = 1.0
    for i in range(p):
        w = rng.random((p, 1))
        f = w - basis @ np.linalg.pinv(basis) @ w
        f = f / (np.linalg.norm(f) + 1e-12)
        projection = np.abs(f.T @ y_proj).ravel()
        indices[i] = int(np.argmax(projection))
        basis[:, i] = y_proj[:, indices[i]]

    endmembers = data[indices]
    return indices, endmembers


def extract_denoised_endmembers(model, pixels: np.ndarray, k: int, p: int,
                                seed: int = 0,
                                standardise: bool = False
                                ) -> tuple[np.ndarray, np.ndarray]:
    """Run VCA in the MNF subspace and denoise the selected vertex spectra.

    Returns (vertex indices into `pixels`, endmember spectra).

    The vertex search runs on the noise-whitened scores, and the spectra of the
    selected pixels are then reconstructed from their leading k MNF components
    before being used as the mixing matrix. Taking the raw vertex pixels instead
    would put the sensor noise of seven individual observations into the matrix
    that every pixel in the scene is subsequently fitted against, which is
    precisely the noise the transform exists to suppress.

    `standardise` scales each retained MNF component to unit variance before the
    vertex search. MNF scores span several orders of magnitude, so the projective
    step is dominated by the leading component, and on synthetic scenes whose
    classes are all comparably abundant this rescaling lowers mean recovery error
    appreciably. It is nonetheless off by default, because it changes which
    extremes the search treats as significant: on a scene where the class of
    interest is rare, rescaling lets the abundant background claim every vertex.
    On the intertidal mosaics, where emergent algae cover a few per cent of the
    surface, enabling it loses the algal vertex entirely (the most vegetated
    endmember falls from an NDVI of 0.87 to 0.09) while still reporting a low
    reconstruction residual, because a set of vertices differing only in
    brightness reconstructs a mostly-bare flat perfectly well. A good fit is not
    evidence of a useful decomposition, and this switch is the clearest case of
    the two coming apart.

    `model` is an `mnf.MnfModel`; it is passed in rather than imported to keep
    this module free of a dependency on the transform.
    """
    scores = model.transform(pixels, k)
    if standardise:
        scores = scores / (scores.std(axis=0, keepdims=True) + 1e-12)
    indices, _ = vca(scores, p, seed=seed)
    return indices, model.denoise(pixels[indices], k)


def extract_endmembers_from_cube(cube, model, k: int, p: int, seed: int = 0
                                 ) -> tuple[np.ndarray, np.ndarray]:
    """Extract endmembers from every surveyed pixel of a cube.

    Returns (flat pixel indices of the vertices, denoised endmember spectra).

    Running the vertex search on a random subsample makes the result depend on
    the draw, and on these scenes that dependence is not small: with a 200 000
    pixel sample the emergent-vegetation vertex is recovered from some samples
    and missed entirely from others, which changes the reported class list and
    the mapped area rather than merely perturbing them. The class of interest
    covers a few per cent of the surface, so whether its extreme pixels fall in
    the sample is close to a coin toss.

    Projecting the whole scene instead removes the sampling step altogether. The
    scores are only k-dimensional, so the full projection costs a few hundred
    megabytes for a gigapixel mosaic, and the search becomes deterministic given
    the transform.
    """
    scores_blocks: list[np.ndarray] = []
    index_blocks: list[np.ndarray] = []
    for rsl, block in cube.iter_blocks():
        mask = cube.valid_mask(block)
        if not mask.any():
            continue
        scores_blocks.append(model.transform(block[mask], k).astype(np.float32))
        offset = rsl.start * cube.n_cols
        index_blocks.append(offset + np.flatnonzero(mask).astype(np.int64))

    scores = np.concatenate(scores_blocks)
    del scores_blocks
    flat_indices = np.concatenate(index_blocks)

    vertex_positions, _ = vca(scores, p, seed=seed)
    del scores
    vertices = flat_indices[vertex_positions]

    rows, cols = np.divmod(vertices, cube.n_cols)
    spectra = np.stack([np.asarray(cube._memmap[r, c], dtype=np.float32)
                        for r, c in zip(rows, cols)])
    return vertices, model.denoise(spectra, k)


def _project_to_simplex(v: np.ndarray) -> np.ndarray:
    """Euclidean projection of each row of v onto the probability simplex."""
    u = np.sort(v, axis=1)[:, ::-1]
    cssv = np.cumsum(u, axis=1) - 1.0
    ind = np.arange(1, v.shape[1] + 1)
    cond = u - cssv / ind > 0
    rho = cond.sum(axis=1)
    theta = cssv[np.arange(v.shape[0]), rho - 1] / rho
    return np.clip(v - theta[:, None], 0.0, None)


def _fcls_pgd(gram: np.ndarray, mx: np.ndarray, n_iter: int,
              step: float | None) -> np.ndarray:
    """Approximate FCLS by simplex-projected gradient descent."""
    if step is None:
        step = 1.0 / (np.linalg.norm(gram, 2) + 1e-12)
    n_pixels, p = mx.shape
    a = np.full((n_pixels, p), 1.0 / p)
    for _ in range(n_iter):
        a = _project_to_simplex(a - step * (a @ gram - mx))
    return a


def _fcls_exact(gram: np.ndarray, mx: np.ndarray) -> np.ndarray:
    """Exact FCLS by enumeration of the active sets.

    Minimising ||x - M a||^2 subject to a >= 0 and sum(a) = 1 is a convex
    quadratic programme over the unit simplex, so its solution lies in the
    relative interior of some face: there is a support S on which the
    non-negativity constraints are inactive and the sum-to-one solution restricted
    to S is already non-negative. Enumerating every support therefore yields the
    exact minimiser, with no iteration count to tune and no convergence tolerance
    to declare.

    For each support the equality-constrained solution is an affine function of
    the projections `M x`, whose coefficients depend only on the endmembers.
    Those coefficients are formed once per support and applied to every pixel at
    once, so the whole solve is 2^p small dense products over the block. A
    pseudo-inverse of the KKT matrix keeps this stable when the endmembers are
    near-collinear, which is exactly the regime this scene sits in.
    """
    n_pixels, p = mx.shape
    best_objective = np.full(n_pixels, np.inf)
    best = np.zeros((n_pixels, p), dtype=np.float64)

    for size in range(1, p + 1):
        for support in combinations(range(p), size):
            cols = np.array(support)
            g_sub = gram[np.ix_(cols, cols)]                       # (s, s)

            # KKT system for min a'Ga - 2a'c subject to 1'a = 1.
            kkt = np.ones((size + 1, size + 1))
            kkt[:size, :size] = g_sub
            kkt[size, size] = 0.0
            kkt_inv = np.linalg.pinv(kkt)
            coeff = kkt_inv[:size, :size]                          # (s, s)
            offset = kkt_inv[:size, size]                          # (s,)

            c_sub = mx[:, cols]                                    # (N, s)
            a_sub = c_sub @ coeff.T + offset                       # (N, s)

            feasible = (a_sub >= -1e-9).all(axis=1)
            if not feasible.any():
                continue

            objective = (np.einsum("ij,jk,ik->i", a_sub, g_sub, a_sub)
                         - 2.0 * np.einsum("ij,ij->i", a_sub, c_sub))
            improved = feasible & (objective < best_objective)
            if not improved.any():
                continue
            best_objective[improved] = objective[improved]
            best[improved] = 0.0
            best[np.ix_(improved, cols)] = np.clip(a_sub[improved], 0.0, None)

    # Renormalise against the clip and any residual round-off.
    total = best.sum(axis=1, keepdims=True)
    return np.divide(best, total, out=np.full_like(best, 1.0 / p),
                     where=total > 1e-12)


def fcls(spectra: np.ndarray, endmembers: np.ndarray, method: str = "exact",
         n_iter: int = 200, step: float | None = None,
         chunk_pixels: int = 100_000) -> np.ndarray:
    """Fully constrained least squares abundances.

    Minimises ||x - M a||^2 subject to a >= 0 and sum(a) = 1 for every pixel,
    vectorised over the rows of `spectra`.

    Parameters
    ----------
    spectra : (n_pixels, n_bands) observed spectra.
    endmembers : (p, n_bands) endmember spectra.
    method : "exact" enumerates the active sets and returns the true minimiser;
        "pgd" runs `n_iter` projected-gradient steps and returns an
        approximation. "exact" falls back to "pgd" beyond 12 endmembers.
    chunk_pixels : pixels solved per inner iteration. The solve accumulates in
        double precision, so casting a whole row-block at once would allocate
        several gigabytes for a wide mosaic and make the peak memory depend on
        the scene width. Chunking here keeps the envelope fixed no matter how
        the caller blocks the cube.

    Returns
    -------
    (n_pixels, p) abundance fractions.
    """
    if method not in ("exact", "pgd"):
        raise ValueError(f"method must be 'exact' or 'pgd', got {method!r}")

    m = endmembers.astype(np.float64)       # (p, B)
    gram = m @ m.T                          # (p, p)
    p = m.shape[0]
    exact = method == "exact" and p <= _MAX_EXACT_ENDMEMBERS

    out = np.empty((spectra.shape[0], p), dtype=np.float32)
    for start in range(0, spectra.shape[0], chunk_pixels):
        stop = min(start + chunk_pixels, spectra.shape[0])
        mx = spectra[start:stop].astype(np.float64) @ m.T      # (chunk, p)
        out[start:stop] = (_fcls_exact(gram, mx) if exact
                           else _fcls_pgd(gram, mx, n_iter, step)).astype(np.float32)
    return out


def reconstruction_residual(spectra: np.ndarray, endmembers: np.ndarray,
                            abundances: np.ndarray) -> np.ndarray:
    """Relative reconstruction residual ||x - M a|| / ||x|| for every pixel.

    This is the model-adequacy diagnostic of the linear mixing model: it says
    how much of each observed spectrum the fitted mixture fails to explain, and
    it needs no reference data. Where it is spatially structured rather than
    noise-like, the linear model is failing systematically.
    """
    m = endmembers.astype(np.float64)
    x = spectra.astype(np.float64)
    residual = np.linalg.norm(x - abundances.astype(np.float64) @ m, axis=1)
    norm = np.linalg.norm(x, axis=1)
    return np.divide(residual, norm, out=np.full(residual.shape, np.nan),
                     where=norm > 1e-12).astype(np.float32)


def spectral_angles(endmembers: np.ndarray) -> np.ndarray:
    """Pairwise spectral angle (degrees) between endmember spectra."""
    norm = endmembers / (np.linalg.norm(endmembers, axis=1, keepdims=True) + 1e-12)
    cosine = np.clip(norm @ norm.T, -1.0, 1.0)
    return np.degrees(np.arccos(cosine))
