"""Candidate 7th dimension: D_fold (singularity-set dimension difference).

D_fold = d(S_θ) − d(S_θ^null)

Direct operationalization of the first-principle "folding changes density":
high-curvature singularities condensed into low-dimensional structures have
negative D_fold. Per spec v1.2 §4 (Zenodo DOI: 10.5281/zenodo.21760992).
"""

import numpy as np


def _quadratic_design(x, y):
    """Design matrix for z ≈ a x² + b y² + c xy + d x + e y + f."""
    return np.stack([x ** 2, y ** 2, x * y, x, y, np.ones_like(x)], axis=-1)


def _local_quadratic_fit(xq, yq, x, y, u, radius):
    """Fit local quadratic surface at query points (moving least squares).

    Returns array of coefficient vectors [a, b, c, d, e, f].
    """
    xq = np.asarray(xq, dtype=float)
    yq = np.asarray(yq, dtype=float)
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    u = np.asarray(u, dtype=float)
    coefs = np.zeros((xq.size, 6), dtype=float)
    for i in range(xq.size):
        dx = x - xq[i]
        dy = y - yq[i]
        dist2 = dx * dx + dy * dy
        idx = dist2 <= radius * radius
        if np.count_nonzero(idx) < 6:
            # insufficient neighbours: fall back to nearest 6
            idx = np.argsort(dist2)[:6]
        A = _quadratic_design(x[idx], y[idx])
        # local weighting (inverse distance, clipped)
        w = 1.0 / np.sqrt(np.maximum(dist2[idx], 1e-9))
        Aw = A * w[:, None]
        bw = u[idx] * w
        coefs[i], *_ = np.linalg.lstsq(Aw, bw, rcond=None)
    return coefs


def gaussian_curvature(x, y, u, radius=None):
    """Gaussian curvature field K from local quadratic fits.

    K = ((2a)(2b) − c²) / (1 + d² + e²)²

    Parameters
    ----------
    x, y : array_like
        Station coordinates (e.g. degrees or km).
    u : array_like
        Height field (e.g. |dH| residual magnitude).
    radius : float, optional
        Neighbourhood radius for the local fit. Default: median spacing × 3.

    Returns
    -------
    K : ndarray, shape (N,)
    """
    x = np.asarray(x, dtype=float).ravel()
    y = np.asarray(y, dtype=float).ravel()
    u = np.asarray(u, dtype=float).ravel()
    if radius is None:
        dx = np.diff(np.sort(x))
        dy = np.diff(np.sort(y))
        med_spacing = float(np.median(np.concatenate([dx[dx > 0], dy[dy > 0]])))
        radius = max(3.0 * med_spacing, 1e-6)
    coefs = _local_quadratic_fit(x, y, x, y, u, radius)
    a, b, c, d, e, _ = coefs.T
    num = (2.0 * a) * (2.0 * b) - c * c
    den = (1.0 + d * d + e * e) ** 2
    return num / np.maximum(den, 1e-12)


def _median_spacing(pts):
    """Median nearest-neighbour spacing from sorted coordinate diffs."""
    spacings = []
    for d in range(pts.shape[1]):
        s = np.sort(pts[:, d])
        diff = np.diff(s)
        diff = diff[diff > 0]
        if diff.size:
            spacings.append(float(np.median(diff)))
    if not spacings:
        return 0.0
    return float(np.median(spacings))


def box_counting_dimension(points, n_scales=8):
    """Minkowski (box-counting) dimension of a point set.

    d(S) = −lim_{ε→0} log N(ε) / log ε   (OLS fit over scales)

    Parameters
    ----------
    points : array_like, shape (N, 2)
        Point coordinates.
    n_scales : int
        Number of box sizes (default 8).

    Returns
    -------
    float
        Estimated box-counting dimension.
    """
    pts = np.asarray(points, dtype=float)
    if pts.shape[0] < 4:
        return 0.0
    span = float(np.max(pts.max(axis=0) - pts.min(axis=0)))
    if span <= 0:
        return 0.0
    med = _median_spacing(pts)
    epsilons = np.geomspace(max(3.0 * med, span / 200.0), span / 3.0,
                            n_scales)
    logN = np.empty(n_scales)
    logE = np.empty(n_scales)
    for k, eps in enumerate(epsilons):
        if eps <= 0:
            logN[k] = 0.0
            logE[k] = 0.0
            continue
        cell = np.floor(pts / eps).astype(np.int64)
        n_cells = np.unique(cell, axis=0).shape[0]
        logN[k] = np.log(max(n_cells, 1))
        logE[k] = np.log(eps)
    # OLS: log N ~ −d · log ε  (note log ε is negative)
    A = np.stack([logE, np.ones_like(logE)], axis=-1)
    coef, *_ = np.linalg.lstsq(A, logN, rcond=None)
    return float(-coef[0])


def _matched_null(pts, rng):
    """Matched-spacing random null: same count, jittered positions."""
    jitter = rng.normal(0.0, 1.0, size=pts.shape) * np.std(pts, axis=0)
    return pts + jitter


def d_fold(x, y, u, threshold="p90", n_null=30, radius=None, seed=42):
    """Folding index: singularity-set dimension minus matched null.

    D_fold = d(S_θ) − d(S_θ^null)   (null: median of n_null draws)

    Parameters
    ----------
    x, y : array_like
        Station coordinates.
    u : array_like
        Height field (e.g. |dH| residual magnitude, mm/yr).
    threshold : str or float
        'p90' / 'p95' / 'p99' quantile, or an absolute value.
    n_null : int
        Number of matched random nulls (default 30).
    radius : float, optional
        Local-fit neighbourhood radius.
    seed : int
        RNG seed for the null draws.

    Returns
    -------
    dict
        Keys: D_fold, d_singularity, d_null_median, n_singularity,
        threshold_value.
    """
    x = np.asarray(x, dtype=float).ravel()
    y = np.asarray(y, dtype=float).ravel()
    u = np.asarray(u, dtype=float).ravel()

    K = gaussian_curvature(x, y, u, radius=radius)

    if isinstance(threshold, str):
        q = float(threshold[1:]) / 100.0 if threshold[0] == "p" else 0.90
        thr = float(np.quantile(np.abs(K), q))
    else:
        thr = float(threshold)
        q = float(np.mean(np.abs(K) > thr))

    mask = np.abs(K) > thr
    sing = np.stack([x[mask], y[mask]], axis=-1)
    if sing.shape[0] < 4:
        return {
            "D_fold": 0.0, "d_singularity": 0.0, "d_null_median": 0.0,
            "n_singularity": int(sing.shape[0]), "threshold_value": thr,
            "quantile": q,
        }

    d_sing = box_counting_dimension(sing)
    rng = np.random.default_rng(seed)
    d_nulls = np.array([
        box_counting_dimension(_matched_null(sing, rng))
        for _ in range(n_null)
    ])
    d_null_med = float(np.median(d_nulls))

    return {
        "D_fold": d_sing - d_null_med,
        "d_singularity": d_sing,
        "d_null_median": d_null_med,
        "n_singularity": int(sing.shape[0]),
        "threshold_value": thr,
        "quantile": q,
    }


def singularity_set_dimension(x, y, u, threshold="p90", radius=None):
    """Box-counting dimension of the singularity set alone."""
    x = np.asarray(x, dtype=float).ravel()
    y = np.asarray(y, dtype=float).ravel()
    u = np.asarray(u, dtype=float).ravel()
    K = gaussian_curvature(x, y, u, radius=radius)
    if isinstance(threshold, str):
        q = float(threshold[1:]) / 100.0
        thr = float(np.quantile(np.abs(K), q))
    else:
        thr = float(threshold)
    mask = np.abs(K) > thr
    sing = np.stack([x[mask], y[mask]], axis=-1)
    if sing.shape[0] < 4:
        return 0.0
    return box_counting_dimension(sing)
