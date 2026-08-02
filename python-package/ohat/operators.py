"""6D Ô-HAT operators — mathematical definitions per spec v1.2.

Each function is a direct implementation of the published definitions
(Zenodo DOI: 10.5281/zenodo.21760992). All functions are pure numpy.
"""

import numpy as np


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _safe_mean(x, epsilon=1e-12):
    """Mean with degenerate-array guard."""
    x = np.asarray(x, dtype=float)
    if x.size == 0:
        return 0.0
    return float(np.mean(x))


def _safe_var(x, epsilon=1e-12):
    """Variance with degenerate-array guard."""
    x = np.asarray(x, dtype=float)
    if x.size == 0:
        return 0.0
    return float(np.var(x))


def _pearson(x, y):
    """Pearson correlation with degenerate guard."""
    x = np.asarray(x, dtype=float).ravel()
    y = np.asarray(y, dtype=float).ravel()
    if x.size < 2:
        return 0.0
    sx = np.std(x)
    sy = np.std(y)
    if sx == 0.0 or sy == 0.0:
        return 0.0
    return float(np.corrcoef(x, y)[0, 1])


# ---------------------------------------------------------------------------
# Dimension 1: dH_curl (noise curl / rigidity)
# ---------------------------------------------------------------------------

def dH_curl(z1, z2, core_mask, shell_mask, epsilon=1e-12):
    """Core-shell coupling difference (operator family, estimator A).

    dH_curl = Shell_mean(c) − Core_mean(c),  c = z1·z2

    Parameters
    ----------
    z1, z2 : array_like
        Standardized two-level fields (shape (Nx, Ny) or (N,)).
    core_mask, shell_mask : array_like, bool
        Boolean masks selecting core / shell regions.
    epsilon : float
        Numerical stability constant.

    Returns
    -------
    float
        Negative → core-condensed (structure formation);
        ~0 → uniform; positive → shell-dominant (dissipation).

    Notes
    -----
    This is the domain-adapted estimator for continuous coupled fields
    (e.g. typhoon 850/200 hPa vorticity). The discrete spatial-curl
    estimator (plate GPS) is available as :func:`dH_curl_spatial`.
    """
    z1 = np.asarray(z1, dtype=float)
    z2 = np.asarray(z2, dtype=float)
    c = z1 * z2
    core = np.asarray(core_mask, dtype=bool)
    shell = np.asarray(shell_mask, dtype=bool)
    core_val = _safe_mean(c[core], epsilon)
    shell_val = _safe_mean(c[shell], epsilon)
    return shell_val - core_val


def dH_curl_spatial(dve, dvn, lon2d, lat2d, epsilon=1e-12):
    """Discrete spatial curl estimator (plate-GPS domain).

    curl_z = ∂vn/∂x − ∂ve/∂y  (finite differences on a 2° grid).

    Parameters
    ----------
    dve, dvn : array_like
        Residual east / north velocity components, shape (Nx, Ny).
    lon2d, lat2d : array_like
        Longitude / latitude grids (degrees), same shape.

    Returns
    -------
    float
        Mean spatial curl over the grid (sign convention identical:
        negative → core-condensed).
    """
    dve = np.asarray(dve, dtype=float)
    dvn = np.asarray(dvn, dtype=float)
    lon2d = np.asarray(lon2d, dtype=float)
    lat2d = np.asarray(lat2d, dtype=float)

    # scale degrees to km at each latitude row (1° lon ~ cos(lat))
    dlat = np.gradient(lat2d, axis=0)
    dlon = np.gradient(lon2d, axis=1) * np.cos(np.deg2rad(lat2d))

    d_vn_dx = np.gradient(dvn, axis=1) / np.where(dlon == 0, epsilon, dlon)
    d_ve_dy = np.gradient(dve, axis=0) / np.where(dlat == 0, epsilon, dlat)
    curl_z = d_vn_dx - d_ve_dy
    return float(np.nanmean(curl_z))


# ---------------------------------------------------------------------------
# Dimension 2: θ₁ (principal geometric angle)
# ---------------------------------------------------------------------------

def theta_1(vectors):
    """Principal geometric angle from PCA of residual vectors.

    θ₁ = atan2(PC₂, PC₁)   (degrees)

    Parameters
    ----------
    vectors : array_like, shape (N, D)
        Residual vectors (e.g. (dve, dvn) pairs for N stations).

    Returns
    -------
    float
        Principal-axis angle in degrees.
        ~10° → highly organized; ~55° → random noise field.
    """
    v = np.asarray(vectors, dtype=float)
    if v.ndim == 1:
        v = v.reshape(-1, 1)
    if v.shape[0] < 2:
        return 0.0
    cov = np.cov(v.T)
    if cov.size == 1:
        return 0.0
    evals, evecs = np.linalg.eigh(cov)
    # order descending
    order = np.argsort(evals)[::-1]
    pc1 = evecs[:, order[0]]
    pc2 = evecs[:, order[1]] if v.shape[1] > 1 else np.array([0.0, 1.0])
    return float(np.degrees(np.arctan2(pc2[0], pc1[0])))


# ---------------------------------------------------------------------------
# Dimension 3: χ_eff (effective compressibility)
# ---------------------------------------------------------------------------

def chi_eff(coupling_field, epsilon=1e-12):
    """Effective compressibility: geometric constraint of the potential well.

    χ_eff = Var(c) / Mean(c)

    Parameters
    ----------
    coupling_field : array_like
        Coupling field c = z1·z2 (or residual activity field).
    epsilon : float
        Numerical stability constant.

    Returns
    -------
    float
        ~3.0 → strong geometric constraint (organized); → 0 → weak.
    """
    c = np.asarray(coupling_field, dtype=float)
    m = _safe_mean(c, epsilon)
    if abs(m) < epsilon:
        return 0.0
    return _safe_var(c, epsilon) / abs(m)


# ---------------------------------------------------------------------------
# Dimension 4: H (helicity / core-shell helicity)
# ---------------------------------------------------------------------------

def helicity(z1, z2, core_mask=None, shell_mask=None):
    """Two-level helicity: spatial Pearson correlation of standardized fields.

    H = Pearson(z1, z2);  ΔH = H_core − H_shell

    Parameters
    ----------
    z1, z2 : array_like
        Standardized two-level fields.
    core_mask, shell_mask : array_like, bool, optional
        If given, ΔH is returned additionally.

    Returns
    -------
    H : float
    delta_H : float, optional
        H_core − H_shell (only if masks provided).
    """
    z1 = np.asarray(z1, dtype=float)
    z2 = np.asarray(z2, dtype=float)
    H = _pearson(z1, z2)
    if core_mask is None or shell_mask is None:
        return H
    cm = np.asarray(core_mask, dtype=bool)
    sm = np.asarray(shell_mask, dtype=bool)
    H_core = _pearson(z1[cm], z2[cm])
    H_shell = _pearson(z1[sm], z2[sm])
    return H, H_core - H_shell


# ---------------------------------------------------------------------------
# Dimension 5: Ô Index (oscillation / cumulative-release index)
# ---------------------------------------------------------------------------

def o_hat(field, epsilon=1e-12):
    """Ô Index: amplitude asymmetry (activity concentration).

    Primary: positive/negative excursion ratio.
    Fallback (for one-sided fields): Var(a)/Mean(a).

    Parameters
    ----------
    field : array_like
        Residual activity field (signed; zero-centered expected).
    epsilon : float
        Numerical stability constant.

    Returns
    -------
    float
        > 2.0 → continuous flow (structured accumulate-release);
        1.0–2.0 → transition; < 1.0 → regime saturation.
    """
    f = np.asarray(field, dtype=float)
    pos = f[f > epsilon]
    neg = f[f < -epsilon]
    n_pos = pos.size
    n_neg = neg.size
    if n_neg > 0:
        return float(n_pos) / float(n_neg)
    # one-sided field: Var/Mean form
    a = np.abs(f)
    m = _safe_mean(a, epsilon)
    if abs(m) < epsilon:
        return 0.0
    return _safe_var(a, epsilon) / m


# ---------------------------------------------------------------------------
# Dimension 6: D₁ Index (fragmentation / cascade index)
# ---------------------------------------------------------------------------

def d1(coupling_field, epsilon=1e-12):
    """Fragmentation / cascade index.

    D₁ = Var(c⁺) / Mean(c⁺),  c⁺ = {c > 0}

    Parameters
    ----------
    coupling_field : array_like
        Coupling field.
    epsilon : float
        Numerical stability constant.

    Returns
    -------
    float
        1–3 compact; 3–10 mild; 10–50 moderate; > 50 explosive.
    """
    c = np.asarray(coupling_field, dtype=float)
    c_pos = c[c > epsilon]
    m = _safe_mean(c_pos, epsilon)
    if abs(m) < epsilon:
        return 0.0
    return _safe_var(c_pos, epsilon) / m


# ---------------------------------------------------------------------------
# Full 6D vector
# ---------------------------------------------------------------------------

def ohat_6d(z1, z2, core_mask=None, shell_mask=None, vectors=None,
            coupling_field=None, epsilon=1e-12):
    """Compute the full Ô₆D vector.

    Ô₆D = [dH_curl, θ₁, χ_eff, H, Ô, D₁]

    Parameters
    ----------
    z1, z2 : array_like
        Standardized two-level fields.
    core_mask, shell_mask : array_like, bool, optional
        Masks for core/shell regions (required for dH_curl and ΔH).
    vectors : array_like, shape (N, D), optional
        Residual vectors for θ₁ (default: stack of z1, z2).
    coupling_field : array_like, optional
        Coupling field (default: z1·z2).
    epsilon : float
        Numerical stability constant.

    Returns
    -------
    dict
        Keys: dH_curl, theta_1, chi_eff, H, delta_H, O, D1.
    """
    z1 = np.asarray(z1, dtype=float)
    z2 = np.asarray(z2, dtype=float)
    if coupling_field is None:
        coupling_field = z1 * z2
    if vectors is None:
        vectors = np.stack([z1.ravel(), z2.ravel()], axis=-1)

    out = {
        "theta_1": theta_1(vectors),
        "chi_eff": chi_eff(coupling_field, epsilon),
        "O": o_hat(coupling_field, epsilon),
        "D1": d1(coupling_field, epsilon),
    }

    if core_mask is not None and shell_mask is not None:
        out["dH_curl"] = dH_curl(z1, z2, core_mask, shell_mask, epsilon)
        H, dH = helicity(z1, z2, core_mask, shell_mask)
        out["H"] = H
        out["delta_H"] = dH
    else:
        out["dH_curl"] = None
        out["H"] = helicity(z1, z2)
        out["delta_H"] = None

    return out
