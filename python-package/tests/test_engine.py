"""Smoke + baseline tests for the ohat package (spec v1.2)."""

import numpy as np
import pytest

from ohat import (
    OHATEngine, dH_curl, dH_curl_spatial, theta_1, chi_eff,
    helicity, o_hat, d1, d_fold, box_counting_dimension,
)


@pytest.fixture
def rng():
    return np.random.default_rng(42)


@pytest.fixture
def field(rng):
    """20×20 standardized two-level random fields + masks."""
    z1 = rng.normal(size=(20, 20))
    z2 = rng.normal(size=(20, 20))
    core = np.zeros((20, 20), dtype=bool)
    core[7:13, 7:13] = True
    shell = ~core
    return z1, z2, core, shell


# ---------------------------------------------------------------------------
# Dimension 2: θ₁ (principal geometric angle)
# ---------------------------------------------------------------------------

def test_theta1_axis_aligned():
    v = np.column_stack([np.linspace(-1, 1, 500), np.zeros(500)])
    t = theta_1(v)
    assert abs(t) < 5.0, f"theta_1={t}"

def test_theta1_diagonal():
    v = np.column_stack([np.linspace(-1, 1, 500), np.linspace(-1, 1, 500)])
    t = theta_1(v)
    assert abs(abs(t) - 45.0) < 5.0, f"theta_1={t}"


# ---------------------------------------------------------------------------
# Dimension 5: Ô (excursion ratio)
# ---------------------------------------------------------------------------

def test_o_hat_symmetric():
    f = np.concatenate([np.ones(100), -np.ones(100)])
    assert abs(o_hat(f) - 1.0) < 1e-9

def test_o_hat_asymmetric():
    f = np.concatenate([np.ones(300), -np.ones(100)])
    assert abs(o_hat(f) - 3.0) < 1e-9

def test_o_hat_one_sided_fallback():
    # all-positive field → Var/Mean fallback (finite, > 0)
    f = np.abs(np.linspace(-1, 1, 100)) + 0.5
    assert o_hat(f) > 0


# ---------------------------------------------------------------------------
# Dimension 6: D₁
# ---------------------------------------------------------------------------

def test_d1_compact_vs_fragmented():
    # compact: concentrated identical positive coupling → Var = 0 → D₁ = 0
    compact = np.zeros(100)
    compact[45:55] = 10.0
    # fragmented: spread positive coupling with spread magnitudes → D₁ > 0
    frag = np.zeros(100)
    frag[::10] = np.arange(1.0, 11.0)
    assert d1(compact) < d1(frag)


# ---------------------------------------------------------------------------
# Dimension 1: dH_curl sign conventions
# ---------------------------------------------------------------------------

def test_dh_curl_uniform_zero():
    z1 = np.ones((10, 10))
    z2 = np.ones((10, 10))
    core = np.zeros((10, 10), bool); core[2:8, 2:8] = True
    shell = ~core
    assert abs(dH_curl(z1, z2, core, shell)) < 1e-9

def test_dh_curl_core_condensed_negative():
    # stronger coupling inside core → shell − core < 0
    z1 = np.ones((10, 10))
    z2 = np.ones((10, 10))
    core = np.zeros((10, 10), bool); core[2:8, 2:8] = True
    shell = ~core
    z1[core] = 3.0  # boost core coupling
    assert dH_curl(z1, z2, core, shell) < 0


def test_dh_curl_spatial_runs(field):
    z1, z2, _, _ = field
    lon = np.linspace(100, 120, 20)
    lat = np.linspace(-10, 10, 20)
    lon2d, lat2d = np.meshgrid(lon, lat)
    c = dH_curl_spatial(z1, z2, lon2d, lat2d)
    assert np.isfinite(c)


# ---------------------------------------------------------------------------
# Full engine
# ---------------------------------------------------------------------------

def test_engine_compute(field):
    z1, z2, core, shell = field
    eng = OHATEngine()
    vec = eng.compute(z1, z2, core_mask=core, shell_mask=shell)
    assert set(vec) == {"dH_curl", "theta_1", "chi_eff", "H", "delta_H", "O", "D1"}
    for k, v in vec.items():
        if v is not None:
            assert np.isfinite(v), f"{k}={v}"

def test_engine_random_noise_o_near_1(field):
    z1, z2, core, shell = field
    eng = OHATEngine()
    vec = eng.compute(z1, z2, core_mask=core, shell_mask=shell)
    # random symmetric noise → Ô close to 1
    assert 0.5 < vec["O"] < 2.0, f"O={vec['O']}"


# ---------------------------------------------------------------------------
# Candidate 7th dimension: box-counting dimension
# ---------------------------------------------------------------------------

def test_box_counting_dimension_line_dense():
    x = np.linspace(0, 1, 5000)
    pts = np.stack([x, np.zeros_like(x)], axis=-1)
    d = box_counting_dimension(pts)
    assert 0.85 < d < 1.15, f"d={d}"

def test_box_counting_dimension_grid_dense():
    gx, gy = np.meshgrid(np.linspace(0, 1, 100), np.linspace(0, 1, 100))
    pts = np.stack([gx.ravel(), gy.ravel()], axis=-1)
    d = box_counting_dimension(pts)
    assert 1.7 < d < 2.1, f"d={d}"

def test_d_fold_random_null_close_zero():
    rng = np.random.default_rng(7)
    x = rng.uniform(0, 10, 300)
    y = rng.uniform(0, 10, 300)
    u = rng.normal(size=300)
    res = d_fold(x, y, u, threshold="p90", n_null=10)
    assert abs(res["D_fold"]) < 0.4, f"D_fold={res['D_fold']}"

def test_d_fold_cluster_dimension_lower_than_random():
    # D_fold essence: clustered singularity set has lower box dimension
    rng = np.random.default_rng(3)
    line = np.stack([np.linspace(0, 1, 800),
                     np.zeros(800)], axis=-1)
    rnd = np.stack([rng.uniform(0, 1, 800),
                    rng.uniform(0, 1, 800)], axis=-1)
    d_line = box_counting_dimension(line)
    d_rnd = box_counting_dimension(rnd)
    assert d_line < d_rnd, f"d_line={d_line}, d_rnd={d_rnd}"


# ---------------------------------------------------------------------------
# Residual stripping (Axiom 3)
# ---------------------------------------------------------------------------

def test_compute_residual():
    eng = OHATEngine()
    field = np.arange(100, dtype=float).reshape(10, 10)
    res = eng.compute_residual(field, lambda f: np.full_like(f, f.mean()))
    assert abs(res.sum()) < 1e-9
