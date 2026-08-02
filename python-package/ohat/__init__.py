"""Ô-HAT: 6-Dimensional Topological Noise Framework.

Rigorous implementation of the 6D phase-space topological operators:

    Ô₆D = [dH_curl, θ₁, χ_eff, H, Ô, D₁]

plus the candidate 7th dimension D_fold (singularity-set dimension
difference / folding index).

Mathematical definitions follow the published spec:
    tygtDc (2026). Ô-HAT: A 6-Dimensional Topological Noise Framework.
    Zenodo DOI: 10.5281/zenodo.21760992.
"""

from .engine import OHATEngine
from .operators import (
    dH_curl,
    dH_curl_spatial,
    theta_1,
    chi_eff,
    helicity,
    o_hat,
    d1,
)
from .dfold import d_fold, singularity_set_dimension, box_counting_dimension

__version__ = "1.2.0"

__all__ = [
    "OHATEngine",
    "dH_curl",
    "dH_curl_spatial",
    "theta_1",
    "chi_eff",
    "helicity",
    "o_hat",
    "d1",
    "d_fold",
    "singularity_set_dimension",
    "box_counting_dimension",
    "__version__",
]
