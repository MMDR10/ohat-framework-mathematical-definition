"""OHATEngine — high-level entry point for the Ô-HAT framework."""

import numpy as np

from .operators import ohat_6d, dH_curl_spatial, chi_eff
from .dfold import d_fold


class OHATEngine:
    """Universal Ô-HAT phase-space operator engine.

    Computes the full 6D topological noise vector

        Ô₆D = [dH_curl, θ₁, χ_eff, H, Ô, D₁]

    and, optionally, the candidate 7th dimension D_fold.

    Examples
    --------
    >>> import numpy as np
    >>> from ohat import OHATEngine
    >>> rng = np.random.default_rng(0)
    >>> z1 = rng.normal(size=(20, 20)); z2 = rng.normal(size=(20, 20))
    >>> core = np.zeros((20, 20), bool); core[7:13, 7:13] = True
    >>> shell = ~core
    >>> engine = OHATEngine()
    >>> vec = engine.compute(z1, z2, core_mask=core, shell_mask=shell)
    >>> print(vec["O"])  # Ô index
    """

    def __init__(self, epsilon=1e-12, alpha=1.0):
        """Initialize the engine.

        Parameters
        ----------
        epsilon : float
            Numerical stability constant (default 1e-12).
        alpha : float
            Reserved weight parameter for future operator variants
            (kept for API stability; unused in the v1.2 spec).
        """
        self.epsilon = epsilon
        self.alpha = alpha

    def compute(self, z1=None, z2=None, coupling_field=None, vectors=None,
                core_mask=None, shell_mask=None):
        """Compute the full Ô₆D vector for a two-level field.

        Parameters
        ----------
        z1, z2 : array_like, optional
            Standardized two-level fields (e.g. 850/200 hPa vorticity).
            If coupling_field is given, z1/z2 may be omitted for the
            amplitude-type dimensions.
        coupling_field : array_like, optional
            Explicit coupling field c = z1·z2 (default: z1·z2).
        vectors : array_like, shape (N, D), optional
            Residual vectors for θ₁ (default: stack of z1, z2).
        core_mask, shell_mask : array_like, bool, optional
            Core/shell region masks (required for dH_curl and ΔH).

        Returns
        -------
        dict
            Keys: dH_curl, theta_1, chi_eff, H, delta_H, O, D1.
        """
        if coupling_field is None:
            if z1 is None or z2 is None:
                raise ValueError("Provide z1 & z2 or coupling_field.")
            coupling_field = np.asarray(z1, float) * np.asarray(z2, float)

        return ohat_6d(
            np.asarray(z1, float) if z1 is not None else coupling_field,
            np.asarray(z2, float) if z2 is not None else coupling_field,
            core_mask=core_mask,
            shell_mask=shell_mask,
            vectors=vectors,
            coupling_field=coupling_field,
            epsilon=self.epsilon,
        )

    def compute_residual(self, field, background_operator_fn):
        """Residual stripping: field − background estimate.

        Parameters
        ----------
        field : array_like
            Observed field.
        background_operator_fn : callable
            Function mapping field → smooth background estimate.

        Returns
        -------
        ndarray
            Residual field (structured noise, per Axiom 3).
        """
        field = np.asarray(field, dtype=float)
        background = np.asarray(background_operator_fn(field), dtype=float)
        return field - background

    def compute_plate_residual(self, dve, dvn, lon2d, lat2d,
                               coupling_field=None, threshold="p90",
                               radius=None, n_null=30):
        """Plate-GPS domain variant.

        Computes the 6D vector with the discrete spatial-curl estimator
        for dH_curl, plus the optional D_fold candidate dimension.

        Parameters
        ----------
        dve, dvn : array_like, shape (Nx, Ny)
            Residual east/north velocity components on a regular grid.
        lon2d, lat2d : array_like
            Grid coordinates (degrees).
        coupling_field : array_like, optional
            If omitted, uses √(dve² + dvn²) as the activity field.
        threshold : str or float
            D_fold singularity threshold ('p90'/'p95'/'p99' or value).
        radius : float, optional
            Local-fit neighbourhood radius for D_fold.
        n_null : int
            Number of matched nulls for D_fold.

        Returns
        -------
        dict
            Keys: 6D entries (dH_curl via spatial estimator) + D_fold
            result dict under 'D_fold'.
        """
        dve = np.asarray(dve, dtype=float)
        dvn = np.asarray(dvn, dtype=float)
        if coupling_field is None:
            coupling_field = np.sqrt(dve ** 2 + dvn ** 2)
        mag = coupling_field

        vec = ohat_6d(
            dve, dvn,
            coupling_field=mag,
            vectors=np.stack([dve.ravel(), dvn.ravel()], axis=-1),
            epsilon=self.epsilon,
        )
        # spatial curl estimator (sign: negative → core-condensed)
        vec["dH_curl"] = dH_curl_spatial(dve, dvn, lon2d, lat2d,
                                         self.epsilon)
        vec["chi_eff"] = chi_eff(mag, self.epsilon)

        # candidate 7th dimension
        x = lon2d.ravel()
        y = lat2d.ravel()
        u = mag.ravel()
        vec["D_fold"] = d_fold(x, y, u, threshold=threshold,
                               n_null=n_null, radius=radius)

        return vec
