"""Dose-response curve (DRC) fitting and equivalent dose (De) estimation.

Additive-dose protocol: aliquots receive laboratory doses ``D`` on top of the
natural (archaeological) dose. The ESR intensity is modelled as a function of
the *total* dose ``D + De`` and the curve is extrapolated back to zero
intensity, where ``D = -De``.

Models (``x = D + De``):

========  ==============================================================
``"SSE"``     single saturating exponential  ``Imax * (1 - exp(-x/D0))``
``"EXPLIN"``  exponential + linear  ``Imax * (1 - exp(-x/D0)) + m*x``
``"DSE"``     double saturating exponential
``"LIN"``     linear ``m * x`` (only for doses far below saturation)
========  ==============================================================
"""

from __future__ import annotations

import warnings
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import OptimizeWarning, curve_fit


def _sse(D, De, Imax, D0):
    return Imax * (1.0 - np.exp(-(D + De) / D0))


def _explin(D, De, Imax, D0, m):
    x = D + De
    return Imax * (1.0 - np.exp(-x / D0)) + m * x


def _dse(D, De, I1, D01, I2, D02):
    x = D + De
    return I1 * (1.0 - np.exp(-x / D01)) + I2 * (1.0 - np.exp(-x / D02))


def _lin(D, De, m):
    return m * (D + De)


MODELS: dict[str, Callable] = {"SSE": _sse, "EXPLIN": _explin, "DSE": _dse, "LIN": _lin}
PARAM_NAMES: dict[str, Sequence[str]] = {
    "SSE": ("De", "Imax", "D0"),
    "EXPLIN": ("De", "Imax", "D0", "m"),
    "DSE": ("De", "I1", "D01", "I2", "D02"),
    "LIN": ("De", "m"),
}


@dataclass
class DoseResponseResult:
    """Outcome of :func:`fit_dose_response`."""

    model: str
    params: dict[str, float]
    errors: dict[str, float]
    covariance: np.ndarray
    dose: np.ndarray
    intensity: np.ndarray
    sigma: np.ndarray | None
    chi2_red: float
    r2: float
    _popt: np.ndarray = field(repr=False, default=None)
    De_min: float = 0.0

    @property
    def De(self) -> float:
        """Equivalent dose (same units as the input doses, usually Gy)."""
        return self.params["De"]

    @property
    def De_sigma(self) -> float:
        return self.errors["De"]

    def predict(self, dose) -> np.ndarray:
        """Evaluate the fitted curve at the given added doses."""
        return MODELS[self.model](np.asarray(dose, float), *self._popt)

    def residuals(self) -> np.ndarray:
        return self.intensity - self.predict(self.dose)

    def De_samples(self, n: int, rng: np.random.Generator | None = None) -> np.ndarray:
        """Draw De from the fit's multivariate-normal parameter distribution.

        Useful to feed Monte Carlo age calculations. Note this is the
        linearised (covariance) approximation; for strongly non-linear fits a
        bootstrap is preferable (see :func:`bootstrap_De`).
        """
        rng = rng or np.random.default_rng()
        draws = rng.multivariate_normal(self._popt, self.covariance, size=n)
        return draws[:, 0]

    def summary(self) -> str:
        lines = [f"Model {self.model}:  De = {self.De:.4g} ± {self.De_sigma:.2g}"]
        for k in self.params:
            if k != "De":
                lines.append(f"  {k:5s} = {self.params[k]:.4g} ± {self.errors[k]:.2g}")
        lines.append(f"  chi2_red = {self.chi2_red:.3g}, R² = {self.r2:.5f}")
        return "\n".join(lines)


#: units of each parameter: powers of (dose, intensity)
_UNITS: dict[str, Sequence[tuple[int, int]]] = {
    "SSE": ((1, 0), (0, 1), (1, 0)),
    "EXPLIN": ((1, 0), (0, 1), (1, 0), (-1, 1)),
    "DSE": ((1, 0), (0, 1), (1, 0), (0, 1), (1, 0)),
    "LIN": ((1, 0), (-1, 1)),
}


def _grid_guesses(model: str, D: np.ndarray, I: np.ndarray, w: np.ndarray, De_min: float, n: int = 3) -> list[list]:
    """The ``n`` best starting points of a grid of De and D0 (doses over the
    largest one). The other parameters are linear and are solved for each point."""
    De = np.geomspace(1e-3, 10.0, 17)
    De = De[De > De_min] if np.isfinite(De_min) else De
    D0 = np.geomspace(0.03, 30.0, 13)
    shapes = [(a, b) for i, a in enumerate(D0) for b in D0[i + 2:]] if model == "DSE" else [(a,) for a in D0]
    found = []
    for q in De:
        x = D + q
        for shape in shapes:
            columns = [1.0 - np.exp(-x / d) for d in shape] + ([x] if model == "EXPLIN" else [])
            A = np.column_stack(columns) * w[:, None]
            c, *_ = np.linalg.lstsq(A, I * w, rcond=None)
            if np.any(c[:len(shape)] <= 0):
                continue
            linear = list(c)
            p = [q, linear[0], shape[0], *linear[1:]] if model != "DSE" else [q, c[0], shape[0], c[1], shape[1]]
            found.append((float(np.sum((A @ c - I * w) ** 2)), p))
    found.sort(key=lambda z: z[0])
    return [p for _, p in found[:n]]


def _initial_guess(model: str, D: np.ndarray, I: np.ndarray) -> list:
    order = np.argsort(D)
    D, I = D[order], I[order]
    k = max(2, min(4, len(D)))
    levels = np.unique(D)
    if np.unique(D[:k]).size < min(3, levels.size):  # repeated doses: reach the third one
        k = int(np.sum(D <= levels[min(2, levels.size - 1)]))
    slope, intercept = np.polyfit(D[:k], I[:k], 1)
    De0 = intercept / slope if slope > 0 and intercept > 0 else (D.max() or 1.0) * 0.1
    D0 = D.max() or 1.0
    Imax = I.max() * 1.5
    if model == "SSE":
        return [De0, Imax, D0]
    if model == "EXPLIN":
        return [De0, Imax, D0, slope * 0.05]
    if model == "DSE":
        return [De0, Imax * 0.6, D0 * 0.3, Imax * 0.6, D0 * 3.0]
    if model == "LIN":
        s_all, c_all = np.polyfit(D, I, 1)  # all points: robust to a noisy low-dose end
        if s_all > 0:
            return [c_all / s_all, s_all]
        return [De0, max(abs(slope), 1e-12)]
    raise ValueError(model)


def fit_dose_response(
    dose: Sequence[float],
    intensity: Sequence[float],
    model: str = "SSE",
    sigma: Sequence[float] | None = None,
    weighting: str = "none",
    p0: Sequence[float] | None = None,
    max_dose: float | None = None,
    De_min: float = 0.0,
    scale_errors: bool = True,
) -> DoseResponseResult:
    """Fit an additive-dose curve and return De with its uncertainty.

    Parameters
    ----------
    dose, intensity
        Added laboratory dose (0 for the natural aliquot) and ESR intensity.
    model
        One of ``"SSE"``, ``"EXPLIN"``, ``"DSE"``, ``"LIN"``.
    sigma
        Per-point 1-sigma uncertainty of the intensity. Overrides ``weighting``.
    weighting
        ``"none"`` (equal weights) or ``"1/I^2"`` (relative errors, sigma ∝ I),
        the latter being common practice in ESR dating.
    p0
        Optional initial guess, in the order of ``PARAM_NAMES[model]``.
    max_dose
        Discard points with added dose above this value (Dmax test).
    De_min
        Lower bound of De (default 0). Use ``-np.inf`` to see where the data
        really extrapolate: a negative De flags an inconsistent series (e.g.
        weak low-dose points measured too low), which a bound at 0 would hide.
    scale_errors
        With explicit ``sigma``, inflate the covariance by ``chi2_red`` when
        it exceeds 1 (Birge ratio), so scatter not explained by the
        per-point errors (aliquot inhomogeneity, positioning in the cavity)
        reaches the De uncertainty.
    """
    model = model.upper()
    if model not in MODELS:
        raise ValueError(f"unknown model {model!r}; choose from {list(MODELS)}")
    D = np.asarray(dose, float)
    I = np.asarray(intensity, float)
    s = None if sigma is None else np.asarray(sigma, float)
    if D.shape != I.shape:
        raise ValueError("dose and intensity must have the same length")
    if max_dose is not None:
        keep = D <= max_dose
        D, I = D[keep], I[keep]
        s = None if s is None else s[keep]
    npar = len(PARAM_NAMES[model])
    if len(D) <= npar:
        raise ValueError(f"model {model} needs more than {npar} points, got {len(D)}")
    if np.unique(D).size < npar:
        raise ValueError(f"model {model} needs at least {npar} different doses, got {np.unique(D).size}")

    abs_sigma = s is not None
    if s is None and weighting == "1/I^2":
        s = np.abs(I)
    elif s is None and weighting != "none":
        raise ValueError("weighting must be 'none' or '1/I^2'")

    f = MODELS[model]
    # fitted with doses and intensities of order 1, so that the units do not matter
    u, v = float(np.max(np.abs(D))) or 1.0, float(np.max(np.abs(I))) or 1.0
    unit = np.array([u**a * v**b for a, b in _UNITS[model]])
    lower = [De_min / u] + [0.0] * (npar - 1)
    upper = [np.inf] * npar
    if model == "EXPLIN":
        lower[3] = -np.inf
    if p0 is not None:
        starts = [list(np.asarray(p0, float) / unit)]
    else:
        starts = [_initial_guess(model, D / u, I / v)]
        if model != "LIN":
            starts += _grid_guesses(model, D / u, I / v, np.ones_like(I) if s is None else np.min(s) / s, De_min / u)
    best, error = None, None
    for guess in starts:
        # keep the starting point strictly inside the bounds
        guess = [min(max(g, lo + 1e-9 * max(1.0, abs(lo)) if np.isfinite(lo) else g), hi)
                 for g, lo, hi in zip(guess, lower, upper, strict=True)]
        try:
            with warnings.catch_warnings(), np.errstate(over="ignore", invalid="ignore"):
                warnings.simplefilter("ignore", OptimizeWarning)
                p, c, info, *_ = curve_fit(
                    f, D / u, I / v, p0=guess, sigma=None if s is None else s / v, absolute_sigma=abs_sigma,
                    bounds=(lower, upper), maxfev=20000, ftol=1e-12, xtol=1e-12, gtol=1e-12, full_output=True,
                )
        except RuntimeError as e:
            error = e
            continue
        cost = float(np.sum(info["fvec"] ** 2))
        if best is None or cost < best[0] * (1 - 1e-9):
            best = cost, p, c
    if best is None:
        raise error
    popt, pcov = best[1] * unit, best[2] * np.outer(unit, unit)
    if not np.all(np.isfinite(pcov)):
        warnings.warn("the errors could not be estimated: the points do not determine every parameter of the model",
                      OptimizeWarning, stacklevel=2)
    resid = I - f(D, *popt)
    w = 1.0 if s is None else 1.0 / s**2
    chi2_red = float(np.sum(w * resid**2) / (len(D) - npar))
    if abs_sigma and scale_errors and chi2_red > 1:
        pcov = pcov * chi2_red
    perr = np.sqrt(np.diag(pcov))
    ss_tot = np.sum((I - I.mean()) ** 2)
    r2 = float(1 - np.sum(resid**2) / ss_tot) if ss_tot > 0 else float("nan")
    names = PARAM_NAMES[model]
    return DoseResponseResult(
        model=model,
        params=dict(zip(names, map(float, popt))),
        errors=dict(zip(names, map(float, perr))),
        covariance=pcov,
        dose=D,
        intensity=I,
        sigma=s,
        chi2_red=chi2_red,
        r2=r2,
        _popt=popt,
        De_min=De_min,
    )


def f_test(simple: DoseResponseResult, richer: DoseResponseResult) -> float:
    """p-value of the F-test between two fits of the same points, ``richer``
    having more parameters (e.g. "SSE" and "EXPLIN"). A small value (below 0.1
    is usual) means that the extra parameters are worth it; otherwise keep the
    simple model."""
    from scipy.stats import f as fisher

    if simple.dose.size != richer.dose.size or not np.array_equal(simple.dose, richer.dose):
        raise ValueError("the two fits must be of the same points")
    n, p1, p2 = simple.dose.size, len(simple.params), len(richer.params)
    if p2 <= p1 or n <= p2:
        raise ValueError("the second fit must have more parameters than the first, and fewer than points")

    def ssr(r):
        return r.chi2_red * (n - len(r.params))

    gain = max(ssr(simple) - ssr(richer), 0.0) / (p2 - p1)
    return float(fisher.sf(gain / (ssr(richer) / (n - p2)), p2 - p1, n - p2)) if ssr(richer) > 0 else 0.0


def bootstrap_De(result: DoseResponseResult, n: int = 1000, seed: int | None = None) -> np.ndarray:
    """Residual bootstrap of De. Returns the array of resampled De values."""
    rng = np.random.default_rng(seed)
    fitted = result.predict(result.dose)
    res = result.residuals()
    out = np.empty(n)
    p0 = list(result._popt)
    for i in range(n):
        I_star = fitted + rng.choice(res, size=res.size, replace=True)
        try:
            r = fit_dose_response(result.dose, I_star, result.model, sigma=result.sigma, p0=p0,
                                  De_min=result.De_min)
            out[i] = r.De
        except RuntimeError:
            out[i] = np.nan
    return out[np.isfinite(out)]
