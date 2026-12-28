"""Planning a dose series: which doses, how many aliquots, how many scans.

    from eprdating import plan_series

    p = plan_series(De=(150, 50), D0=1500, aliquots=12)
    print(p.summary())
    p.doses                        # added dose of every aliquot

The error of De that a series would give is calculated before measuring it,
from the Fisher information of the dose-response fit (the smallest error an
unbiased fit can have with those points). Two things make a point uncertain:

* ``scatter``: the relative scatter between aliquots (mass, filling, position
  in the cavity, the dose given), which more scans do not reduce;
* ``noise``: the noise of the spectrum with one scan, relative to the intensity
  of the natural aliquot, which falls with the square root of the scans.

The doses are searched among practical series (some repeats of the natural
aliquot, the rest spread up to a maximum dose) and the best one is compared
with the theoretical optimum. De is not known before measuring, so it is given
with its uncertainty and the series is the best on average over that range.
:meth:`SeriesPlan.simulate` checks a plan by fitting simulated series.
"""

from __future__ import annotations

import math
import warnings
from collections.abc import Sequence
from dataclasses import dataclass, field, replace

import numpy as np

from ._types import ValueLike, as_value, format_value
from .doseresponse import MODELS, PARAM_NAMES, DoseResponseResult, fit_dose_response


def _curve(model: str, De: float, D0: float | None, linear: float) -> list[float]:
    """Parameters of the curve with intensity 1 for the natural aliquot."""
    if model == "LIN":
        return [De, 1.0 / De]
    if not (D0 is not None and D0 > 0):
        raise ValueError(f"the {model} model needs D0")
    if model == "SSE":
        return [De, 1.0 / (1.0 - math.exp(-De / D0)), D0]
    if model == "EXPLIN":  # ``linear``: slope of the linear part over the initial slope of the exponential
        i = 1.0 / ((1.0 - math.exp(-De / D0)) + linear * De / D0)
        return [De, i, D0, linear * i / D0]
    raise ValueError(f"no plan for the model {model!r}; choose LIN, SSE or EXPLIN")


def _jacobian(model: str, doses: np.ndarray, p: Sequence[float]) -> np.ndarray:
    """Derivatives of the intensity with respect to each parameter over its
    size, which gives a well-conditioned matrix."""
    size = np.abs(p)
    if model == "EXPLIN":  # the linear part can be zero and is fitted all the same
        size[3] = max(size[3], 0.1 * size[1] / size[2])
    f, out = MODELS[model], []
    for j, s in enumerate(size):
        h = 1e-5 * s
        hi, lo = list(p), list(p)
        hi[j], lo[j] = p[j] + h, p[j] - h
        out.append((f(doses, *hi) - f(doses, *lo)) / 2e-5)
    return np.array(out).T


def expected_De_error(doses: Sequence[float], De: float, D0: float | None = None, *, model: str = "SSE",
                      scatter: float = 0.03, noise: float = 0.0, scans: int = 1, linear: float = 0.0) -> float:
    """1-sigma error of De expected from a series with these added doses
    (``inf`` when the doses cannot fix all the parameters)."""
    model = model.upper()
    D = np.asarray(doses, float)
    p = _curve(model, De, D0, linear)
    if np.unique(D).size < len(p):
        return math.inf
    intensity = MODELS[model](D, *p)
    var = (scatter * intensity) ** 2 + noise**2 / scans
    J = _jacobian(model, D, p)
    info = (J / var[:, None]).T @ J
    try:
        c = np.linalg.inv(info)[0, 0]
    except np.linalg.LinAlgError:
        return math.inf
    return De * math.sqrt(c) if c > 0 and np.linalg.cond(info) < 1e13 else math.inf


def _round_dose(x: float) -> float:
    """A dose easy to give: two significant figures, the second even or 5."""
    if x <= 0:
        return 0.0
    k = 10.0 ** (math.floor(math.log10(x)) - 1)
    m = x / k
    steps = [*range(10, 20), *range(20, 50, 2), *range(50, 105, 5)]
    return min(steps, key=lambda s: abs(s - m)) * k


def _best_possible(n: int, De: float, D0, top: float, kw: dict) -> float:
    """Error of the optimal design for De with ``n`` aliquots, without asking
    for several dose levels (multiplicative algorithm on a grid of doses)."""
    model, scatter, noise, scans, linear = kw["model"], kw["scatter"], kw["noise"], kw["scans"], kw["linear"]
    p = _curve(model, De, D0, linear)
    grid = np.concatenate([[0.0], np.geomspace(top / 300, top, 90)])
    var = (scatter * MODELS[model](grid, *p)) ** 2 + noise**2 / scans
    J = _jacobian(model, grid, p) / np.sqrt(var)[:, None]
    w = np.full(grid.size, 1.0 / grid.size)
    for _ in range(600):
        info = (J * w[:, None]).T @ J
        x = np.linalg.solve(info + 1e-12 * np.trace(info) * np.eye(len(p)), np.eye(len(p))[0])
        g = np.abs(J @ x)
        w = w * g / np.sum(w * g)
    info = (J * w[:, None]).T @ J
    return De * math.sqrt(np.linalg.pinv(info)[0, 0] / n)


@dataclass
class SeriesPlan:
    """A dose series and the error of De expected from it."""

    doses: np.ndarray  # added dose of every aliquot
    De: float
    De_sigma: float  # expected 1-sigma error at the De assumed
    De_range: tuple[float, float]  # range of De considered
    worst: float  # largest relative error in that range
    D0: float | None
    model: str
    scatter: float
    noise: float
    scans: int
    linear: float = 0.0
    optimum: float = math.nan  # error of the theoretical optimum with as many aliquots
    unit: str = "Gy"
    alternatives: list[dict] = field(default_factory=list)

    @property
    def relative(self) -> float:
        return self.De_sigma / self.De

    @property
    def levels(self) -> list[tuple[float, int]]:
        """``(added dose, aliquots with it)``."""
        d, n = np.unique(self.doses, return_counts=True)
        return [(float(a), int(b)) for a, b in zip(d, n, strict=True)]

    @property
    def limited_by(self) -> str:
        """"noise" or "scatter": what the error of De comes from mostly."""
        kw = {"model": self.model, "linear": self.linear, "scans": self.scans}
        only = expected_De_error(self.doses, self.De, self.D0, scatter=self.scatter, noise=0.0, **kw)
        return "scatter" if only**2 > 0.5 * self.De_sigma**2 else "noise"

    def error(self, *, aliquots: int | None = None, scans: int | None = None, scatter: float | None = None) -> float:
        """Expected error of De with more aliquots (the same doses, repeated in
        proportion), other scans or another scatter."""
        s = expected_De_error(self.doses, self.De, self.D0, model=self.model, linear=self.linear, noise=self.noise,
                              scatter=self.scatter if scatter is None else scatter,
                              scans=self.scans if scans is None else scans)
        return s if aliquots is None else s * math.sqrt(self.doses.size / aliquots)

    def aliquots_for(self, target: float) -> int:
        """Aliquots needed for a relative error ``target`` of De."""
        return max(math.ceil(self.doses.size * (self.relative / target) ** 2 - 1e-9), len(PARAM_NAMES[self.model]) + 1)

    def simulate(self, n: int = 300, seed: int | None = None) -> dict[str, float]:
        """Fit ``n`` simulated series: mean and scatter of De, and the share of
        series in which the fit failed or gave a De of 0 or more than ten times the true one."""
        rng = np.random.default_rng(seed)
        p = _curve(self.model, self.De, self.D0, self.linear)
        true = MODELS[self.model](self.doses, *p)
        s = np.sqrt((self.scatter * true) ** 2 + self.noise**2 / self.scans)
        out = []
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            for _ in range(n):
                try:
                    d = fit_dose_response(self.doses, true + s * rng.standard_normal(s.size), self.model, sigma=s, p0=p,
                                          scale_errors=False).De
                except (RuntimeError, ValueError):
                    continue
                if 1e-3 * self.De < d < 10 * self.De:
                    out.append(d)
        x = np.array(out)
        return {"mean": float(x.mean()), "std": float(x.std(ddof=1)), "median": float(np.median(x)),
                "failed": 1.0 - x.size / n}

    def summary(self) -> str:
        u = self.unit
        text = ", ".join(f"{d:g}" + (f" (x{k})" if k > 1 else "") for d, k in self.levels)
        lines = [f"{self.doses.size} aliquots, added doses ({u}): {text}",
                 (f"  expected De = {format_value(self.De, self.De_sigma)} {u}  ({100 * self.relative:.2g} %; at worst "
                  f"{100 * self.worst:.2g} % for a De between {format_value(self.De_range[0], digits=2)} and "
                  f"{format_value(self.De_range[1], digits=2)} {u})"),
                 f"  model {self.model}" + (f", D0 = {self.D0:g} {u}" if self.D0 else "")
                 + f"; scatter {100 * self.scatter:.2g} %, noise {100 * self.noise:.2g} % of the natural per scan, "
                 f"{self.scans} scan(s)"]
        if math.isfinite(self.optimum):
            lines.append(f"  the best possible with {self.doses.size} aliquots would be "
                         f"{100 * self.optimum / self.De:.2g} %")
        lines.append("  the error comes mostly from the " + (
            "scatter between aliquots: more aliquots help, more scans do not" if self.limited_by == "scatter"
            else "noise of the spectra: more scans help as much as more aliquots"))
        return "\n".join(lines)


def _family(n: int, tops: Sequence[float], npar: int):
    """Practical series of ``n`` aliquots: repeats of the natural and doses
    spread up to each maximum, evenly or closer together at the start."""
    for top in tops:
        for naturals in (1, 2, 3, 4):
            for last in (1, 2, 3):
                k = n - naturals - last  # doses in between
                if k < max(npar - 2, 1) or naturals > n // 3 + 1:
                    continue
                for q in (1.0, 1.5, 2.0, 3.0):
                    mid = top * (np.arange(1, k + 1) / (k + 1)) ** q
                    yield np.concatenate([np.zeros(naturals), mid, np.full(last, top)])


def plan_series(De: ValueLike, D0: float | None = None, *, model: str = "SSE", aliquots: int = 10,
                scatter: float = 0.03, noise: float = 0.0, scans: int = 1, max_dose: float | None = None,
                linear: float = 0.0, round_doses: bool = True, unit: str = "Gy") -> SeriesPlan:
    """Best practical dose series for a De that is only roughly known.

    De       : the De expected, with its uncertainty: ``(150, 50)``.
    D0       : saturation dose of the material, in the same unit (not for "LIN").
    aliquots : number of aliquots, the natural ones included.
    scatter  : relative scatter between aliquots (0.03: 3 %).
    noise    : noise of the intensity with one scan over the intensity of the
               natural aliquot (0.2: the natural has a signal-to-noise of 5).
    scans    : scans per spectrum.
    max_dose : largest dose that can be given; by default 20 times De or three
               times D0, whichever is smaller.
    linear   : for "EXPLIN", slope of the linear part over the initial slope of
               the exponential.
    unit     : only for the texts (e.g. "kGy" for clays).
    """
    model = model.upper()
    q = as_value(De)
    if not q.value > 0:
        raise ValueError("give a positive De")
    npar = len(_curve(model, q.value, D0, linear))
    if aliquots < npar + 1:
        raise ValueError(f"the {model} model needs at least {npar + 1} aliquots")
    if not (scatter > 0 or noise > 0):
        raise ValueError("give a scatter or a noise: without them any series would be perfect")
    top = max_dose if max_dose is not None else 20 * q.value if model == "LIN" else min(20 * q.value, 3 * D0)
    # De as a lognormal of that width: five values with their weights (Gauss-Hermite)
    width = math.sqrt(math.log(1 + (q.sigma / q.value) ** 2))
    x, w = np.polynomial.hermite_e.hermegauss(5)
    Des, w = (q.value * np.exp(width * x), w / w.sum()) if width > 0 else (np.array([q.value]), np.ones(1))
    kw = {"model": model, "scatter": scatter, "noise": noise, "scans": scans, "linear": linear}

    def score(d) -> float:
        return math.sqrt(sum(wi * (expected_De_error(d, v, D0, **kw) / v) ** 2 for v, wi in zip(Des, w, strict=True)))

    tops = [t for t in np.geomspace(0.5 * q.value, top, 16) if t <= top] if top > 0.5 * q.value else [top]
    found = []
    for d in _family(aliquots, tops, npar):
        d = np.array([_round_dose(v) for v in d]) if round_doses else d
        if max_dose is not None:
            d = np.minimum(d, max_dose)
        found.append((score(d), float(d.max()), d))
    found.sort(key=lambda t: t[0])
    if not found or not math.isfinite(found[0][0]):
        raise ValueError("no series with these limits fixes De: allow a larger dose or more aliquots")
    # among series as good within 3 %, the one with the smallest maximum dose: less irradiation, less risk of
    # another defect growing at high doses
    limit = 1.03 * found[0][0]
    _, _, best = min((t for t in found if t[0] <= limit), key=lambda t: (t[1], t[0]))
    lo, hi = (float(Des[1]), float(Des[-2])) if width > 0 else (q.value, q.value)
    worst = max(expected_De_error(best, v, D0, **kw) / v for v in (lo, q.value, hi))
    by_top: dict[float, float] = {}
    for s, t, _ in found:
        by_top.setdefault(t, s)
    return SeriesPlan(np.sort(best), q.value, expected_De_error(best, q.value, D0, **kw), (lo, hi), worst, D0, model,
                      scatter, noise, scans, linear, _best_possible(aliquots, q.value, D0, top, kw), unit,
                      [{"max_dose": t, "relative_error": s} for t, s in sorted(by_top.items()) if math.isfinite(s)])


def plan_from_pilot(fit: DoseResponseResult, *, aliquots: int = 10, scans: int = 1, pilot_scans: int = 1,
                    **kw) -> SeriesPlan:
    """Plan the next series from a first one: De, D0, noise and scatter are
    taken from its fit. Without the measured errors of the points (``sigma``)
    noise and scatter cannot be told apart, and all of it is taken as scatter.

    pilot_scans : scans of the pilot spectra; scans : scans planned.
    """
    natural = abs(float(fit.predict(0.0)))
    s = np.zeros(fit.dose.size) if fit.sigma is None else np.asarray(fit.sigma, float)
    noise = float(np.median(s)) / natural
    pred = fit.predict(fit.dose)
    dof = max(fit.dose.size - len(fit.params), 1)
    # scatter left once the noise is taken out of the residuals
    excess = float(np.sum((fit.residuals() ** 2 - s**2) / pred**2)) / dof
    scatter = max(math.sqrt(max(excess, 0.0)), 0.01)
    p = {"model": fit.model, "D0": fit.params.get("D0"), "scatter": scatter,
         "noise": noise * math.sqrt(pilot_scans), "scans": scans, "aliquots": aliquots}
    if fit.model == "EXPLIN":
        p["linear"] = max(fit.params["m"], 0.0) * fit.params["D0"] / fit.params["Imax"]
    p.update(kw)
    return plan_series((fit.De, min(fit.De_sigma, 0.8 * fit.De)), p.pop("D0"), **p)


def useful_De_error(budget, share: float = 0.2) -> float:
    """Error of De (Gy) below which measuring it better hardly improves the age:
    the one that makes ``share`` (20 %) of the variance of the age, the rest
    being that of the other inputs. ``budget``: ``sample.error_budget()``."""
    r = budget.row("De")
    rest = sum(x.effect**2 for x in budget.rows if x.key != "De")
    slope = abs(r.effect) / r.sigma  # ka per Gy
    return math.sqrt(rest * share / (1 - share)) / slope


def with_doses(plan: SeriesPlan, doses: Sequence[float]) -> SeriesPlan:
    """The same assumptions with another series, to compare your own doses."""
    d = np.sort(np.asarray(doses, float))
    kw = {"model": plan.model, "scatter": plan.scatter, "noise": plan.noise, "scans": plan.scans, "linear": plan.linear}
    worst = max(expected_De_error(d, v, plan.D0, **kw) / v for v in (*plan.De_range, plan.De))
    return replace(plan, doses=d, De_sigma=expected_De_error(d, plan.De, plan.D0, **kw), worst=worst,
                   optimum=math.nan if d.size != plan.doses.size else plan.optimum, alternatives=[])


__all__ = ["SeriesPlan", "expected_De_error", "plan_from_pilot", "plan_series", "useful_De_error", "with_doses"]
