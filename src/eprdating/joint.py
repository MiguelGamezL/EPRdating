"""Joint age of several samples of the same event.

    from eprdating import joint_age

    j = joint_age([tooth1, tooth2, tooth3])
    print(j.summary())

Averaging ages as if they were independent makes the error too small: teeth
of one level share the sediment analysis, the water content, the cosmic dose
rate or the alpha efficiency, and an error in them moves all the ages
together. Here the error of every age is split with its error budget
(:mod:`eprdating.budget`) into the part that is its own and the part shared
with the others:

* the ages are weighted by their own errors;
* the shared inputs are added to the error of the mean without being
  divided by the number of samples;
* the scatter of the ages is compared with their own errors (chi-square).
  When it is larger than they explain (p < 0.05) the samples may not be of
  the same age, or some error is missing: the extra scatter is estimated and
  added to every age, as in a random-effects (central age) model.

An input is taken as shared when it belongs to the environment or is a
constant of the method (sediment, water, gamma, cosmic, alpha efficiency) and
has the same value and error in every sample: the same measurement. ``common``
chooses the inputs by hand.
"""

from __future__ import annotations

import math
import warnings
from collections.abc import Collection, Mapping, Sequence
from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2

from ._types import ValueLike, as_value, format_value
from .budget import error_budget, label_of
from .i18n import language

#: inputs that can be one measurement for all the samples of a level
_SHAREABLE = ("sed_", "gamma", "cosmic", "k_alpha", "change#", "geo_sediment_")


@dataclass
class JointAge:
    """Result of :func:`joint_age`. Ages and errors in ka."""

    age: float
    sigma: float  # total error of the joint age
    sigma_own: float  # part from the samples' own errors (and the extra scatter)
    sigma_common: float  # part from the shared inputs
    names: list[str]
    ages: np.ndarray
    own: np.ndarray  # own error of each age
    shared: np.ndarray  # shared error of each age
    weights: np.ndarray
    chi2: float
    p_value: float
    extra_scatter: float  # ka, 0 when the own errors explain the scatter
    common: list[str] = field(default_factory=list)  # keys of the shared inputs
    unit: str = "ka"  # unit for writing the ages: "ka", or "Ma" for clays

    @property
    def dof(self) -> int:
        return len(self.ages) - 1

    @property
    def consistent(self) -> bool:
        """Whether the own errors explain the scatter (p >= 0.05)."""
        return self.p_value >= 0.05

    @property
    def total(self) -> np.ndarray:
        """Error of each age, own and shared."""
        return np.hypot(self.own, self.shared)

    def departures(self) -> np.ndarray:
        """Distance of each age from the joint age of the *others*, in units
        of their own errors; beyond about 3 the sample deserves a look."""
        out = np.zeros(len(self.ages))
        w = 1.0 / self.own**2
        for i in range(len(self.ages)):
            m = np.arange(len(self.ages)) != i
            mean = np.sum(w[m] * self.ages[m]) / w[m].sum()
            out[i] = (self.ages[i] - mean) / math.sqrt(self.own[i] ** 2 + 1.0 / w[m].sum())
        return out

    def summary(self) -> str:
        with language("en"):
            shared = ", ".join(label_of(k)[0] for k in self.common) or "none"
        u, k = self.unit, 1e-3 if self.unit == "Ma" else 1.0
        lines = [(f"Joint age = {format_value(k * self.age, k * self.sigma)} {u}   ({len(self.ages)} samples; own "
                  f"errors ±{k * self.sigma_own:.2g}, shared inputs ±{k * self.sigma_common:.2g})"),
                 f"  chi2 = {self.chi2:.3g} for {self.dof} degrees of freedom, p = {self.p_value:.2g}"]
        if not self.consistent:
            lines.append(f"  the ages scatter more than their own errors: extra scatter of {k * self.extra_scatter:.2g} {u} "
                         "added to each one; check that the samples are of the same age")
        lines += [f"  {n:20s} {format_value(k * a, k * s)} {u}   weight {100 * w:.0f} %   {d:+.1f} sigma from the others"
                  for n, a, s, w, d in zip(self.names, self.ages, self.total, self.weights, self.departures(),
                                           strict=True)]
        lines.append(f"  shared inputs: {shared}")
        return "\n".join(lines)


def _extra_scatter(a: np.ndarray, s: np.ndarray) -> float:
    """Scatter to add to every error so that chi-square equals its degrees of
    freedom (Paule & Mandel 1982)."""
    def excess(t: float) -> float:
        w = 1.0 / (s**2 + t**2)
        return float(np.sum(w * (a - np.sum(w * a) / w.sum()) ** 2)) - (a.size - 1)

    if excess(0.0) <= 0:
        return 0.0
    hi = float(np.ptp(a)) or 1.0
    while excess(hi) > 0:
        hi *= 2.0
    return float(brentq(excess, 0.0, hi))


def _combine(names, ages, own, effects, common) -> JointAge:
    """``effects``: age change of each sample for +1 sigma of each shared input,
    ``(samples, inputs)``."""
    if np.any(own <= 0):
        raise ValueError("every age needs an error of its own (is De given with its uncertainty?)")
    w0 = 1.0 / own**2
    mean0 = np.sum(w0 * ages) / w0.sum()
    chi = float(np.sum(w0 * (ages - mean0) ** 2))
    p = float(chi2.sf(chi, ages.size - 1))
    extra = _extra_scatter(ages, own) if p < 0.05 else 0.0
    w = 1.0 / (own**2 + extra**2)
    w = w / w.sum()
    age = float(np.sum(w * ages))
    s_own = float(np.sqrt(np.sum(w**2 * (own**2 + extra**2))))
    s_common = float(np.sqrt(np.sum((w @ effects) ** 2))) if effects.size else 0.0
    shared = np.sqrt(np.sum(effects**2, axis=1)) if effects.size else np.zeros(ages.size)
    return JointAge(age, math.hypot(s_own, s_common), s_own, s_common, list(names), ages, own, shared, w, chi, p,
                    extra, list(common))


def joint_age(samples: Sequence | Mapping[str, object], *, common: Collection[str] | None = None,
              dose_calibration: float = 0.0, model: str | Sequence[str] = "US", names: Sequence[str] | None = None) -> JointAge:
    """Joint age of samples of the same event.

    samples : :class:`~eprdating.ToothSample`, :class:`~eprdating.USESRSample`
              or :class:`~eprdating.ClaySample` objects, or ``{name: sample}``.
    common  : keys of the inputs shared by all the samples (see
              :data:`eprdating.budget.LABELS`; a prefix such as ``"sed_"`` takes
              all that start with it); by default those of the environment that
              are identical in every sample.
    dose_calibration : relative error of the irradiation source used for all the
              samples (e.g. 0.03), when the errors of De do not include it.
    model   : "US", "AU", "US-AU" or "CSUS", for US-ESR samples; or one for each
              sample.
    """
    if isinstance(samples, Mapping):
        names, samples = list(samples), list(samples.values())
    samples = list(samples)
    if len(samples) < 2:
        raise ValueError("a joint age needs at least two samples")
    names = list(names) if names is not None else [f"sample {i + 1}" for i in range(len(samples))]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        models = [model] * len(samples) if isinstance(model, str) else list(model)
        if len(models) != len(samples):
            raise ValueError("model: give one name, or one for each sample")
        budgets = [error_budget(s, model=m) for s, m in zip(samples, models)]
    rows = [{r.key: r for r in b.rows} for b in budgets]
    keys = list(dict.fromkeys(k for r in rows for k in r))
    if common is None:
        shared = [k for k in keys if k.startswith(_SHAREABLE) and all(k in r for r in rows)
                  and len({(r[k].value, r[k].sigma) for r in rows}) == 1]
    else:
        picked = tuple(common)
        shared = [k for k in keys if any(k == c or (c.endswith("_") and k.startswith(c)) for c in picked)]
        unknown = [c for c in picked if not any(k == c or (c.endswith("_") and k.startswith(c)) for k in keys)]
        if unknown:
            raise ValueError(f"no input with an uncertainty is called {', '.join(unknown)}; available: "
                             + ", ".join(keys))
    ages = np.array([b.age for b in budgets])
    effects = np.array([[r[k].effect if k in r else 0.0 for k in shared] for r in rows]).reshape(len(rows), len(shared))
    own = np.array([math.sqrt(sum(x.effect**2 for k, x in r.items() if k not in shared)) for r in rows])
    if dose_calibration > 0:  # an error of the source scales De; the age follows with its own slope
        slope = np.array([r["De"].effect / r["De"].sigma * r["De"].value for r in rows])
        effects = np.column_stack([effects, slope * dose_calibration])
        shared = [*shared, "dose_calibration"]
    j = _combine(names, ages, own, effects, shared)
    j.unit = "Ma" if all(b.unit == "Ma" for b in budgets) else "ka"
    return j


def combine_ages(ages: Sequence[ValueLike] | Mapping[str, ValueLike], common_error: float = 0.0) -> JointAge:
    """Joint age from ages already calculated, e.g. published ones.

    ages : ``(age, error)`` pairs in ka (or ``{name: (age, error)}``), each error
           without the part shared with the others.
    common_error : relative error shared by all the ages (0.05 for 5 %).
    """
    names = list(ages) if isinstance(ages, Mapping) else [f"age {i + 1}" for i in range(len(ages))]
    q = [as_value(x) for x in (ages.values() if isinstance(ages, Mapping) else ages)]
    if len(q) < 2:
        raise ValueError("a joint age needs at least two ages")
    a = np.array([x.value for x in q])
    effects = (a * common_error)[:, None] if common_error > 0 else np.zeros((a.size, 0))
    return _combine(names, a, np.array([x.sigma for x in q]), effects, ["common_error"] if common_error > 0 else [])


__all__ = ["JointAge", "combine_ages", "joint_age"]
