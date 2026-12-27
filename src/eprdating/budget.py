"""Error budget: how much each input contributes to the uncertainty of an age.

Every input with an uncertainty is moved by ±1σ, one at a time, and the age
is solved again. Half the difference is the age error that input alone
causes, and the errors add in quadrature. The share of an input is its part
of the sum of squares: it says what is worth measuring better.

    budget = tooth.error_budget()
    print(budget.summary())
    budget.if_halved("dentine_U")     # age error if that uncertainty were halved

This is the first-order propagation. It agrees with the Monte Carlo error
when the age responds almost linearly to each input; :meth:`ToothSample.age_mc`
remains the error to report. Two things are not in the budget: inputs given
without an uncertainty (listed in ``without_sigma``) and the uptake model,
which is a choice, not a measurement (``uptake_range`` gives the EU and LU
ages; for clays, those with a mean uranium of half and twice today's).
"""

from __future__ import annotations

import math
import warnings
from collections.abc import Callable
from dataclasses import dataclass, field, replace

from ._types import format_value
from .history import History
from .i18n import language, tr
from .uptake import USModel

#: input key -> (label, unit)
LABELS = {
    "De": ("Equivalent dose", "Gy"),
    "enamel_U": ("Enamel U", "µg/g"),
    "dentine_U": ("Dentine U", "µg/g"),
    "cementum_U": ("Cementum U", "µg/g"),
    "k_alpha": ("Alpha efficiency k", ""),
    "enamel_water": ("Enamel water", ""),
    "dentine_water": ("Dentine water", ""),
    "cementum_water": ("Cementum water", ""),
    "u234_u238_enamel": ("²³⁴U/²³⁸U enamel", ""),
    "u234_u238_dentine": ("²³⁴U/²³⁸U dentine", ""),
    "u234_u238_cementum": ("²³⁴U/²³⁸U cementum", ""),
    "radon_loss_enamel": ("Radon loss enamel", ""),
    "radon_loss_dentine": ("Radon loss dentine", ""),
    "radon_loss_cementum": ("Radon loss cementum", ""),
    "sed_U": ("Sediment U", "µg/g"),
    "sed_Th": ("Sediment Th", "µg/g"),
    "sed_K": ("Sediment K", "%"),
    "sed_U_ra226": ("Sediment U from ²²⁶Ra", "µg/g"),
    "sed_water": ("Sediment water", ""),
    "gamma": ("Gamma dose rate", "Gy/ka"),
    "cosmic": ("Cosmic dose rate", "Gy/ka"),
    "beta_internal": ("Beta factor, enamel", ""),
    "beta_dentine": ("Beta factor, dentine", ""),
    "beta_external": ("Beta factor, sediment", ""),
    "geo_enamel_um": ("Enamel thickness", "µm"),
    "geo_dentine_um": ("Dentine thickness", "µm"),
    "geo_cementum_um": ("Cementum thickness", "µm"),
    "geo_strip_outer_um": ("Removed, outer side", "µm"),
    "geo_strip_inner_um": ("Removed, inner side", "µm"),
    "geo_enamel_density": ("Enamel density", "g/cm³"),
    "geo_dentine_density": ("Dentine density", "g/cm³"),
    "geo_cementum_density": ("Cementum density", "g/cm³"),
    "geo_sediment_density": ("Sediment density", "g/cm³"),
    "geo_radius_mm": ("Radius of the tooth", "mm"),
    "geo_dentine_mineral": ("Dentine mineral", ""),
    "geo_sediment_calcite": ("Calcite in the sediment", ""),
    "change": ("Date of a change", "ka"),
    "clay_quartz": ("Quartz fraction", ""),
    "clay_radius": ("Quartz grain radius", "µm"),
    "clay_fraction": ("Clay fraction", ""),
    "clay_U_in": ("U giving alphas to the clay", ""),
    "clay_Th_in": ("Th giving alphas to the clay", ""),
    "clay_radon": ("²²²Rn activity ratio", ""),
    "clay_thoron": ("²²⁰Rn activity ratio", ""),
    "dose_calibration": ("Calibration of the added doses", ""),
    "common_error": ("Common error", ""),
    "us_enamel_th": ("²³⁰Th/²³⁴U enamel", ""),
    "us_enamel_r": ("²³⁴U/²³⁸U enamel", ""),
    "us_dentine_th": ("²³⁰Th/²³⁴U dentine", ""),
    "us_dentine_r": ("²³⁴U/²³⁸U dentine", ""),
    "us_cementum_th": ("²³⁰Th/²³⁴U cementum", ""),
    "us_cementum_r": ("²³⁴U/²³⁸U cementum", ""),
}
#: tabulated or fixed quantities, not reported as "given without uncertainty"
_TABULATED = {"geo_enamel_density", "geo_dentine_density", "geo_cementum_density", "geo_sediment_density"}


#: inputs that cannot be above 1
_FRACTIONS = {"geo_dentine_mineral", "geo_sediment_calcite", "clay_quartz", "clay_fraction", "clay_U_in", "clay_Th_in"}


def label_of(key: str) -> tuple[str, str]:
    """Label and unit of an input key, in the current language
    (``sed_water#1`` is the second value of a history)."""
    base, _, seg = key.partition("#")
    name, unit = LABELS.get(base, (base, ""))
    if base == "change":
        return tr("Date of change {n}", n=int(seg) + 1), unit
    return (tr("{name}, value {n} of its history", name=tr(name), n=int(seg) + 1) if seg else tr(name)), unit


@dataclass(frozen=True)
class BudgetRow:
    """One input: its value ± sigma and the age error it causes (ka)."""

    key: str
    value: float
    sigma: float
    effect: float  # signed: change of the age for +1σ
    share: float  # part of the total variance, 0 to 1
    one_sided: bool = False  # only one of the two displaced ages has a solution

    @property
    def label(self) -> str:
        return label_of(self.key)[0]

    @property
    def unit(self) -> str:
        return label_of(self.key)[1]


@dataclass
class ErrorBudget:
    """Result of :func:`error_budget`; ``rows`` go from the largest share down."""

    age: float
    rows: list[BudgetRow]
    without_sigma: list[str] = field(default_factory=list)  # keys of inputs given as exact
    uptake_range: dict[str, float] | None = None  # EU and LU ages (ka); for clays, other mean U
    unit: str = "ka"  # unit for writing the ages: "ka", or "Ma" for clays

    @property
    def scale(self) -> float:
        """From ka to ``unit``."""
        return 1e-3 if self.unit == "Ma" else 1.0

    @property
    def sigma(self) -> float:
        """Age error from all the inputs, added in quadrature (ka)."""
        return math.sqrt(sum(r.effect**2 for r in self.rows))

    def row(self, key: str) -> BudgetRow:
        return next(r for r in self.rows if r.key == key)

    def if_halved(self, *keys: str) -> float:
        """Age error (ka) if the uncertainty of these inputs were halved."""
        cut = sum(0.75 * self.row(k).effect ** 2 for k in keys)
        return math.sqrt(max(self.sigma**2 - cut, 0.0))

    def summary(self) -> str:
        with language("en"):
            return self._summary()

    def _summary(self) -> str:
        u, k = self.unit, self.scale
        lines = [f"Error budget: {k * self.age:.4g} ± {k * self.sigma:.2g} {u} (first order)"]
        lines += [f"  {r.label:26s} {100 * r.share:5.1f} %   {k * r.effect:+8.3g} {u} for +1σ   "
                  f"({format_value(r.value, r.sigma)}{' ' + r.unit if r.unit else ''})"
                  + ("  one-sided" if r.one_sided else "") for r in self.rows if r.share >= 5e-4]
        if self.without_sigma:
            lines.append("  given without uncertainty: " + ", ".join(label_of(k)[0] for k in self.without_sigma))
        if self.uptake_range:
            lines.append("  uptake model (not in the budget): " + self.uptake_text())
        return "\n".join(lines)

    def uptake_text(self) -> str:
        """The ages of ``uptake_range``, written."""
        return "; ".join(f"{tr(k)}: {self.scale * a:.4g} {self.unit}" for k, a in (self.uptake_range or {}).items())

    def uptake_note(self) -> str:
        """What the ages of ``uptake_range`` mean, in the current language."""
        if self.uptake_range and "EU" not in self.uptake_range:
            return tr("If the uranium of the rock came or went, the age is another one, and that is not in the error: "
                      "{ages}.", ages=self.uptake_text())
        return tr("The uptake model is a choice, not part of the error: {ages}.", ages=self.uptake_text())


def _solver(sample, model: str) -> Callable[[dict], float]:
    """Age as a function of the input values."""
    from .age import ToothSample, solve_age
    from .clay import ClaySample

    if isinstance(sample, ClaySample):
        return lambda v: sample._solve(v).age
    if isinstance(sample, ToothSample):
        return lambda v: solve_age(v["De"], sample.components(v)).age

    def f(v: dict) -> float:
        r = sample._solve(v, model)
        return math.nan if r.status != "ok" else r.age
    return f


def _displaced(v: dict, key: str, x: float) -> dict:
    """``v`` with one input changed, inside its physical limits."""
    x = max(x, 0.0)
    if key.startswith("radon_loss") or key in _FRACTIONS:
        x = min(x, 1.0)
    out = {**v, key: x}
    base, _, seg = key.partition("#")
    if seg == "0":  # today's value of a history is also stored under its own name
        out[base] = x
    return out


def _uptake_range(sample) -> dict[str, float] | None:
    from .age import ToothSample
    from .clay import ClaySample

    if isinstance(sample, ClaySample):
        if isinstance(sample.sediment.U, History) or sample.uptake is not None:
            return None
        half, twice = sample.uranium_range((0.5, 2.0)).values()
        return {"mean uranium half of today's": half, "mean uranium twice today's": twice}
    if not isinstance(sample, ToothSample):
        return None
    v = sample._nominal()
    if not any(v[f"{t}_U"] > 0 for t in ("enamel", "dentine", "cementum")):
        return None
    out = {}
    for name, p in (("EU", -1.0), ("LU", 0.0)):
        m = USModel(p)
        out[name] = replace(sample, uptake_enamel=m, uptake_dentine=m, uptake_cementum=m).age().age
    return out


def error_budget(sample, *, model: str = "US") -> ErrorBudget:
    """Error budget of a :class:`~eprdating.ToothSample`, a
    :class:`~eprdating.ClaySample` or a :class:`~eprdating.USESRSample`
    (``model`` "US", "AU", "US-AU" or "CSUS")."""
    from .clay import ClaySample

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        f = _solver(sample, model)
        v, sig = sample._nominal(), sample._sigmas()
        if not math.isfinite(v["De"]):
            raise ValueError("give De to compute an error budget")
        age = f(v)
        if not math.isfinite(age):
            raise ValueError("the nominal inputs have no solution; see age_mc")

        def at(key: str, x: float) -> float:
            try:
                return f(_displaced(v, key, x))
            except (RuntimeError, ValueError):
                return math.nan

        effects = []
        for key, s in sig.items():
            if not s > 0:
                continue
            hi, lo = at(key, v[key] + s), at(key, v[key] - s)
            sides = [d for d in (hi - age, age - lo) if math.isfinite(d)]
            if not sides:
                continue
            effects.append((key, s, sum(sides) / len(sides), len(sides) == 1))
        up = _uptake_range(sample)
    total = sum(e**2 for _, _, e, _ in effects)
    rows = [BudgetRow(k, v[k], s, e, e**2 / total if total else 0.0, one) for k, s, e, one in effects]
    rows.sort(key=lambda r: -r.share)
    replaced = {f"u234_u238_{t}" for t in ("enamel", "dentine", "cementum") if f"us_{t}_th" in v}
    missing = [k for k, s in sig.items()
               if s == 0 and k not in _TABULATED | replaced and _matters(k, v)]
    return ErrorBudget(age, rows, missing, up, "Ma" if isinstance(sample, ClaySample) else "ka")


def _matters(key: str, v: dict) -> bool:
    """Whether an input without uncertainty is a measured quantity in use."""
    if v[key] == 0 or (key.startswith(("clay_U", "clay_Th", "clay_radon", "clay_thoron")) and v[key] == 1.0):
        return False
    if key == "k_alpha" and "clay_quartz" in v:  # 1 by definition when De is measured with He+ ions
        return v[key] != 1.0
    if key.startswith(("u234_u238_", "us_", "radon_loss_")):  # only with uranium in that tissue
        tissue = next(t for t in ("enamel", "dentine", "cementum") if t in key)
        return v[f"{tissue}_U"] > 0 and not (key.startswith("u234_u238_") and v[key] == 1.0)
    if key in ("dentine_water", "geo_dentine_um", "cementum_water", "geo_cementum_um", "enamel_water", "k_alpha"):
        tissue = "dentine" if "dentine" in key else "cementum" if "cementum" in key else "enamel"
        return v[f"{tissue}_U"] > 0
    return True


__all__ = ["LABELS", "BudgetRow", "ErrorBudget", "error_budget", "label_of"]
