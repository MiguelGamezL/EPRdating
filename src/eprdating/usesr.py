"""Combined U-series / ESR (US-ESR) dating of teeth.

Grün, Schwarcz & Chadam (1988): the uptake parameter ``p`` of each dental
tissue is not assumed (EU, LU) but solved together with the age from the
tissue's measured U-series activity ratios.

Model
-----
Uranium accumulates as ``U(t) = U_m (t/T)^(p+1)`` (:class:`~eprdating.uptake.USModel`).
Every parcel of uranium arrives with the same 234U/238U ratio ``r_in`` (that of
the groundwater) and without 230Th. A parcel that has spent a time ``τ`` in the
tissue shows today

    234U/238U = 1 + (r_in - 1) e^{-λ234 τ}
    230Th/238U = 1 - e^{-λ230 τ} + (r_in - 1) λ230/(λ230 - λ234) (e^{-λ234 τ} - e^{-λ230 τ})

and the tissue ratios are averages over parcels weighted by ``dU``. For given
``T`` and ``p`` the measured 234U/238U fixes ``r_in`` (linear relation), and
the measured 230Th/234U then fixes ``p``. The age is the ``T`` at which the
ESR dose equation is also satisfied, with each tissue's ``p(T)`` and
``r_in(T)``.

The U-series data alone set a lower bound on the age: the closed-system
(early uptake) U-series age. When the ESR dose is already exceeded at that
bound there is no US-ESR solution (typically uranium leaching); this is
reported, not forced.

Uranium that left the tissue
----------------------------
The AU model (Shao et al. 2012) replaces ``p`` by ``n``, the acceleration of an
uptake whose rate changes linearly with time (:class:`~eprdating.uptake.AUModel`).
A rate that becomes negative is uranium leaving the tissue without its 230Th, so
the age can be below the closed-system U-series age. ``model="AU"`` uses it in every tissue with
U-series data; ``model="US-AU"`` only in those that no ``p`` can explain, as in
the published ages that mix both parameters.
"""

from __future__ import annotations

import math
import warnings
from dataclasses import dataclass

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar

from ._types import ValueLike, as_value
from .age import AgeResult, ToothSample, age_result, solve_age
from .series import LAMBDA, activity_ratio_Th230_U238
from .uptake import AUModel, DelayedUptake, USModel

P_MAX = 1000.0


def _expect(f, T: float, p: float) -> float:
    """Average of ``f(τ)`` over the uranium parcels of a tissue of age T."""
    if p == -1.0:
        return f(T)
    val, _ = quad(lambda x: f(T * (1.0 - x)), 0.0, 1.0, weight="alg", wvar=(p, 0.0), limit=200)
    return (p + 1.0) * val


def incoming_ratio(T: float, p: float, u234_u238: float) -> float:
    """234U/238U of the incoming uranium that reproduces the measured ratio."""
    m = _expect(lambda tau: math.exp(-LAMBDA["U234"] * tau), T, p)
    return 1.0 + (u234_u238 - 1.0) / m


def predicted_ratios(T: float, p: float, r_in: float) -> tuple[float, float]:
    """Present-day (234U/238U, 230Th/234U) of a tissue for age T, uptake p and
    incoming ratio r_in."""
    l4 = LAMBDA["U234"]
    r48 = 1.0 + (r_in - 1.0) * _expect(lambda tau: math.exp(-l4 * tau), T, p)
    r08 = _expect(lambda tau: activity_ratio_Th230_U238(tau, r_in), T, p)
    return r48, r08 / r48


def th230_u234(T: float, p: float, u234_u238: float) -> float:
    """230Th/234U predicted for a tissue with the measured 234U/238U."""
    return predicted_ratios(T, p, incoming_ratio(T, p, u234_u238))[1]


def closed_system_age(th230_u234_meas: float, u234_u238: float, t_max: float = 5000.0) -> float:
    """Closed-system (early uptake) U-series age in ka; ``inf`` if beyond range."""
    return _age_of_ratio(th230_u234_meas, u234_u238, -1.0, t_max)


def _age_of_ratio(th230_u234_meas: float, u234_u238: float, p: float, t_max: float = 5000.0) -> float:
    """Age at which an uptake ``p`` gives the measured 230Th/234U; ``inf`` if beyond range."""
    if th230_u234_meas <= 0:
        return 0.0
    f = lambda T: th230_u234(T, p, u234_u238) - th230_u234_meas
    if f(t_max) < 0:
        return math.inf
    return brentq(f, 1e-6, t_max, xtol=1e-9)


def solve_p(T: float, th230_u234_meas: float, u234_u238: float) -> float | None:
    """Uptake parameter p of a tissue for age T, or None if T is younger than
    the tissue's closed-system U-series age (no p >= -1 fits)."""
    g = lambda p: th230_u234(T, p, u234_u238) - th230_u234_meas
    g_eu = g(-1.0)
    if g_eu < 0:
        return None
    if abs(g_eu) < 1e-12:
        return -1.0
    if g(P_MAX) > 0:
        return P_MAX
    return brentq(g, -1.0, P_MAX, xtol=1e-10)


def _au_ratio(T: float, n: float, u234_u238: float) -> tuple[float, float]:
    """(230Th/234U, 234U/238U of the incoming uranium) of a tissue with the
    measured 234U/238U, for the AU model."""
    l4, l0 = LAMBDA["U234"], LAMBDA["Th230"]
    au = AUModel(n)
    m4, m0 = au.mean_decay(l4, T), au.mean_decay(l0, T)
    if m4 <= 0:  # more 234U in excess would have left than came in
        return math.inf, math.inf
    r_in = 1.0 + (u234_u238 - 1.0) / m4
    r08 = 1.0 - m0 + (r_in - 1.0) * l0 / (l0 - l4) * (m4 - m0)
    return r08 / u234_u238, r_in


def solve_n(T: float, th230_u234_meas: float, u234_u238: float) -> float | None:
    """Parameter n (1/ka) of the AU model for a tissue of age T, or None if no
    n reproduces the ratios: an uptake later than U ~ t², or more 230Th than
    leaching can leave with a positive 234U/238U in the incoming uranium."""
    g = lambda x: _au_ratio(T, x / T, u234_u238)[0] - th230_u234_meas  # x = n T, falls as n grows
    if th230_u234_meas <= 0:
        return None
    if g(0.0) >= 0:
        hi = 1.0
        while g(hi) > 0:
            hi *= 4.0
            if hi > 1e6:
                return None
        return brentq(g, 0.0, hi, xtol=1e-12) / T
    # n where the incoming 234U/238U would be infinite (or, if the measured one is below 1, zero)
    l4, c = LAMBDA["U234"], max(1.0 - u234_u238, 0.0)
    e = -math.expm1(-l4 * T) / l4
    end = -2.0 if u234_u238 == 1.0 else (c * T - e) / ((T - e) / (l4 * T) - c * T / 2.0)
    if not -2.0 <= end < 0.0:
        return None
    if u234_u238 < 1.0:  # the ratio has a maximum before that end
        low = minimize_scalar(lambda x: -g(x), bounds=(end * (1 - 1e-9), 0.0), method="bounded",
                              options={"xatol": 1e-9}).x
        if g(low) < 0:
            return None
    else:  # it grows without limit towards the end
        gap = 0.1
        while g(low := end * (1 - gap)) < 0:
            gap /= 4.0
            if gap < 1e-12:
                return None
    return brentq(g, low, 0.0, xtol=1e-13) / T


@dataclass
class UseriesData:
    """Measured U-series activity ratios of one dental tissue."""

    th230_u234: ValueLike
    u234_u238: ValueLike


@dataclass
class USESRResult:
    """Age of a :class:`USESRSample` and the uptake of each tissue.

    ``p_*`` is the uptake parameter of the tissues that follow the US model and
    ``n_au`` that of those that follow the AU model; ``r_in_*`` the 234U/238U of
    the uranium that entered. Without a solution ``status`` is
    ``"no_solution"``, the age is ``None`` and :meth:`summary` says why.
    ``detail`` holds the dose rates.
    """

    age: float | None  # ka
    p_enamel: float | None
    p_dentine: float | None
    r_in_enamel: float | None
    r_in_dentine: float | None
    min_age: float  # closed-system U-series bound, ka
    status: str  # "ok" or "no_solution"
    detail: AgeResult | None = None
    p_cementum: float | None = None
    model: str = "US"
    uptake_ka: dict[str, float] | None = None  # CSUS: closed-system U-series age of each tissue
    n_au: dict[str, float] | None = None  # parameter n (1/ka) of the tissues with the AU model

    def summary(self) -> str:
        if self.status != "ok" and self.model == "CSUS":
            return (f"No CSUS-ESR solution: the ESR dose is reached before the closed-system "
                    f"U-series age ({self.min_age:.4g} ka); the ESR age would be younger than the "
                    f"U uptake.")
        if self.model == "CSUS" and self.status == "ok":
            tis = ", ".join(f"{k} {v:.4g} ka" for k, v in (self.uptake_ka or {}).items())
            return f"CSUS-ESR age = {self.age:.4g} ka   (U taken up at the closed-system U-series ages: {tis})"
        if self.model in ("AU", "US-AU"):
            return self._summary_au()
        if self.status != "ok" and not math.isfinite(self.min_age):
            return ("No US-ESR solution: the 230Th/234U of a tissue is higher than uptake alone can give, so that it "
                    "has lost uranium (model=\"US-AU\" allows it).")
        if self.status != "ok":
            return (f"No US-ESR solution: the ESR dose is reached before the closed-system "
                    f"U-series age ({self.min_age:.4g} ka); uranium leaching is likely (model=\"US-AU\" "
                    f"allows it), or the sample sits at the bound (check USESRSample.age_mc for the "
                    f"fraction of draws that solve).")
        fmt = lambda x: "—" if x is None else f"{x:.3g}"
        return (f"US-ESR age = {self.age:.4g} ka   p(enamel) = {fmt(self.p_enamel)}, "
                f"p(dentine) = {fmt(self.p_dentine)}, p(cementum) = {fmt(self.p_cementum)}   "
                f"(U-series lower bound {self.min_age:.4g} ka)")

    def reason(self) -> str:
        """Why there is no age, in the language of :func:`~eprdating.set_language`
        (interface, reports and tables of samples); empty if there is one."""
        from .i18n import tr

        if self.status == "ok":
            return ""
        if self.model in ("AU", "US-AU"):
            return tr("There is no age with the values given: no uptake or loss of uranium that changes linearly "
                      "with time reproduces the U-series ratios and the dose together.")
        if not math.isfinite(self.min_age):
            return tr("There is no age with the values given: the ²³⁰Th/²³⁴U of a tissue is higher than uptake alone "
                      "can give. It has lost uranium; the US-AU model allows for it.")
        return tr("There is no age with the values given: the dose is reached before the U-series age, {t} ka, "
                  "the least that the tooth can have. It may have lost uranium; the US-AU model allows for it.",
                  t=f"{self.min_age:.4g}")

    def _summary_au(self) -> str:
        if self.status != "ok":
            return (f"No {self.model}-ESR solution: no uptake and loss of uranium that change linearly with time "
                    f"reproduce the U-series ratios and De together. There may be one within the errors of the "
                    f"ratios: USESRSample.age_mc gives the age and the fraction of draws that solve.")
        parts = []
        for tissue, p in (("enamel", self.p_enamel), ("dentine", self.p_dentine), ("cementum", self.p_cementum)):
            if tissue in (self.n_au or {}):
                n = self.n_au[tissue]
                left = f", U leaving since {-1 / n:.3g} ka after burial" if n * self.age < -1 else ""
                parts.append(f"n({tissue}) = {n:.3g} /ka{left}")
            elif p is not None:
                parts.append(f"p({tissue}) = {p:.3g}")
        return f"{self.model}-ESR age = {self.age:.4g} ka   " + "; ".join(parts)


@dataclass
class USESRMC:
    """Monte Carlo result of a US-ESR age.

    Draws without a US-ESR solution (ESR dose exceeded before the U-series
    bound, or numerical failure) are counted in ``n_failed`` and excluded from
    the statistics. When the solved fraction is below ``marginal_below`` the
    result is flagged ``marginal``: the age is conditional on the draws that
    admit a solution and should be read with care (often a sample close to
    the closed-system U-series bound, or affected by uranium leaching).
    """

    ages: np.ndarray
    p_enamel: np.ndarray
    p_dentine: np.ndarray
    nominal: USESRResult
    p_cementum: np.ndarray | None = None
    n_failed: int = 0
    n_au: dict[str, np.ndarray] | None = None  # n (1/ka) of each tissue; nan in the draws where p was used
    marginal_below: float = 0.8

    @property
    def n(self) -> int:
        return int(self.ages.size) + self.n_failed

    @property
    def solved_fraction(self) -> float:
        """Fraction of draws with a US-ESR solution."""
        return self.ages.size / self.n if self.n else 0.0

    @property
    def marginal(self) -> bool:
        return self.solved_fraction < self.marginal_below

    @property
    def mean(self) -> float:
        return float(np.mean(self.ages)) if self.ages.size else math.nan

    @property
    def std(self) -> float:
        return float(np.std(self.ages, ddof=1)) if self.ages.size > 1 else math.nan

    @property
    def interval68(self) -> tuple[float, float]:
        if not self.ages.size:
            return (math.nan, math.nan)
        lo, hi = np.quantile(self.ages, [0.16, 0.84])
        return float(lo), float(hi)

    def summary(self) -> str:
        frac = f"solution in {self.solved_fraction:.0%} of {self.n} draws"
        if not self.ages.size:
            if self.nominal.model in ("AU", "US-AU"):
                return f"{self.nominal.model}-ESR MC: no draw has a solution ({frac})."
            return (f"{self.nominal.model}-ESR MC: no draw has a solution ({frac}); the ESR dose is reached "
                    f"before the closed-system U-series age (~{self.nominal.min_age:.4g} ka).")
        lo, hi = self.interval68
        text = f"{self.nominal.model}-ESR MC: {self.mean:.4g} ± {self.std:.2g} ka (68 %: {lo:.4g}–{hi:.4g}; {frac})"
        if self.marginal:
            text += (f"\n  WARNING marginal: only {self.solved_fraction:.0%} of the draws have a "
                     f"solution; the age is conditional on those draws.")
            if self.nominal.status != "ok" and self.nominal.model in ("US", "CSUS"):
                text += (f" The nominal inputs have none (dose reached before the U-series "
                         f"bound, {self.nominal.min_age:.4g} ka).")
            elif self.nominal.status != "ok":
                text += " The nominal inputs have none."
        return text


@dataclass
class USESRSample:
    """A tooth for US-ESR dating.

    ``tooth`` carries everything except the uptake history (its uptake models
    and 234U/238U fields are ignored for tissues with U-series data).
    """

    tooth: ToothSample
    enamel: UseriesData | None = None
    dentine: UseriesData | None = None
    cementum: UseriesData | None = None

    _tissues = ("enamel", "dentine", "cementum")

    # ---- inputs --------------------------------------------------------------
    def _has(self, tissue: str, v: dict) -> bool:
        return getattr(self, tissue) is not None and v[f"{tissue}_U"] > 0

    def _nominal(self) -> dict:
        v = self.tooth._nominal()
        for t in self._tissues:
            d = getattr(self, t)
            if d is not None:
                v[f"us_{t}_th"] = as_value(d.th230_u234).value
                v[f"us_{t}_r"] = as_value(d.u234_u238).value
        return v

    def _sample(self, rng: np.random.Generator, n: int) -> dict:
        s = self.tooth._sample(rng, n)
        for t in self._tissues:
            d = getattr(self, t)
            if d is not None:
                s[f"us_{t}_th"] = np.clip(as_value(d.th230_u234).sample(rng, n), 0.0, None)
                s[f"us_{t}_r"] = np.clip(as_value(d.u234_u238).sample(rng, n), 0.0, None)
        return s

    # ---- solver --------------------------------------------------------------
    def _state(self, T: float, v: dict, au: tuple[str, ...] = ()):
        """Uptake models and incoming ratios of the tissues at age T; those in
        ``au`` with the AU model."""
        ups, rins = {}, {}
        for t in self._tissues:
            if self._has(t, v) and t in au:
                n = solve_n(T, v[f"us_{t}_th"], v[f"us_{t}_r"])
                if n is None:
                    return None
                ups[t] = AUModel(n)
                rins[t] = _au_ratio(T, n, v[f"us_{t}_r"])[1]
            elif self._has(t, v):
                p = solve_p(T, v[f"us_{t}_th"], v[f"us_{t}_r"])
                if p is None:
                    return None
                ups[t] = USModel(p)
                rins[t] = incoming_ratio(T, p, v[f"us_{t}_r"])
            else:
                ups[t] = getattr(self.tooth, f"uptake_{t}")
                rins[t] = None
        return ups, rins

    def _dose(self, T: float, v: dict, au: tuple[str, ...] = ()) -> float:
        st = self._state(T, v, au)
        if st is None:
            raise ValueError("age below the closed-system U-series age")
        ups, rins = st
        vv = dict(v)
        for t in self._tissues:
            if rins[t] is not None:
                vv[f"u234_u238_{t}"] = rins[t]
        comps = self._components(vv, ups)
        return sum(c.accumulated(T) for c in comps)

    def _components(self, v: dict, ups: dict):
        tooth = self.tooth
        saved = tooth.u234_u238_is
        tooth.u234_u238_is = "initial"
        try:
            return tooth.components(v, uptake_enamel=ups["enamel"], uptake_dentine=ups["dentine"],
                                    uptake_cementum=ups["cementum"])
        finally:
            tooth.u234_u238_is = saved

    def _solve_csus(self, v: dict) -> USESRResult:
        """CSUS-ESR (Grün 2000): each tissue took up all its U at once, at its
        closed-system U-series age."""
        t_cs, ups, vv = {}, {}, dict(v)
        for t in self._tissues:
            if self._has(t, v):
                tc = closed_system_age(v[f"us_{t}_th"], v[f"us_{t}_r"])
                if not math.isfinite(tc):
                    return USESRResult(None, None, None, None, None, tc, "no_solution", model="CSUS")
                t_cs[t] = tc
                ups[t] = DelayedUptake(tc)
                vv[f"u234_u238_{t}"] = incoming_ratio(tc, -1.0, v[f"us_{t}_r"])
            else:
                ups[t] = getattr(self.tooth, f"uptake_{t}")
        t_min = max(max(t_cs.values(), default=0.0), 1e-6)
        comps = self._components(vv, ups)
        dose = lambda T: sum(c.accumulated(T) for c in comps)
        De = v["De"]
        d_min = dose(t_min)
        if d_min > De * (1 + 1e-6):
            return USESRResult(None, None, None, None, None, t_min, "no_solution", model="CSUS", uptake_ka=t_cs)
        if d_min >= De:
            T = t_min
        else:
            hi = max(2 * t_min, 1.0)
            while dose(hi) < De:
                hi *= 2
                if hi > 1e5:
                    raise RuntimeError("no age below 100 Ma reproduces De")
            T = brentq(lambda x: dose(x) - De, t_min, hi, xtol=1e-8, rtol=1e-10)
        rin = {t: vv.get(f"u234_u238_{t}") if t in t_cs else None for t in self._tissues}
        return USESRResult(T, None, None, rin["enamel"], rin["dentine"], t_min, "ok", solve_age(De, comps),
                           None, model="CSUS", uptake_ka=t_cs)

    def _solve_au(self, v: dict, mixed: bool) -> USESRResult:
        """AU-ESR in every tissue, or (``mixed``) only in the fewest tissues
        that allow a solution, starting with the highest closed-system age."""
        model = "US-AU" if mixed else "AU"
        tissues = [t for t in self._tissues if self._has(t, v)]
        closed = {t: closed_system_age(v[f"us_{t}_th"], v[f"us_{t}_r"]) for t in tissues}
        if mixed:
            r = self._solve(v, "US")
            if r.status == "ok":
                r.model, r.n_au = model, {}
                return r
            order = sorted(tissues, key=closed.get, reverse=True)
            steps = [(closed[order[i + 1]] if i + 1 < len(order) else 0.0, tuple(order[:i + 1]))
                     for i in range(len(order))]
        else:
            steps = [(0.0, tuple(tissues))]
        lowest = max((x for x in closed.values() if math.isfinite(x)), default=0.0)
        for low, au in steps:
            T = self._au_age(v, au, low) if math.isfinite(low) else None
            if T is not None:
                return self._result(T, v, au, lowest, model)
        return USESRResult(None, None, None, None, None, lowest, "no_solution", model=model)

    def _au_age(self, v: dict, au: tuple[str, ...], low: float) -> float | None:
        """Age above ``low`` whose dose is De. The dose grows with the age up to
        one at which no n fits the ratios."""
        De = v["De"]

        def excess(T: float) -> float | None:  # None: too old for the ratios
            try:
                return self._dose(T, v, au) - De
            except ValueError:
                return None

        young = max(low * (1 + 1e-9), 1e-3)
        e = excess(young)
        if e is None or e >= 0:  # the dose of the uranium that the ratios ask for is already above De
            return None
        old = max(2.0 * low, 1.0)
        while (e := excess(old)) is not None and e < 0:
            young, old = old, 2.0 * old
            if old > 1e5:
                return None
        while e is None:
            if old - young < 1e-9 * old:
                return None
            middle = (young + old) / 2.0
            e = excess(middle)
            if e is not None and e < 0:
                young, e = middle, None
            else:
                old = middle
        return brentq(excess, young, old, xtol=1e-8, rtol=1e-10)

    def _solve(self, v: dict, model: str = "US") -> USESRResult:
        model = model.upper()
        if model == "CSUS":
            return self._solve_csus(v)
        if model in ("AU", "US-AU"):
            return self._solve_au(v, mixed=model == "US-AU")
        if model != "US":
            raise ValueError("model must be 'US', 'AU', 'US-AU' or 'CSUS'")
        bounds = [closed_system_age(v[f"us_{t}_th"], v[f"us_{t}_r"]) for t in self._tissues if self._has(t, v)]
        t_min = max(bounds) if bounds else 1e-6
        if not math.isfinite(t_min):
            return USESRResult(None, None, None, None, None, t_min, "no_solution")
        t_min = max(t_min * (1 + 1e-9), 1e-6)
        De = v["De"]
        d_min = self._dose(t_min, v)
        if d_min > De * (1 + 1e-6):
            return USESRResult(None, None, None, None, None, t_min, "no_solution")
        if d_min >= De:  # solution at the bound: early uptake in the limiting tissue
            T = t_min
        else:
            hi = max(2 * t_min, 1.0)
            while self._dose(hi, v) < De:
                hi *= 2
                if hi > 1e5:
                    raise RuntimeError("no age below 100 Ma reproduces De")
            T = brentq(lambda x: self._dose(x, v) - De, t_min, hi, xtol=1e-8, rtol=1e-10)
        return self._result(T, v, (), t_min, "US")

    def _result(self, T: float, v: dict, au: tuple[str, ...], t_min: float, model: str) -> USESRResult:
        ups, rins = self._state(T, v, au)
        vv = dict(v)
        for t in self._tissues:
            if rins[t] is not None:
                vv[f"u234_u238_{t}"] = rins[t]
        comps = self._components(vv, ups)
        # n is that of this age: with another age the same n may leave no uranium
        detail = solve_age(v["De"], comps) if not au else age_result(T, v["De"], comps)
        p = {t: ups[t].p for t in self._tissues if self._has(t, v) and t not in au}
        n = {t: ups[t].n for t in self._tissues if self._has(t, v) and t in au}
        return USESRResult(T, p.get("enamel"), p.get("dentine"), rins["enamel"], rins["dentine"], t_min, "ok", detail,
                           p.get("cementum"), model=model, n_au=n if model != "US" else None)

    def _sigmas(self) -> dict[str, float]:
        s = self.tooth._sigmas()
        for t in self._tissues:
            d = getattr(self, t)
            if d is not None:
                s[f"us_{t}_th"] = as_value(d.th230_u234).sigma
                s[f"us_{t}_r"] = as_value(d.u234_u238).sigma
        return s

    def error_budget(self, model: str = "US"):
        """Share of every input in the uncertainty of the age
        (:func:`eprdating.budget.error_budget`)."""
        from .budget import error_budget

        return error_budget(self, model=model)

    def age(self, model: str = "US") -> USESRResult:
        """Nominal age. ``model="US"``: US-ESR (uptake parameter p of each
        tissue solved with the age, Grün et al. 1988). ``model="AU"``: AU-ESR
        (Shao et al. 2012), for tissues that lost uranium; ``model="US-AU"``
        uses it only where no p fits. ``model="CSUS"``: CSUS-ESR (Grün 2000), U taken up at once at each tissue's
        closed-system U-series age; comparing both shows how much the age
        depends on the uptake model."""
        self.tooth._need_De()
        return self._solve(self._nominal(), model)

    def age_mc(self, n: int = 1000, seed: int | None = None, marginal_below: float = 0.8,
               model: str = "US") -> USESRMC:
        """Monte Carlo over all inputs, U-series ratios included.

        Always runs, even when the nominal inputs have no solution; the result
        reports the fraction of draws that solve and is flagged ``marginal``
        when that fraction is below ``marginal_below``.
        """
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            nominal = self.age(model)
        rng = np.random.default_rng(seed)
        s = self._sample(rng, n)
        ages, pe, pd, pc = [], [], [], []
        n_au: dict[str, list[float]] = {t: [] for t in self._tissues if self._has(t, self._nominal())}
        failed = 0
        for i in range(n):
            v = {k: float(a[i]) for k, a in s.items()}
            try:
                r = self._solve(v, model) if v["De"] > 0 else None
            except (RuntimeError, ValueError):
                r = None
            if r is None or r.status != "ok":
                failed += 1
                continue
            ages.append(r.age)
            pe.append(np.nan if r.p_enamel is None else r.p_enamel)
            pd.append(np.nan if r.p_dentine is None else r.p_dentine)
            pc.append(np.nan if r.p_cementum is None else r.p_cementum)
            for t, x in n_au.items():
                x.append((r.n_au or {}).get(t, np.nan))
        return USESRMC(np.array(ages), np.array(pe), np.array(pd), nominal,
                       p_cementum=np.array(pc), n_failed=failed, marginal_below=marginal_below,
                       n_au={t: np.array(x) for t, x in n_au.items()} if nominal.model in ("AU", "US-AU") else None)


__all__ = [
    "USESRMC",
    "USESRResult",
    "USESRSample",
    "UseriesData",
    "closed_system_age",
    "incoming_ratio",
    "predicted_ratios",
    "solve_n",
    "solve_p",
    "th230_u234",
]

