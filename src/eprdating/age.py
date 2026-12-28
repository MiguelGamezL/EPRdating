"""Age calculation: solve ∫_0^T Ḋ(t) dt = De for the age T.

Generic layer
-------------
:class:`DoseRateComponent` is one contribution to the dose rate with its
present-day (equilibrium) value, an optional uptake model and an optional
U-series ingrowth function. :func:`solve_age` combines any list of them.

Tooth-enamel layer
------------------
:class:`ToothSample` assembles the usual components of ESR dating of
enamel (internal alpha and beta, beta from dentine and sediment, gamma,
cosmic) and provides a Monte Carlo age with :meth:`ToothSample.age_mc`.
"""

from __future__ import annotations

import math
import warnings
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import brentq

from ._types import ValueLike, as_value
from .alpha import escape_fractions, natural_u_k_ratio, segment_k_ratios, th232_k_ratio
from .beta import BetaGeometry
from .dose_rate import (
    DEFAULT_FACTORS,
    K_ENAMEL,
    RA226_SHARE_OF_TH230,
    ConversionFactors,
    Sediment,
    conversion_factors,
    matrix_dose_rates,
    u_series_split,
    water_correction,
)
from .history import Environment, History, integrate
from .onegroup import ToothLayers
from .series import USeries, load_partition
from .uptake import AUModel, USModel


@dataclass
class DoseRateComponent:
    """One contribution to the total dose rate (Gy/ka).

    rate   : present-day dose rate the source would deliver in secular
             equilibrium with its present U content.
    uptake : None for a constant source, else a :class:`USModel`.
    G      : time-integrated activity ratio of incorporated U
             (``tau -> ∫ D/D_eq``); None means secular equilibrium.
    profile: for a constant source whose rate changed in the past,
             ``(breaks, rates)``: piecewise-constant rates in ka before
             present (see :class:`eprdating.history.History`); ``rate`` is
             then today's.
    dose   : the accumulated dose as a function of time (Gy, ka), when none
             of the above describes it; ``rate`` is then only informative.
    """

    name: str
    rate: float
    uptake: USModel | None = None
    G: Callable[[float], float] | None = None
    profile: tuple[Sequence[float], Sequence[float]] | None = None
    dose: Callable[[float], float] | None = None

    def __post_init__(self) -> None:
        if self.profile is not None:
            if self.uptake is not None or self.G is not None:
                raise ValueError("a rate profile is only supported for a constant source")
            breaks, rates = self.profile
            if len(rates) != len(breaks) + 1:
                raise ValueError("a profile needs one rate more than breaks")

    def accumulated(self, T: float) -> float:
        """Dose (Gy) delivered by this component over ``T`` ka."""
        if self.dose is not None:
            return self.dose(T)
        if self.profile is not None:
            return integrate(*self.profile, T)
        if self.rate == 0:
            return 0.0
        if self.uptake is None:
            if self.G is None:
                return self.rate * T
            return self.rate * self.G(T)
        return self.rate * self.uptake.accumulated(T, self.G)


@dataclass
class AgeResult:
    """An age and the part of each component in the dose; :meth:`summary` writes it."""

    age: float  # ka
    De: float  # Gy
    components: dict[str, float]  # dose rates of today's contents in secular equilibrium, Gy/ka
    accumulated: dict[str, float]  # dose delivered by each component, Gy
    unit: str = "ka"  # unit for writing the age: "ka", or "Ma" for clays (the dose then in kGy)

    @property
    def mean_dose_rate(self) -> float:
        """Time-averaged dose rate De / T (Gy/ka)."""
        return self.De / self.age

    def summary(self) -> str:
        k = 1e-3 if self.unit == "Ma" else 1.0
        gy = "kGy" if k < 1 else "Gy"
        lines = [(f"Age = {self.age * k:.4g} {self.unit}   (De = {self.De * k:.4g} {gy}, "
                  f"<Ḋ> = {self.mean_dose_rate:.4g} Gy/ka)")]
        for k, dose in self.accumulated.items():
            if dose == 0:
                continue
            lines.append(f"  {k:16s} <Ḋ> = {dose / self.age:8.4f} Gy/ka   contributes {100 * dose / self.De:5.1f} % of De")
        return "\n".join(lines)


def solve_age(De: float, components: Sequence[DoseRateComponent], t_max: float = 1e5) -> AgeResult:
    """Find the age T (ka) such that the accumulated dose equals ``De`` (Gy)."""
    if De <= 0:
        raise ValueError("De must be positive")
    comps = list(components)

    def f(T: float) -> float:
        return sum(c.accumulated(T) for c in comps) - De

    # with a given n < 0 of the AU model no uranium is left at t = -2/n, and the dose
    # needed for today's content grows without limit towards it
    end = min((-2.0 / c.uptake.n for c in comps if c.rate > 0 and isinstance(c.uptake, AUModel) and c.uptake.n < 0),
              default=math.inf)
    lo, hi = 1e-9, min(1.0, end / 2)
    while (d := f(hi)) < 0:
        hi = 4.0 * hi if 4.0 * hi < end else (hi + end) / 2
        if hi > t_max or end - hi < 1e-9 * end:
            raise RuntimeError(f"no solution below {min(t_max, end):.6g} ka: dose rate too low for this De")
    if math.isnan(d):
        raise ValueError("one of the inputs is not a number (nan)")
    return age_result(brentq(f, lo, hi, xtol=1e-10, rtol=1e-10), De, comps)


def age_result(T: float, De: float, components: Sequence[DoseRateComponent]) -> AgeResult:
    """Result for an age ``T`` already found, with the share of each component."""
    return AgeResult(
        age=T,
        De=De,
        components={c.name: c.rate for c in components},
        accumulated={c.name: c.accumulated(T) for c in components},
    )


def age_from_dose_rate(De: ValueLike, dose_rate: ValueLike | Mapping[str, ValueLike], n: int = 5000,
                       seed: int | None = None) -> AgeMC:
    """Age from a De and a dose rate obtained elsewhere, constant in time.

    dose_rate : total dose rate to the enamel (Gy/ka), or its known parts by
                name, e.g. ``{"beta": (0.12, 0.01), "gamma": (0.55, 0.03),
                "cosmic": (0.21, 0.02)}``. The rates are taken as they are:
                already attenuated and corrected for water.

    The dose rate of a tooth with uranium in its tissues changes with time;
    use :class:`ToothSample` for that.
    """
    de = as_value(De)
    parts = dose_rate if isinstance(dose_rate, Mapping) else {"total": dose_rate}
    parts = {k: as_value(x) for k, x in parts.items()}
    total = sum(x.value for x in parts.values())
    if not total > 0:
        raise ValueError("the dose rate must be positive")
    nominal = solve_age(de.value, [DoseRateComponent(k, x.value) for k, x in parts.items()])
    rng = np.random.default_rng(seed)
    D = de.sample(rng, n)
    R = np.sum([np.clip(x.sample(rng, n), 0.0, None) for x in parts.values()], axis=0)
    ok = (D > 0) & (R > 0)
    return AgeMC(samples=D[ok] / R[ok], nominal=nominal, n_failed=int((~ok).sum()))


# --------------------------------------------------------------------------
# Tooth enamel
# --------------------------------------------------------------------------


@dataclass
class AgeMC:
    """Monte Carlo age distribution."""

    samples: np.ndarray
    nominal: AgeResult
    n_failed: int = 0

    @property
    def mean(self) -> float:
        return float(np.mean(self.samples))

    @property
    def std(self) -> float:
        return float(np.std(self.samples, ddof=1))

    def interval(self, level: float = 0.68) -> tuple:
        a = (1 - level) / 2
        return tuple(np.quantile(self.samples, [a, 1 - a]))

    def summary(self) -> str:
        u, k = self.nominal.unit, 1e-3 if self.nominal.unit == "Ma" else 1.0
        lo, hi = (k * x for x in self.interval(0.68))
        lo95, hi95 = (k * x for x in self.interval(0.95))
        return (
            f"Age (nominal) = {k * self.nominal.age:.4g} {u}\n"
            f"MC: mean = {k * self.mean:.4g} ± {k * self.std:.2g} {u} "
            f"(68 %: {lo:.4g}–{hi:.4g}; 95 %: {lo95:.4g}–{hi95:.4g}; n = {self.samples.size}"
            + (f", {self.n_failed} failed" if self.n_failed else "")
            + ")"
        )


@dataclass
class DoseMC:
    """Monte Carlo distribution of the dose accumulated in a given time."""

    samples: np.ndarray
    nominal: AgeResult

    @property
    def mean(self) -> float:
        return float(np.mean(self.samples))

    @property
    def std(self) -> float:
        return float(np.std(self.samples, ddof=1))

    def interval(self, level: float = 0.68) -> tuple:
        a = (1 - level) / 2
        return tuple(np.quantile(self.samples, [a, 1 - a]))

    def summary(self) -> str:
        u, k, g = self.nominal.unit, *((1e-3, "kGy") if self.nominal.unit == "Ma" else (1.0, "Gy"))
        lo, hi = (k * x for x in self.interval())
        return (f"Dose after {k * self.nominal.age:.4g} {u} (nominal) = {k * self.nominal.De:.4g} {g}\n"
                f"MC: mean = {k * self.mean:.4g} ± {k * self.std:.2g} {g} (68 %: {lo:.4g}–{hi:.4g}; "
                f"n = {self.samples.size})")


@dataclass
class ToothSample:
    """ESR dating of tooth enamel with the classical component model.

    U contents in ppm, doses in Gy, dose rates in Gy/ka and ages in ka.

    Parameters
    ----------
    De : equivalent dose of the enamel. ``None`` when only dose rates are
        wanted: :meth:`dose_at` and :meth:`dose_mc` work without it.
    enamel_U, dentine_U : present-day U in each tissue.
    sediment : U, Th, K and water content of the surrounding sediment. The
        water, the contents and the 226Ra may be a
        :class:`~eprdating.history.History` (wetter or drier periods, radon
        that escaped more or less); the sediment beta and gamma dose rates then
        follow it, and the present-day value is used elsewhere.
    beta : either fixed geometry factors (:class:`eprdating.beta.BetaGeometry`)
        or a layered geometry (:class:`eprdating.onegroup.ToothLayers`), in
        which case beta attenuation is computed with one-group theory for each
        emitter and U-series segment (as ROSY does). Uncertainties on the
        layer thicknesses, stripping and densities are sampled in
        :meth:`age_mc` together with the water contents.
    gamma : external gamma dose rate. If None, computed from ``sediment``
        as an infinite matrix (use in-situ measurements when available).
        A measured value is taken as today's; with a history of the sediment
        it is rescaled to the water and contents of each period. A
        :class:`~eprdating.history.History` is used as given.
    cosmic : cosmic dose rate (see :func:`eprdating.dose_rate.cosmic_dose_rate`),
        or a :class:`~eprdating.history.History` of it, e.g. from a burial
        depth history with :func:`eprdating.dose_rate.cosmic_history`.
    k_alpha : alpha efficiency of enamel. With ``alpha_efficiency="energy"``
        it is the value at ``alpha_eref`` MeV.
    alpha_efficiency : ``"constant"`` (default, as in DATA) or ``"energy"``
        (as in ROSY): k varies with alpha energy as R(E)/E, so each U-series
        segment gets its own efficiency (see :mod:`eprdating.alpha`).
    alpha_eref : reference alpha energy for ``k_alpha`` in MeV (ROSY: 5.3).
    alpha_escape : account for alpha particles crossing the enamel surfaces
        (needs a :class:`~eprdating.onegroup.ToothLayers` geometry; default
        False, as DATA). Alphas born within their range (14-42 µm) of a
        surface partly leave the enamel, and those of the dentine, the
        sediment (or cementum) partly enter it; both are averaged over the
        enamel left after stripping, emitter by emitter (see
        :func:`eprdating.alpha.escape_fractions`). The incoming alphas appear
        as the components "dentine alpha" and "sediment alpha" (or
        "cementum alpha"). With 20-40 µm stripped on each side the effect
        vanishes; without stripping it is about R/(8T) per surface (~1 % for
        300 µm of enamel).
    dentine_water : water content used for the dentine beta contribution.
    enamel_water : water content of the enamel (corrects the internal alpha
        and beta dose rates, Zimmerman coefficients).
    cementum_U, cementum_water, uptake_cementum, u234_u238_cementum,
    radon_loss_cementum : the same for a cementum layer on the outer side
        of the enamel (needs a :class:`~eprdating.onegroup.ToothLayers`
        geometry with ``cementum_um > 0``).
    uptake_enamel, uptake_dentine : uptake models (EU, LU, US with p).
    u234_u238_enamel, u234_u238_dentine : 234U/238U activity ratio of each
        tissue, measured today (``u234_u238_is="present"``, default) or of the
        incoming uranium (``"initial"``, used by :mod:`eprdating.usesr`).
    radon_loss_enamel, radon_loss_dentine : fraction of 222Rn escaping each
        tissue (0 to 1).
    ingrowth : model U-series daughter ingrowth after uptake (default). With
        ``False`` the tissues are taken in secular equilibrium (warns).
    partition : optional custom U-series segment table
        (see :mod:`eprdating.series`).
    factors : name of the conversion-factor set.
    sample_geometry : with a :class:`~eprdating.onegroup.ToothLayers`
        geometry, recompute the one-group factors for every Monte Carlo draw
        (default). With ``False`` they are kept at their nominal values.
    beta_by_segment : with a :class:`~eprdating.onegroup.ToothLayers`
        geometry, attenuate the beta dose of each U-series segment with its
        own factor (default, as ROSY). ``False`` applies one factor for the
        whole chain to the dose with ingrowth, as the DATA program (Grün
        2009) does; for young teeth this lowers the dentine beta dose by up
        to ~40 % because the hard 234mPa betas dominate before 226Ra grows in.
    """

    De: ValueLike | None
    enamel_U: ValueLike
    dentine_U: ValueLike
    sediment: Sediment
    beta: BetaGeometry | ToothLayers
    cosmic: ValueLike | History
    gamma: ValueLike | History | None = None
    k_alpha: ValueLike = K_ENAMEL
    dentine_water: ValueLike = 0.0
    uptake_enamel: USModel = field(default_factory=lambda: USModel(-1.0))
    uptake_dentine: USModel = field(default_factory=lambda: USModel(-1.0))
    u234_u238_enamel: ValueLike = 1.0
    u234_u238_dentine: ValueLike = 1.0
    radon_loss_enamel: ValueLike = 0.0
    radon_loss_dentine: ValueLike = 0.0
    enamel_water: ValueLike = 0.0
    cementum_U: ValueLike = 0.0
    cementum_water: ValueLike = 0.0
    uptake_cementum: USModel = field(default_factory=lambda: USModel(-1.0))
    u234_u238_cementum: ValueLike = 1.0
    radon_loss_cementum: ValueLike = 0.0
    ingrowth: bool = True
    partition: dict | None = None
    factors: str = DEFAULT_FACTORS
    sample_geometry: bool = True
    alpha_efficiency: str = "constant"
    u234_u238_is: str = "present"
    alpha_eref: float = 5.3
    beta_by_segment: bool = True
    alpha_escape: bool = False

    _SCALARS = (
        "De", "enamel_U", "dentine_U", "k_alpha", "dentine_water",
        "u234_u238_enamel", "u234_u238_dentine", "radon_loss_enamel", "radon_loss_dentine",
        "enamel_water", "cementum_U", "cementum_water", "u234_u238_cementum", "radon_loss_cementum",
    )

    def __post_init__(self) -> None:
        if self.cosmic is None:
            raise ValueError("give the cosmic dose rate, 0 to leave it out (see cosmic_dose_rate)")

    # ---- parameter handling -------------------------------------------
    def _environment(self) -> Environment:
        """External inputs, which may be histories."""
        s = self.sediment
        return Environment({"cosmic": self.cosmic, "gamma": self.gamma, "sed_water": s.water, "sed_U": s.U,
                            "sed_Th": s.Th, "sed_K": s.K, "sed_U_ra226": s.U_ra226})

    def _nominal(self) -> dict[str, float]:
        v = {k: as_value(getattr(self, k)).value for k in self._SCALARS if k != "De"}
        v["De"] = np.nan if self.De is None else as_value(self.De).value
        v.update(self._environment().nominal())
        if isinstance(self.beta, BetaGeometry):
            for k, val in self.beta.values().items():
                v["beta_" + k] = val.value
        else:
            for k, val in self.beta.nominal_values().items():
                v["geo_" + k] = val
        return v

    def _sample(self, rng: np.random.Generator, n: int) -> dict[str, np.ndarray]:
        s = {k: as_value(np.nan if k == "De" and self.De is None else getattr(self, k)).sample(rng, n)
             for k in self._SCALARS}
        s.update(self._environment().sample(rng, n))
        if isinstance(self.beta, BetaGeometry):
            for k, val in self.beta.values().items():
                s["beta_" + k] = val.sample(rng, n)
        elif self.sample_geometry:
            for k in self.beta.inputs():
                s["geo_" + k] = as_value(getattr(self.beta, k)).sample(rng, n)
        # physical constraints: no negative concentrations / fractions
        for k, arr in s.items():
            np.clip(arr, 0.0, None, out=arr)
        for k in ("radon_loss_enamel", "radon_loss_dentine", "radon_loss_cementum", "geo_dentine_mineral",
                  "geo_sediment_calcite"):
            if k in s:
                np.clip(s[k], 0.0, 1.0, out=s[k])
        return s

    def _sigmas(self) -> dict[str, float]:
        """1-sigma uncertainty of every sampled input, by the keys of
        :meth:`_nominal` (a history has one entry per value)."""
        s = {k: as_value(getattr(self, k)).sigma for k in self._SCALARS if k != "De"}
        s["De"] = 0.0 if self.De is None else as_value(self.De).sigma
        s.update(self._environment().sigmas())
        if isinstance(self.beta, BetaGeometry):
            s.update({"beta_" + k: q.sigma for k, q in self.beta.values().items()})
        else:
            s.update({"geo_" + k: as_value(getattr(self.beta, k)).sigma if self.sample_geometry else 0.0
                      for k in self.beta.inputs()})
        return s

    def _useries(self, tissue: str, v: dict[str, float]) -> USeries | None:
        if not self.ingrowth:
            return None
        return USeries(
            ratio=v[f"u234_u238_{tissue}"],
            ratio_is=self.u234_u238_is,
            radon_loss=v[f"radon_loss_{tissue}"],
            partition=self._partition(),
        )

    def _partition(self) -> dict:
        if self.partition is None:
            self.partition = load_partition()
        return self.partition

    # ---- one-group beta factors ------------------------------------------
    def _geometry(self, v: dict[str, float]) -> dict[str, float]:
        """Geometry and composition in ``v`` (nominal if ``v`` has none)."""
        nominal = self.beta.nominal_values()
        return {k: v.get("geo_" + k, x) for k, x in nominal.items()} if self.sample_geometry else nominal

    def _onegroup(self, v: dict[str, float], sediment_water: float | None = None) -> dict:
        """Per-source, per-chain/segment beta factors for the geometry and water
        contents in ``v``. With ``sediment_water``, only those of the sediment,
        for that water content."""
        geo_vals = self._geometry(v)
        if not self.sample_geometry:
            v = self._nominal()
        only_sediment = sediment_water is not None
        water = (sediment_water if only_sediment else v["sed_water"], v["dentine_water"], v["cementum_water"])
        b = self.beta
        key = (tuple(geo_vals.items()), water, b.transport, b.scatter_factor,
               *(m.key for m in (b.enamel, b.dentine, b.cementum, b.sediment)))
        cache = self.__dict__.setdefault("_og_cache", {})
        if key in cache:
            return cache[key]
        if only_sediment and (key, "sediment") in cache:
            return cache[key, "sediment"]
        geo = b.at(**geo_vals, sediment_water=water[0], dentine_water=water[1], cementum_water=water[2])
        segs = ("U238", "U234", "Th230", "Rn222", "U235", "Pa231")
        out = {
            "sediment": {c: geo.chain_fraction("sediment", c) for c in ("U", "Th", "K")},
            "sediment_seg": {s: geo.chain_fraction("sediment", s) for s in segs},
        }
        if not only_sediment:
            out |= {
                "enamel": {s: geo.chain_fraction("enamel", s) for s in segs},
                "dentine": {s: geo.chain_fraction("dentine", s) for s in segs},
                "enamel_U": geo.chain_fraction("enamel", "U"),
                "dentine_U": geo.chain_fraction("dentine", "U"),
                "cementum": ({s: geo.chain_fraction("cementum", s) for s in segs}
                             if geo_vals["cementum_um"] > 0 else None),
                "cementum_U": geo.chain_fraction("cementum", "U") if geo_vals["cementum_um"] > 0 else 0.0,
            }
        if len(cache) > 64:  # keep the nominal entries, not every MC draw
            cache.clear()
        cache[(key, "sediment") if only_sediment else key] = out
        return out

    # ---- model -----------------------------------------------------------
    def components(
        self,
        v: dict[str, float] | None = None,
        uptake_enamel: USModel | None = None,
        uptake_dentine: USModel | None = None,
        uptake_cementum: USModel | None = None,
    ) -> list[DoseRateComponent]:
        """Dose-rate components for the input values ``v`` (nominal if None).

        ``uptake_enamel`` / ``uptake_dentine`` override the sample's uptake
        models (used by the US-ESR solver).
        """
        v = v or self._nominal()
        up_e = uptake_enamel or self.uptake_enamel
        up_d = uptake_dentine or self.uptake_dentine
        up_c = uptake_cementum or self.uptake_cementum
        cf: ConversionFactors = conversion_factors(self.factors)
        cU = {r: cf.get("U", r).value for r in ("alpha", "beta", "gamma")}
        use, usd, usc = (self._useries(t, v) for t in ("enamel", "dentine", "cementum"))
        if self.alpha_efficiency == "constant":
            k_scale, Ga_e = 1.0, (use.G("alpha") if use else None)
        elif self.alpha_efficiency == "energy":
            seg_k = segment_k_ratios(self.alpha_eref)
            k_scale = natural_u_k_ratio(self.alpha_eref)
            Ga_e = use.G("alpha", {s: r / k_scale for s, r in seg_k.items()}) if use else None
        else:
            raise ValueError("alpha_efficiency must be 'constant' or 'energy'")

        if isinstance(self.beta, BetaGeometry):
            Gb_e = use.G("beta") if use else None
            Gb_d = usd.G("beta") if usd else None
            en_beta = v["beta_internal"] * v["enamel_U"] * cU["beta"]
            den_beta = v["beta_dentine"] * water_correction(v["dentine_U"] * cU["beta"], v["dentine_water"], "beta")
            if v["cementum_U"] > 0:
                raise ValueError("cementum U needs a ToothLayers geometry with a cementum layer")
            cem_beta, Gb_c = 0.0, None
        else:
            og = self._onegroup(v)
            # one-group factors are relative to the wet medium's own infinite-matrix
            # dose, i.e. the dry dose rate diluted by (1 + water)
            # rates are the attenuated equilibrium values; the per-segment factors
            # enter G relative to the whole-chain factor
            w_e = {s: f / og["enamel_U"] for s, f in og["enamel"].items()} if self.beta_by_segment else None
            w_d = {s: f / og["dentine_U"] for s, f in og["dentine"].items()} if self.beta_by_segment else None
            Gb_e = use.G("beta", w_e) if use else None
            Gb_d = usd.G("beta", w_d) if usd else None
            en_beta = v["enamel_U"] * cU["beta"] * og["enamel_U"]
            den_beta = v["dentine_U"] * cU["beta"] / (1.0 + v["dentine_water"]) * og["dentine_U"]
            if v["cementum_U"] > 0:
                if og["cementum"] is None:
                    raise ValueError("cementum U needs a ToothLayers geometry with cementum_um > 0")
                w_c = ({s: f / og["cementum_U"] for s, f in og["cementum"].items()}
                       if self.beta_by_segment else None)
                Gb_c = usc.G("beta", w_c) if usc else None
                cem_beta = v["cementum_U"] * cU["beta"] / (1.0 + v["cementum_water"]) * og["cementum_U"]
            else:
                cem_beta, Gb_c = 0.0, None
        alpha_in: list[DoseRateComponent] = []
        if self.alpha_escape:
            k_scale, Ga_e, alpha_in = self._alpha_escape(v, cf, use, usd, usc, up_d, up_c)
        en_alpha = water_correction(k_scale * v["k_alpha"] * v["enamel_U"] * cU["alpha"], v["enamel_water"], "alpha")
        en_beta = water_correction(en_beta, v["enamel_water"], "beta")
        return [
            DoseRateComponent("enamel alpha", en_alpha, up_e, Ga_e),
            *alpha_in,
            DoseRateComponent("enamel beta", en_beta, up_e, Gb_e),
            DoseRateComponent("dentine beta", den_beta, up_d, Gb_d),
            DoseRateComponent("cementum beta", cem_beta, up_c, Gb_c),
            *self._external(v, cf),
        ]

    def _alpha_escape(self, v, cf, use, usd, usc, up_d, up_c):
        """Enamel alpha with escape through its surfaces, and the alpha dose
        entering it from the neighbouring layers: ``(k_scale, G, components)``."""
        if not isinstance(self.beta, ToothLayers):
            raise TypeError("alpha_escape needs a ToothLayers geometry (thicknesses and stripping)")
        geo = self._geometry(v)
        energy = self.alpha_efficiency == "energy"
        mat = self.beta.at(**geo).materials()
        outer, dentine = mat["cementum" if geo["cementum_um"] > 0 else "sediment"], mat["dentine"]
        key = (geo["enamel_um"], geo["strip_outer_um"], geo["strip_inner_um"], geo["enamel_density"],
               energy, self.alpha_eref, outer.key, self.beta.enamel.key, dentine.key)
        cache = self.__dict__.setdefault("_alpha_cache", {})
        if key not in cache:
            if len(cache) > 8:
                cache.clear()
            cache[key] = escape_fractions(*key[:4], energy=energy, e_ref=self.alpha_eref,
                                          material=self.beta.enamel, outer_material=outer,
                                          inner_material=dentine)
        esc = cache[key]
        seg_k = segment_k_ratios(self.alpha_eref) if energy else dict.fromkeys(esc["own"], 1.0)
        part = self._partition()["alpha"]

        def weights(side):
            w = {s: seg_k[s] * esc[side][s] for s in part}
            norm = sum(part[s] * w[s] for s in part)
            return norm, ({s: x / norm for s, x in w.items()} if norm > 0 else None)

        k_alpha, cU = v["k_alpha"], cf.get("U", "alpha").value
        k_own, w_own = weights("own")
        G_own = use.G("alpha", w_own) if use else None
        comps = []
        k_in, w_in = weights("inner")
        rate = water_correction(k_alpha * k_in * v["dentine_U"] * cU, v["dentine_water"], "alpha")
        comps.append(DoseRateComponent("dentine alpha", rate, up_d, usd.G("alpha", w_in) if usd and w_in else None))
        k_out, w_out = weights("outer")
        if geo["cementum_um"] > 0:
            rate = water_correction(k_alpha * k_out * v["cementum_U"] * cU, v["cementum_water"], "alpha")
            comps.append(DoseRateComponent("cementum alpha", rate, up_c,
                                           usc.G("alpha", w_out) if usc and w_out else None))
        else:
            U, ura = v["sed_U"], v.get("sed_U_ra226")
            mult = dict.fromkeys(part, 1.0)
            if ura is not None and U > 0:
                mult["Rn222"] = ura / U
                mult["Th230"] = 1.0 + (ura / U - 1.0) * RA226_SHARE_OF_TH230["alpha"]
            u_frac = sum(part[s] * seg_k[s] * esc["outer"][s] * mult[s] for s in part)
            th_k = th232_k_ratio(self.alpha_eref) if energy else 1.0
            dry = (U * cU * u_frac
                   + v["sed_Th"] * cf.get("Th", "alpha").value * th_k * esc["outer"]["Th232"])
            comps.append(DoseRateComponent("sediment alpha",
                                           water_correction(k_alpha * dry, v["sed_water"], "alpha")))
        return k_own, G_own, comps

    def _external(self, v: dict[str, float], cf: ConversionFactors) -> list[DoseRateComponent]:
        """Sediment beta, gamma and cosmic components, following any history."""
        env = self._environment()
        soil = ("sed_water", "sed_U", "sed_Th", "sed_K", "sed_U_ra226")
        layers = not isinstance(self.beta, BetaGeometry)
        nominal = None if self.sample_geometry or not layers else self._nominal()

        def dry(e: dict) -> dict[str, float]:
            return matrix_dose_rates(e["sed_U"], e["sed_Th"], e["sed_K"], cf, U_ra226=e.get("sed_U_ra226"))

        def beta(e: dict) -> float:
            if not layers:
                return v["beta_external"] * water_correction(dry(e)["beta"], e["sed_water"], "beta")
            water = e["sed_water"]
            if nominal is not None:  # factors of the nominal water of the same period
                water = self._nominal_water(e["sed_water"], v, nominal)
            return self._sediment_beta(e, cf, self._onegroup(v, water))

        def matrix_gamma(e: dict) -> float:
            return water_correction(dry(e)["gamma"], e["sed_water"], "gamma")

        def component(name: str, keys: tuple[str, ...], rate) -> DoseRateComponent:
            breaks, rates = env.profile(v, keys, rate)
            today = rate({k: v[k] for k in keys if k in v})
            return DoseRateComponent(name, today, profile=(breaks, rates) if breaks else None)

        if "gamma" in env.histories:
            gamma = component("gamma", ("gamma",), lambda e: e["gamma"])
        elif "gamma" in v:  # measured today: rescaled to the water and contents of each period
            now = {k: v[k] for k in soil if k in v}
            contents = any(k in env.histories for k in soil[1:]) and dry(now)["gamma"] > 0
            wet = lambda e: water_correction(1.0, e["sed_water"], "gamma")
            relative = matrix_gamma if contents else wet
            gamma = component("gamma", soil, lambda e: v["gamma"] * relative(e) / relative(now))
        else:
            gamma = component("gamma", soil, matrix_gamma)
        return [component("sediment beta", soil, beta), gamma, component("cosmic", ("cosmic",), lambda e: e["cosmic"])]

    def _nominal_water(self, water: float, v: dict[str, float], nominal: dict[str, float]) -> float:
        """Nominal water of the period with ``water`` in ``v``, to reuse the
        beta factors when the geometry is not sampled."""
        keys = [k for k in nominal if k == "sed_water" or k.startswith("sed_water#")]
        for k in keys:
            if v[k] == water:
                return nominal[k]
        xs = sorted((v[k], nominal[k]) for k in keys)  # inside a gradual change
        return round(float(np.interp(water, [a for a, _ in xs], [b for _, b in xs])), 3)

    def _sediment_beta(self, e: dict[str, float], cf: ConversionFactors, og: dict) -> float:
        """Beta dose rate from the sediment into the enamel, for the water and
        contents in ``e`` and the beta factors ``og``."""
        U, ura = e["sed_U"], e.get("sed_U_ra226")
        u_beta = U * og["sediment"]["U"]
        if ura is not None and U > 0:
            # U chain out of equilibrium: rescale with the per-segment attenuation
            pb = self._partition()["beta"]
            sh = RA226_SHARE_OF_TH230["beta"]
            segf = og["sediment_seg"]
            mult = {s: 1.0 for s in segf}
            mult["Rn222"] = ura / U
            mult["Th230"] = 1.0 + (ura / U - 1.0) * sh
            eq = sum(pb[s] * segf[s] for s in segf)
            u_beta *= sum(pb[s] * segf[s] * mult[s] for s in segf) / eq
        elif ura is not None:
            u_beta = ura * og["sediment"]["U"] * u_series_split("beta")[1]
        return (
            u_beta * cf.get("U", "beta").value
            + sum(e["sed_" + nuc] * cf.get(nuc, "beta").value * og["sediment"][nuc] for nuc in ("Th", "K"))
        ) / (1.0 + e["sed_water"])

    # ---- dose rates without a De -----------------------------------------
    def dose_at(self, T: float) -> AgeResult:
        """Dose accumulated in ``T`` ka and the part of each component,
        without using De: the dose rates of a tooth on their own, or the dose
        to expect for a known age (e.g. to plan the added doses).

        The result's ``De`` is the accumulated dose; ``mean_dose_rate`` and
        ``accumulated`` give the dose rate and its parts.
        """
        if not T > 0:
            raise ValueError("give a positive time (ka)")
        return self._dose_result(float(T), self._nominal())

    def _dose_result(self, T: float, v: dict[str, float]) -> AgeResult:
        comps = self.components(v)
        acc = {c.name: c.accumulated(T) for c in comps}
        return AgeResult(age=T, De=float(sum(acc.values())), components={c.name: c.rate for c in comps},
                         accumulated=acc)

    def dose_mc(self, T: ValueLike, n: int = 2000, seed: int | None = None) -> DoseMC:
        """Monte Carlo of :meth:`dose_at`: every input and ``T`` are sampled."""
        t = as_value(T)
        nominal = self.dose_at(t.value)
        rng = np.random.default_rng(seed)
        s = self._sample(rng, n)
        times = np.clip(t.sample(rng, n), 1e-6, None)
        doses = np.full(n, np.nan)
        for i in range(n):
            try:
                doses[i] = self._dose_result(float(times[i]), {k: float(arr[i]) for k, arr in s.items()}).De
            except (RuntimeError, ValueError):
                pass
        return DoseMC(samples=doses[np.isfinite(doses)], nominal=nominal)

    def error_budget(self):
        """Share of every input in the uncertainty of the age
        (:func:`eprdating.budget.error_budget`)."""
        from .budget import error_budget

        return error_budget(self)

    def _need_De(self) -> None:
        if self.De is None:
            raise ValueError("give De to compute an age; dose_at(T) gives the dose and the dose rates without it")

    def age(self) -> AgeResult:
        """Nominal age with the central value of every input."""
        self._need_De()
        if not self.ingrowth and (as_value(self.enamel_U).value > 0 or as_value(self.dentine_U).value > 0):
            warnings.warn(
                "Secular equilibrium assumed for U in the dental tissues (ingrowth=False). "
                "This ignores 230Th ingrowth and overestimates the internal dose rate, "
                "especially for samples younger than a few hundred ka.",
                stacklevel=2,
            )
        v = self._nominal()
        return solve_age(v["De"], self.components(v))

    def age_mc(self, n: int = 2000, seed: int | None = None) -> AgeMC:
        """Monte Carlo age: every input is sampled from its Gaussian uncertainty."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            nominal = self.age()
        rng = np.random.default_rng(seed)
        s = self._sample(rng, n)
        ages = np.full(n, np.nan)
        for i in range(n):
            v = {k: float(arr[i]) for k, arr in s.items()}
            if v["De"] <= 0:
                continue
            try:
                ages[i] = solve_age(v["De"], self.components(v)).age
            except (RuntimeError, ValueError):
                pass
        ok = np.isfinite(ages)
        return AgeMC(samples=ages[ok], nominal=nominal, n_failed=int((~ok).sum()))
