"""EPR dating of clays (kaolinite, dickite, illite).

    from eprdating import ClaySample, Sediment

    clay = ClaySample(De=(334e3, 47e3),                    # Gy
                      sediment=Sediment(U=(11.5, 0.6), Th=(25.3, 1.3), K=0.02))
    print(clay.age().summary())                            # in Ma

Clays keep defects made by natural radiation (in kaolinite the A-centre, g∥ ≈
2.049 and g⊥ ≈ 2.002, stable over geological times), and their age is the
equivalent dose over the dose rate, as for enamel. What changes:

* **The dose is mostly alpha.** The crystals are thinner than the alpha range
  (some 20 µm), so they receive the whole alpha dose of the rock: about nine
  tenths of the total. The aliquots are usually irradiated with He⁺ ions of
  1.5 MeV (:func:`fluence_to_dose`), so the dose is measured directly in
  alpha dose and the alpha efficiency is 1.
* **Quartz grains concentrate the alpha dose.** They bring no uranium, and
  alphas only enter their outer 20 µm: what the rock emits is absorbed by
  the clay and that shell (Allard et al. 2025, appendix 1).
* **Where uranium and thorium are matters.** Those inside grains larger than
  the alpha range (zircon) give no alpha dose to the clay: ``U_in_clay`` and
  ``Th_in_clay`` are the fractions that do.
* **Radon.** ``radon`` is the activity of ²²²Rn (and what follows) relative to
  its parents: 1 in equilibrium, 0 if all of it escapes, above 1 if it
  accumulates. ``thoron`` is the same for ²²⁰Rn in the thorium chain.
* **Ages are of millions of years.** The parents were more abundant in the past;
  with ``decay=True`` (default) their decay is taken into account. It is
  negligible for a few Ma and lowers an age of 500 Ma by some 4-15 %.

* **Uranium gained or lost, and water that changed.** By default the rock is a
  closed system. Known changes go in the :class:`~eprdating.Sediment` as
  histories (``Sediment(U=History(...), water=History(...))``, contents as they
  would be measured today); uranium that entered little by little, in
  ``uptake``. When nothing fixes that history, :meth:`ClaySample.uranium_range`
  gives the ages between two extremes.

Contents are of the whole rock around the clay, per dry mass. Ages are in ka
inside the package and written in Ma.

References: Balan et al. (2005) Geochim. Cosmochim. Acta 69, 2193; Allard et
al. (2018) Chem. Geol. 479, 136; Allard et al. (2025) Am. J. Sci.
"""

from __future__ import annotations

import math
import warnings
from collections.abc import Callable
from dataclasses import dataclass, replace

import numpy as np

from ._types import ValueLike, as_value
from .age import AgeMC, AgeResult, DoseMC, DoseRateComponent, solve_age
from .dose_rate import DEFAULT_FACTORS, RA226_SHARE_OF_TH230, Sediment, conversion_factors, water_correction
from .history import Environment, History, integrate
from .series import load_partition
from .uptake import USModel

#: range of the natural alphas in silicates, µm
ALPHA_RANGE_UM = 20.0
#: share of the 232Th-series dose rate emitted before 220Rn (Adamiec & Aitken 1998, table 5)
TH_BEFORE_THORON = {"alpha": 0.305 / 0.732, "beta": 0.0091 / 0.0273, "gamma": 0.0178 / 0.0476}
#: decay constants of the parents, per ka
DECAY = {"U238": math.log(2) / 4.468e6, "U235": math.log(2) / 0.704e6, "Th232": math.log(2) / 14.05e6,
         "K40": math.log(2) / 1.248e6}
_T_MAX = 4.6e6  # ka


def fluence_to_dose(fluence, energy_MeV: float = 1.5, thickness_um: float = 4.0, density: float = 2.6):
    """Dose (Gy) given by an ion beam of ``fluence`` (ions/cm²) that stops in a
    thin deposit: the energy over the mass it crosses.

    With the defaults, He⁺ of 1.5 MeV on 4 µm of kaolinite, 10¹² ions/cm²
    are 231 kGy.
    """
    joule = energy_MeV * 1.602176634e-13
    kg_cm2 = thickness_um * 1e-4 * density * 1e-3
    return np.asarray(fluence, float) * joule / kg_cm2 if np.ndim(fluence) else float(fluence) * joule / kg_cm2


def shell_fraction(radius_um: float, range_um: float = ALPHA_RANGE_UM) -> float:
    """Volume of a sphere within ``range_um`` of its surface, as a fraction."""
    if radius_um <= range_um:
        return 1.0
    a = range_um / radius_um
    return a * (a * a - 3 * a + 3)


def _grown(parent: str) -> Callable[[float], float]:
    """Time integral of the activity of a parent relative to today's."""
    return lambda t: math.expm1(DECAY[parent] * t) / DECAY[parent]


@dataclass
class ClaySample:
    """Dating of a clay by its radiation-induced defects.

    De : equivalent dose (paleodose), Gy. ``None`` for the dose rates alone.
    sediment : U, Th, K and water of the rock around the clay
        (:class:`~eprdating.Sediment`; ``U_ra226`` if ²²⁶Ra was measured apart).
        Any of them may be a :class:`~eprdating.History`, with dates in ka.
    quartz, quartz_radius_um : mass fraction of quartz (or other grains without
        uranium) and mean radius of the grains. With a radius of 0 the grains are
        taken as fine as the clay and change nothing.
    clay : mass fraction of clay; by default all that is not quartz.
    U_in_clay, Th_in_clay : fraction of the U and Th whose alphas reach the clay.
    radon, thoron : activity of ²²²Rn and ²²⁰Rn relative to their parents.
    cosmic : cosmic dose rate, Gy/ka (negligible for most clays).
    gamma : external gamma dose rate, Gy/ka, if measured.
    k_alpha : efficiency of the natural alphas relative to the radiation used to
        measure De; 1 for He⁺ ions. For gamma-irradiated aliquots give a
        measured value.
    uptake : how the uranium of the rock entered (:class:`~eprdating.USModel`,
        e.g. ``LinearUptake()``); ``None`` if it was there when the clay formed.
        Its daughters are taken in equilibrium.
    decay : the parents were more abundant in the past (see the module).
    factors : name of the conversion-factor set.
    """

    De: ValueLike | None
    sediment: Sediment
    quartz: ValueLike = 0.0
    quartz_radius_um: ValueLike = 0.0
    clay: ValueLike | None = None
    U_in_clay: ValueLike = 1.0
    Th_in_clay: ValueLike = 1.0
    radon: ValueLike = 1.0
    thoron: ValueLike = 1.0
    cosmic: ValueLike = 0.0
    gamma: ValueLike | None = None
    k_alpha: ValueLike = 1.0
    alpha_range_um: float = ALPHA_RANGE_UM
    uptake: USModel | None = None
    decay: bool = True
    factors: str = DEFAULT_FACTORS

    #: input key -> attribute
    _KEYS = {  # noqa: RUF012 - a constant table
        "De": "De", "clay_quartz": "quartz", "clay_radius": "quartz_radius_um", "clay_fraction": "clay",
        "clay_U_in": "U_in_clay", "clay_Th_in": "Th_in_clay", "clay_radon": "radon", "clay_thoron": "thoron",
        "cosmic": "cosmic", "gamma": "gamma", "k_alpha": "k_alpha",
    }

    def __post_init__(self) -> None:
        for k, a in self._KEYS.items():
            if isinstance(getattr(self, a), History):
                raise TypeError(f"{a} cannot be a history ({k}); those of the sediment can")
        if self.uptake is not None and isinstance(self.sediment.U, History):
            raise ValueError("give the uranium as a history or as an uptake model, not both")
        q = as_value(self.quartz).value
        c = 1.0 - q if self.clay is None else as_value(self.clay).value
        if not 0 <= q < 1 or not 0 < c <= 1 or q + c > 1 + 1e-9:
            raise ValueError("quartz and clay are mass fractions: each between 0 and 1, and at most 1 together")

    def _environment(self) -> Environment:
        s = self.sediment
        return Environment({**{k: getattr(self, a) for k, a in self._KEYS.items()}, "sed_U": s.U, "sed_Th": s.Th,
                            "sed_K": s.K, "sed_water": s.water, "sed_U_ra226": s.U_ra226})

    def _nominal(self) -> dict[str, float]:
        v = self._environment().nominal()
        v.setdefault("De", math.nan)
        return v

    def _sigmas(self) -> dict[str, float]:
        return self._environment().sigmas()

    def _sample(self, rng: np.random.Generator, n: int) -> dict[str, np.ndarray]:
        s = {k: np.clip(x, 0.0, None) for k, x in self._environment().sample(rng, n).items()}
        s.setdefault("De", np.full(n, np.nan))
        for k in ("clay_quartz", "clay_fraction", "clay_U_in", "clay_Th_in"):
            if k in s:
                np.clip(s[k], 0.0, 1.0, out=s[k])
        return s

    # ---- model -------------------------------------------------------------
    def alpha_concentration(self, v: dict[str, float] | None = None) -> float:
        """Alpha dose rate of the clay over that of the whole rock."""
        v = v or self._nominal()
        q = v["clay_quartz"]
        c = v.get("clay_fraction", 1.0 - q)
        shell = shell_fraction(v["clay_radius"], self.alpha_range_um) if v["clay_radius"] > 0 else 1.0
        return 1.0 / max(shell * q + c, 1e-3)

    def components(self, v: dict[str, float] | None = None) -> list[DoseRateComponent]:
        """Dose rates received by the clay today, and how they were in the past."""
        v = v or self._nominal()
        cf = conversion_factors(self.factors)
        part, env = load_partition(), self._environment()
        soil = ("sed_U", "sed_Th", "sed_K", "sed_water", "sed_U_ra226")
        concentration = v["k_alpha"] * self.alpha_concentration(v)

        def rates(rad: str, e: dict[str, float]) -> dict[str, float]:
            """Wet dose rate of each parent, for the contents and water in ``e``."""
            U, ra = e["sed_U"], e.get("sed_U_ra226", e["sed_U"])
            p, share = part[rad], RA226_SHARE_OF_TH230[rad]
            u = cf.get("U", rad).value
            before = TH_BEFORE_THORON[rad]
            wet = water_correction(1.0, e["sed_water"], rad)
            return {
                "U238": wet * u * (U * (p["U238"] + p["U234"] + p["Th230"] * (1 - share))
                                   + ra * (p["Th230"] * share + p["Rn222"] * v["clay_radon"])),
                "U235": wet * u * U * (p["U235"] + p["Pa231"]),
                "Th232": wet * e["sed_Th"] * cf.get("Th", rad).value * (before + (1 - before) * v["clay_thoron"]),
                "K40": wet * e["sed_K"] * cf.get("K", rad).value,
            }

        def component(name: str, rad: str, parents: tuple[str, ...], scale: float, today: float | None = None
                      ) -> DoseRateComponent:
            """Dose rate of some parents; ``today`` replaces its present value, if measured."""
            now = rates(rad, {k: v[k] for k in soil if k in v})
            total = sum(now[p] for p in parents)
            if today is not None:
                if total <= 0:
                    return DoseRateComponent(name, today)
                scale = today / total
            histories = {p: env.profile(v, soil, lambda e, p=p: rates(rad, e)[p]) for p in parents}

            def dose(T: float) -> float:
                out = 0.0
                for p, (breaks, r) in histories.items():
                    G = _grown(p) if self.decay else None
                    if self.uptake is not None and p.startswith("U"):
                        # each part of the uranium irradiates since it arrived
                        out += sum(w * integrate(breaks, r, tau, G) for tau, w in arrivals(T))
                    else:
                        out += integrate(breaks, r, T, G)
                return scale * out

            return DoseRateComponent(name, scale * total, dose=dose)

        def arrivals(T: float) -> list[tuple[float, float]]:
            """Time in the rock and weight of the parts in which the uranium entered."""
            edges = T * np.linspace(0.0, 1.0, 65) ** 2
            weights = np.diff(self.uptake.fraction(edges, T))
            parts = [(float(T - (a + b) / 2), float(w)) for a, b, w in zip(edges[:-1], edges[1:], weights)]
            first = float(self.uptake.fraction(0.0, T))
            return [(T, first), *parts] if first else parts

        return [
            component("alpha, uranium", "alpha", ("U238", "U235"), concentration * v["clay_U_in"]),
            component("alpha, thorium", "alpha", ("Th232",), concentration * v["clay_Th_in"]),
            component("beta", "beta", ("U238", "U235", "Th232", "K40"), 1.0),
            component("gamma", "gamma", ("U238", "U235", "Th232", "K40"), 1.0, v.get("gamma")),
            DoseRateComponent("cosmic", v["cosmic"]),
        ]

    def dose_rate(self) -> float:
        """Total dose rate today, Gy/ka."""
        return sum(c.rate for c in self.components())

    # ---- results -------------------------------------------------------------
    def _solve(self, v: dict[str, float]) -> AgeResult:
        r = solve_age(v["De"], self.components(v), t_max=_T_MAX)
        r.unit = "Ma"
        return r

    def age(self) -> AgeResult:
        """Nominal age, with the central value of every input."""
        self._need_De()
        return self._solve(self._nominal())

    def age_mc(self, n: int = 5000, seed: int | None = None) -> AgeMC:
        """Monte Carlo age: every input is sampled from its Gaussian uncertainty."""
        nominal = self.age()
        s = self._sample(np.random.default_rng(seed), n)
        ages = np.full(n, np.nan)
        for i in range(n):
            v = {k: float(a[i]) for k, a in s.items()}
            if v["De"] > 0:
                try:
                    ages[i] = self._solve(v).age
                except (RuntimeError, ValueError):
                    pass
        ok = np.isfinite(ages)
        return AgeMC(samples=ages[ok], nominal=nominal, n_failed=int((~ok).sum()))

    def uranium_range(self, mean: tuple[float, ...] = (0.5, 1.0, 2.0)) -> dict[float, float]:
        """Ages (ka) if the uranium of the rock had been, on average since the
        clay formed, ``mean`` times that of today.

        1 is a closed system; 0.5 is uranium that entered steadily, from none
        to today's; 2 is uranium that was lost steadily, from three times
        today's. Nothing in the clay itself says which one is right: 226Ra and
        234U out of equilibrium only show changes of the last million years.
        """
        if isinstance(self.sediment.U, History) or self.uptake is not None:
            raise ValueError("the history of the uranium is already given")
        self._need_De()
        v, out = self._nominal(), {}
        for f in mean:
            w = {**v, "sed_U": f * v["sed_U"]}
            w.update({k: f * x for k, x in v.items() if k.partition("#")[0] == "sed_U_ra226"})  # also its history
            if "gamma" in v:
                g = {k: next(c.rate for c in replace(self, gamma=None).components(x) if c.name == "gamma")
                     for k, x in (("now", v), ("then", w))}
                w["gamma"] = v["gamma"] * g["then"] / g["now"] if g["now"] > 0 else v["gamma"]
            out[float(f)] = self._solve(w).age
        return out

    def _need_De(self) -> None:
        if self.De is None:
            raise ValueError("give De to compute an age; dose_at(T) gives the dose and the dose rates without it")

    def _dose(self, T: float, v: dict[str, float]) -> AgeResult:
        comps = self.components(v)
        acc = {c.name: c.accumulated(T) for c in comps}
        return AgeResult(age=T, De=float(sum(acc.values())), components={c.name: c.rate for c in comps},
                         accumulated=acc, unit="Ma")

    def dose_at(self, T: float) -> AgeResult:
        """Dose accumulated in ``T`` ka and the part of each component, without
        using De."""
        if not T > 0:
            raise ValueError("give a positive time (ka)")
        return self._dose(float(T), self._nominal())

    def dose_mc(self, T: ValueLike, n: int = 5000, seed: int | None = None) -> DoseMC:
        """Monte Carlo of :meth:`dose_at`: every input and ``T`` are sampled."""
        t = as_value(T)
        rng = np.random.default_rng(seed)
        s = self._sample(rng, n)
        times = np.clip(t.sample(rng, n), 1e-6, None)
        doses = np.array([self._dose(float(times[i]), {k: float(a[i]) for k, a in s.items()}).De for i in range(n)])
        return DoseMC(samples=doses, nominal=self.dose_at(t.value))

    def error_budget(self):
        """Share of every input in the uncertainty of the age
        (:func:`eprdating.budget.error_budget`)."""
        from .budget import error_budget

        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return error_budget(self)


__all__ = ["ALPHA_RANGE_UM", "ClaySample", "fluence_to_dose", "shell_fraction"]
