"""Environmental dose-rate building blocks.

* Infinite-matrix dose rates from U, Th, K concentrations (conversion factors).
* Water correction (Zimmerman 1971; Aitken 1985).
* Alpha efficiency (k-value).
* Cosmic dose rate (Prescott & Hutton 1994).

All dose rates are in Gy/ka.
"""

from __future__ import annotations

import csv
import json
import math
from dataclasses import dataclass
from functools import cache
from importlib import resources
from itertools import pairwise

import numpy as np

from ._types import Value, ValueLike, as_value
from .history import History

#: Water-correction coefficients for alpha, beta and gamma radiation
#: (Zimmerman 1971; Aitken 1985): D_wet = D_dry / (1 + c * W).
WATER_COEFF = {"alpha": 1.49, "beta": 1.25, "gamma": 1.14}

#: Specific activities, Bq/kg per unit content (natural isotopic composition):
#: 238U per µg/g of U, 232Th per µg/g of Th, 40K per % of K.
BQ_PER_KG = {"U": 12.35, "Th": 4.057, "K": 316.5}

#: Typical alpha efficiency for tooth enamel (Grün & Katzenberger-Apel 1994).
K_ENAMEL = Value(0.13, 0.02)

DEFAULT_FACTORS = "guerin_2011"


@dataclass(frozen=True)
class ConversionFactors:
    """Dose-rate conversion factors in Gy/ka per ppm (U, Th) or per % (K)."""

    key: str
    reference: str
    table: dict[str, dict[str, Value]]

    def get(self, nuclide: str, radiation: str) -> Value:
        try:
            return self.table[nuclide][radiation]
        except KeyError:
            return Value(0.0, 0.0)


@cache
def _raw_factors() -> dict:
    with resources.files("eprdating.data").joinpath("conversion_factors.json").open(encoding="utf-8") as fh:
        return json.load(fh)


def available_factor_sets() -> list:
    """Names of the sets of conversion factors, for ``factors=``."""
    return [k for k in _raw_factors() if not k.startswith("_")]


def conversion_factors(key: str = DEFAULT_FACTORS) -> ConversionFactors:
    """Load a published set of conversion factors (see :func:`available_factor_sets`)."""
    raw = _raw_factors()
    if key not in raw or key.startswith("_"):
        raise KeyError(f"unknown factor set {key!r}; available: {available_factor_sets()}")
    table = {
        nuc: {rad: Value(*vals) for rad, vals in rads.items()}
        for nuc, rads in raw[key]["factors"].items()
    }
    return ConversionFactors(key, raw[key]["reference"], table)


#: share of the 230Th+226Ra segment carried by 226Ra (A&A 1998, Table 2 energies:
#: 230Th 4.58 / 0.013 / 0.0014 MeV, 226Ra 4.77 / 0.0038 / 0.0074 MeV for alpha / beta / gamma)
RA226_SHARE_OF_TH230 = {"alpha": 4.77 / (4.58 + 4.77), "beta": 0.0038 / (0.013 + 0.0038),
                        "gamma": 0.0074 / (0.0014 + 0.0074)}


def u_series_split(radiation: str) -> tuple[float, float]:
    """Fractions of the natural-U dose rate emitted before and from 226Ra on.

    "Before" is 238U, 234Th, 234Pa, 234U, 230Th and the 235U chain; "from
    226Ra" is 226Ra, 222Rn and its daughters. Returns ``(pre, post)``.
    """
    from .series import load_partition

    p = load_partition()[radiation]
    share = RA226_SHARE_OF_TH230[radiation]
    post = p["Th230"] * share + p["Rn222"]
    return 1.0 - post, post


def u_disequilibrium_factor(radiation: str, U: float, U_ra226: float | None) -> float:
    """U-equivalent content giving the dose rate of a chain whose 226Ra and
    daughters correspond to ``U_ra226`` ppm while the rest follows ``U``."""
    if U_ra226 is None:
        return U
    pre, post = u_series_split(radiation)
    return U * pre + U_ra226 * post


def matrix_dose_rates(
    U: float = 0.0,
    Th: float = 0.0,
    K: float = 0.0,
    factors: ConversionFactors | None = None,
    U_ra226: float | None = None,
) -> dict[str, float]:
    """Dry infinite-matrix alpha/beta/gamma dose rates (Gy/ka).

    ``U`` and ``Th`` in ppm, ``K`` in %. The Th chain is taken in secular
    equilibrium; so is the U chain unless ``U_ra226`` (226Ra and daughters
    expressed as ppm of U in equilibrium, as measured by gamma spectrometry
    through 214Pb/214Bi) differs from ``U`` (238U).
    """
    cf = factors or conversion_factors()
    out = {}
    for rad in ("alpha", "beta", "gamma"):
        out[rad] = (
            u_disequilibrium_factor(rad, U, U_ra226) * cf.get("U", rad).value
            + Th * cf.get("Th", rad).value
            + K * cf.get("K", rad).value
        )
    return out


def water_correction(rate: float, water: float, radiation: str) -> float:
    """Correct a dry dose rate for water content.

    ``water`` is the ratio mass of water / mass of dry material (e.g. 0.15).
    """
    if water < 0:
        raise ValueError("water content must be >= 0")
    return rate / (1.0 + WATER_COEFF[radiation] * water)


# --------------------------------------------------------------------------
# Cosmic dose rate
# --------------------------------------------------------------------------


@cache
def _fhj_table() -> dict[int, tuple]:
    path = resources.files("eprdating.data").joinpath("cosmic_prescott_hutton_FHJ.csv")
    with path.open(encoding="utf-8") as fh:
        return {int(r["geomag_lat_deg"]): (float(r["F"]), float(r["H"]), float(r["J"])) for r in csv.DictReader(fh)}


def geomagnetic_latitude(lat_deg: float, lon_deg: float) -> float:
    """Geomagnetic latitude (degrees) from geographic coordinates.

    Dipole approximation with the pole at 78.3°N, 291°E, as used by
    Prescott & Hutton (1994) and DRAC.
    """
    p = math.pi / 180
    s = 0.203 * math.cos(p * lat_deg) * math.cos(p * lon_deg - 291 * p) + 0.979 * math.sin(p * lat_deg)
    return math.asin(s) / p


def cosmic_dose_rate_sea_level(depth_m: float, density: float) -> float:
    """Cosmic dose rate at 55°N geomagnetic latitude and sea level (Gy/ka).

    ``depth_m`` is the overburden thickness (m) and ``density`` its mean
    density (g/cm³); their product is the shielding in hg/cm².
    """
    a = depth_m * density  # hg/cm^2
    if a < 1.67:
        return 0.0321 * a**4 - 0.135 * a**3 + 0.221 * a**2 - 0.207 * a + 0.295
    return (6072.0 / (((a + 11.6) ** 1.68 + 75.0) * (a + 212.0))) * math.exp(-0.00055 * a)


def cosmic_dose_rate(
    depth_m: float,
    density: float,
    lat_deg: float,
    lon_deg: float,
    altitude_m: float,
    rel_sigma: float = 0.10,
) -> Value:
    """Cosmic dose rate after Prescott & Hutton (1994), Gy/ka.

    Corrected for altitude and geomagnetic latitude with the F, J, H
    factors of Prescott & Stefan (1982). A 10 % relative uncertainty is
    assigned by default, as is common practice.
    """
    d0 = cosmic_dose_rate_sea_level(depth_m, density)
    lam = round(geomagnetic_latitude(lat_deg, lon_deg))
    F, H, J = _fhj_table()[lam]
    dc = d0 * (F + J * math.exp((altitude_m / 1000.0) / H))
    return Value(dc, dc * rel_sigma)


def cosmic_history(
    depth_m: History,
    density: float,
    lat_deg: float,
    lon_deg: float,
    altitude_m: float,
    rel_sigma: float = 0.10,
) -> History:
    """Cosmic dose-rate history from a burial-depth history (m, ka before present).

    Each segment gets :func:`cosmic_dose_rate` at its depth, with the
    ``rel_sigma`` uncertainty combined in quadrature with that of the depth
    (propagated through the local slope of the depth curve). A gradual burial
    (``History(..., gradual=True)``) gives a gradual cosmic history with the
    mean dose rate of the depths crossed in each interval.
    """
    def rate(d: float) -> float:
        return cosmic_dose_rate(max(d, 0.0), density, lat_deg, lon_deg, altitude_m).value

    out = []
    for d in depth_m.values:
        dc = cosmic_dose_rate(d.value, density, lat_deg, lon_deg, altitude_m, rel_sigma)
        slope = 0.0
        if d.sigma > 0:
            h = max(1e-3, 0.01 * d.sigma)
            lo, hi = max(d.value - h, 0.0), d.value + h
            slope = (rate(hi) - rate(lo)) / (hi - lo)
        out.append(Value(dc.value, math.hypot(dc.sigma, slope * d.sigma)))
    mid = None
    if depth_m.gradual:
        d = depth_m.nominal()
        mid = []
        for a, b in pairwise(d):  # the middle that gives the parabola the mean dose rate of the burial
            mean = float(np.mean([rate(a + (b - a) * (i + 0.5) / 200) for i in range(200)]))
            mid.append(3 * mean / (rate(a) + rate(b)) - 0.5)
    return History(out, depth_m.breaks, gradual=depth_m.gradual, break_errors=depth_m.break_errors, mid_ratio=mid)


# --------------------------------------------------------------------------
# Convenience for a sediment/soil source
# --------------------------------------------------------------------------


def _today(x: ValueLike | History) -> Value:
    """Present-day value of an input that may be a history."""
    return x.values[0] if isinstance(x, History) else as_value(x)


@dataclass
class Sediment:
    """Radionuclide content of a sediment or soil (U, Th in ppm, K in %).

    ``U_ra226``: 226Ra and its daughters as ppm of U in equilibrium, when it
    differs from the 238U content ``U`` (e.g. from gamma spectrometry, 214Pb
    and 214Bi lines vs 234Th and 234mPa). ``None`` means equilibrium.
    ``water`` (mass of water / dry mass), the contents and ``U_ra226`` may be a
    :class:`~eprdating.history.History` when they changed during burial; its
    first value is the present-day one. ``U_ra226=History(...)`` describes a
    radon loss that was not always the same.
    """

    U: ValueLike | History = 0.0
    Th: ValueLike | History = 0.0
    K: ValueLike | History = 0.0
    water: ValueLike | History = 0.0
    U_ra226: ValueLike | History | None = None

    def __post_init__(self) -> None:
        missing = [k for k in ("U", "Th", "K", "water") if getattr(self, k) is None]
        if missing:
            raise ValueError(f"give {', '.join(missing)} of the sediment, 0 if there is none")

    @classmethod
    def from_activity(cls, *, U238: ValueLike | None = None, Ra226: ValueLike | None = None, Th232: ValueLike = 0.0,
                      K40: ValueLike = 0.0, water: ValueLike | History = 0.0) -> Sediment:
        """Sediment from specific activities in Bq/kg of dry mass, the usual
        result of a NORM study::

            Sediment.from_activity(Ra226=(25, 2), Th232=(38, 3), K40=(410, 20), water=0.12)

        With only 226Ra (measured through 214Pb and 214Bi) or only 238U the U
        chain is taken in equilibrium; with both, 226Ra and its daughters
        follow ``Ra226`` and the rest of the chain ``U238``.
        """
        def content(x: ValueLike, element: str) -> Value:
            v = as_value(x)
            return Value(v.value / BQ_PER_KG[element], v.sigma / BQ_PER_KG[element])

        if U238 is None and Ra226 is None:
            u, ra = Value(0.0), None
        elif U238 is None:
            u, ra = content(Ra226, "U"), None
        else:
            u, ra = content(U238, "U"), None if Ra226 is None else content(Ra226, "U")
        return cls(U=u, Th=content(Th232, "Th"), K=content(K40, "K"), water=water, U_ra226=ra)

    def activities(self) -> dict[str, Value]:
        """Specific activities (Bq/kg of dry mass) of 238U, 226Ra, 232Th and 40K, today."""
        ra = self.U if self.U_ra226 is None else self.U_ra226
        out = {}
        for name, x, element in (("U238", self.U, "U"), ("Ra226", ra, "U"), ("Th232", self.Th, "Th"),
                                 ("K40", self.K, "K")):
            v = _today(x)
            out[name] = Value(v.value * BQ_PER_KG[element], v.sigma * BQ_PER_KG[element])
        return out

    def dose_rate(self, radiation: str, factors: ConversionFactors | None = None, values=None) -> float:
        """Wet dose rate for one radiation type, with the present-day water and contents.
        ``values`` overrides the inputs (used by the Monte Carlo engine)."""
        v = values or {k: _today(getattr(self, k)).value for k in ("U", "Th", "K", "water")}
        ura = v.get("U_ra226", None if self.U_ra226 is None else _today(self.U_ra226).value)
        dry = matrix_dose_rates(v["U"], v["Th"], v["K"], factors, U_ra226=ura)[radiation]
        return water_correction(dry, v["water"], radiation)


def samples_from(obj, names, rng: np.random.Generator, n: int) -> dict[str, np.ndarray]:
    """Draw Gaussian samples for the listed attributes of ``obj``."""
    return {k: as_value(getattr(obj, k)).sample(rng, n) for k in names}
