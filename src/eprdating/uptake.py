"""Uranium-uptake models for dental tissues.

The US model (Grün et al. 1988) describes the U content of a tissue at time
``t`` after burial (``0 <= t <= T``, with ``T`` the age) as

    U(t) = U_m * (t / T) ** (p + 1),       p >= -1

where ``U_m`` is the U concentration measured today. Special cases:

* ``p = -1``  early uptake (EU): all U present since burial.
* ``p =  0``  linear uptake (LU).
* ``p >  0``  increasingly recent uptake.

The AU model (:class:`AUModel`, Shao et al. 2012) also admits uranium that
leaves the tissue.

Uptake only affects the *U-derived* dose-rate contributions of the tissue
(alpha and beta of enamel, beta of dentine); sediment gamma and cosmic
contributions are taken as constant.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.integrate import quad


@dataclass(frozen=True)
class USModel:
    """Uptake following ``(t/T)**(p+1)``; ``p=-1`` is EU (:func:`EarlyUptake`),
    ``p=0`` is LU (:func:`LinearUptake`)."""

    p: float = 0.0

    def __post_init__(self) -> None:
        if self.p < -1:
            raise ValueError("p must be >= -1")

    @property
    def is_early(self) -> bool:
        return self.p == -1

    def fraction(self, t, T: float):
        """U(t)/U_m at time ``t`` after burial for a sample of age ``T``."""
        x = np.clip(np.asarray(t, float) / T, 0.0, 1.0)
        return x ** (self.p + 1)

    def accumulated(self, T: float, G=None) -> float:
        """Dose accumulated over ``T`` per unit present-day dose rate.

        ``G(tau)`` is the time-integrated activity ratio of U that has been in
        the tissue for a time ``tau`` (``G(tau) = tau`` in secular
        equilibrium, see :mod:`eprdating.series`). The result is

            A(T) = ∫ G(T - t') dU(t')/U_m

        which reduces to ``T / (p + 2)`` in equilibrium.
        """
        if G is None:
            return T / (self.p + 2.0)
        if self.is_early:
            return float(G(T))
        # dU/U_m = (p+1) x**p dx with x = t'/T; algebraic weight handles x**p
        val, _ = quad(lambda x: G(T * (1.0 - x)), 0.0, 1.0, weight="alg", wvar=(self.p, 0.0), limit=200)
        return (self.p + 1.0) * val


@dataclass(frozen=True)
class AUModel:
    """Accelerating uptake (Shao et al. 2012): the uptake rate changes
    linearly with time, ``dU/dt = f (1 + n t)``, with t in ka since burial, so

        U(t) = U_m (t + n t²/2) / (T + n T²/2),       n > -2 / T

    ``n`` (1/ka) is the acceleration over the initial rate. ``n = 0`` is linear
    uptake and ``n = -1/T`` an uptake that has just stopped. Below it the
    uranium leaves the tissue from ``t = -1/n`` on, and leaves its 230Th
    behind.
    """

    n: float = 0.0

    def _norm(self, T: float) -> float:
        norm = T + self.n * T * T / 2.0
        if norm <= 0:
            raise ValueError(f"n = {self.n:.4g} /ka leaves no uranium after {T:.4g} ka (n must be above -2/T)")
        return norm

    @property
    def leaching_from(self) -> float | None:
        """Time after burial (ka) at which uranium starts to leave the tissue."""
        return -1.0 / self.n if self.n < 0 else None

    def fraction(self, t, T: float):
        """U(t)/U_m at time ``t`` after burial for a sample of age ``T``."""
        x = np.clip(np.asarray(t, float), 0.0, T)
        return (x + self.n * x * x / 2.0) / self._norm(T)

    def mean(self, f, T: float) -> float:
        """Average of ``f(τ)`` over the uranium that came in, less that which left."""
        val, _ = quad(lambda x: f(T * (1.0 - x)) * (1.0 + self.n * T * x), 0.0, 1.0, limit=200)
        return val * T / self._norm(T)

    def mean_decay(self, lam: float, T: float) -> float:
        """:meth:`mean` of ``exp(-lam τ)``, in closed form."""
        e = -np.expm1(-lam * T) / lam
        return float((e + self.n * (T - e) / lam) / self._norm(T))

    def accumulated(self, T: float, G=None) -> float:
        """Dose accumulated over ``T`` per unit present-day dose rate; see
        :meth:`USModel.accumulated`."""
        if G is None:
            nT = self.n * T
            self._norm(T)
            return T * (3.0 + nT) / (3.0 * (2.0 + nT))
        return self.mean(G, T)


def EarlyUptake() -> USModel:
    """All the uranium in the tissue since the burial (EU, p = -1)."""
    return USModel(-1.0)


def LinearUptake() -> USModel:
    """Uranium that entered steadily, from none to today's (LU, p = 0)."""
    return USModel(0.0)


@dataclass(frozen=True)
class DelayedUptake:
    """All U taken up at once ``t_uptake`` ka before present (none before).

    Used by the CSUS-ESR model (Grün 2000), where ``t_uptake`` is the
    closed-system U-series age of the tissue. For a sample older than
    ``t_uptake`` the tissue delivers dose only during its last ``t_uptake``.
    """

    t_uptake: float

    def __post_init__(self) -> None:
        if self.t_uptake < 0:
            raise ValueError("t_uptake must be >= 0")

    def fraction(self, t, T: float):
        """U(t)/U_m at time ``t`` after burial for a sample of age ``T``."""
        return (np.asarray(t, float) >= T - self.t_uptake).astype(float)

    def accumulated(self, T: float, G=None) -> float:
        tau = min(self.t_uptake, T)
        return float(tau if G is None else G(tau))
