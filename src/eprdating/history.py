"""Histories of environmental parameters: values that changed during burial.

The burial environment of a sample need not stay as it is today: a wetter
period raises the sediment water and lowers the external dose rate, erosion
or deposition changes the overburden and so the cosmic dose rate, and radon
escapes more or less. A :class:`History` gives one parameter from the present
backwards in time, in ka before present::

    # 10 % water today and back to 12 ± 2 ka, 25 % from there to 60 ka, 15 % before
    water = History([(0.10, 0.03), (0.25, 0.05), (0.15, 0.05)], breaks=[(12, 2), 60])

    # 10 % today, rising steadily to 25 % at 12 ka and falling to 15 % at 60 ka
    water = History([(0.10, 0.03), (0.25, 0.05), (0.15, 0.05)], breaks=[(12, 2), 60], gradual=True)

The last value holds back to any age. In the Monte Carlo every value and every
date with an error is sampled independently; two histories that change at the
same date (same value and error) share it, as the effects of one event do.

Histories are accepted for the contents and water of the
:class:`~eprdating.Sediment`, its 226Ra (``U_ra226``: radon that escaped more
or less in the past) and the cosmic and gamma dose rates of a
:class:`~eprdating.ToothSample`, and for the sediment of a
:class:`~eprdating.ClaySample`. :func:`eprdating.dose_rate.cosmic_history`
turns a burial-depth history into a cosmic dose-rate history. The dental
tissues keep their present-day water.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from itertools import pairwise

import numpy as np

from ._types import Value, ValueLike, as_value

#: steps that stand for each gradual change; their rates are the exact means of
#: a parabola through the rates at both ends and in the middle
_STEPS = 12


@dataclass(frozen=True, init=False)
class History:
    """History of a parameter, in ka before present.

    ``values[0]`` is today's. By default the parameter is constant between
    two changes, so ``values[0]`` holds back to ``breaks[0]``, ``values[i]`` between
    ``breaks[i-1]`` and ``breaks[i]``, and the last value before the last
    break. With ``gradual=True`` it goes in a straight line from one value to
    the next: ``values[i]`` is the value at ``breaks[i-1]``, and the last one
    holds before.

    breaks : dates (ka before present), each a number or ``(date, error)``.
    mid_ratio : for a gradual history that is not straight, the value half-way
        through each change over the mean of its two ends.
    """

    values: tuple[Value, ...]
    breaks: tuple[float, ...]
    break_errors: tuple[float, ...]
    gradual: bool
    mid_ratio: tuple[float, ...] | None

    def __init__(self, values: Sequence[ValueLike], breaks: Sequence[ValueLike] = (), *, gradual: bool = False,
                 break_errors: Sequence[float] | None = None, mid_ratio: Sequence[float] | None = None) -> None:
        vals = tuple(as_value(x) for x in values)
        dates = [as_value(b) for b in breaks]
        brk = tuple(b.value for b in dates)
        err = tuple(b.sigma for b in dates) if break_errors is None else tuple(float(e) for e in break_errors)
        if len(vals) != len(brk) + 1:
            raise ValueError(f"a history with {len(brk)} breaks needs {len(brk) + 1} values, got {len(vals)}")
        if any(b <= 0 or not math.isfinite(b) for b in brk) or any(b2 <= b1 for b1, b2 in pairwise(brk)):
            raise ValueError("breaks must be positive and strictly increasing (ka before present)")
        if len(err) != len(brk) or any(not e >= 0 for e in err):
            raise ValueError("every break needs one error, not negative")
        if mid_ratio is not None and (not gradual or len(mid_ratio) != len(brk)):
            raise ValueError("mid_ratio is one number for each change of a gradual history")
        for name, x in (("values", vals), ("breaks", brk), ("break_errors", err), ("gradual", bool(gradual)),
                        ("mid_ratio", None if mid_ratio is None else tuple(float(m) for m in mid_ratio))):
            object.__setattr__(self, name, x)

    @classmethod
    def constant(cls, value: ValueLike) -> History:
        return cls([value])

    def __len__(self) -> int:
        return len(self.values)

    def nominal(self) -> list[float]:
        return [v.value for v in self.values]

    def sample(self, rng: np.random.Generator, n: int) -> list[np.ndarray]:
        """``n`` draws of every value, sampled independently."""
        return [v.sample(rng, n) for v in self.values]

    def at(self, t: float) -> float:
        """Nominal value at ``t`` ka before present."""
        if self.gradual and self.breaks:
            i = int(np.searchsorted(self.breaks, t, side="right"))
            if i < len(self.breaks):
                lo = self.breaks[i - 1] if i else 0.0
                x = (t - lo) / (self.breaks[i] - lo)
                a, b = self.values[i].value, self.values[i + 1].value
                return _between(a, b, x, 1.0 if self.mid_ratio is None else self.mid_ratio[i])
            return self.values[-1].value
        return self.nominal()[int(np.searchsorted(self.breaks, t, side="right"))]

    def mean(self, T: float) -> float:
        """Time-weighted nominal mean over the last ``T`` ka."""
        env = Environment({"x": self})
        return integrate(*env.profile(env.nominal(), ("x",), lambda e: e["x"]), T) / T


def _between(a: float, b: float, x: float, mid_ratio: float = 1.0) -> float:
    """Value at a fraction ``x`` of the way from ``a`` to ``b``: a straight
    line, bent by ``mid_ratio``."""
    return a + (b - a) * x + 4.0 * x * (1.0 - x) * (mid_ratio - 1.0) * (a + b) / 2.0


def integrate(breaks: Sequence[float], rates: Sequence[float], T: float,
              G: Callable[[float], float] | None = None) -> float:
    """∫_0^T of a piecewise-constant function (``rates`` between ``breaks``),
    weighted in time by the derivative of ``G`` if given."""
    total, lo = 0.0, 0.0
    for r, hi in zip(rates, (*breaks, math.inf), strict=True):
        if T <= lo:
            break
        end = min(T, hi)
        total += r * ((end - lo) if G is None else (G(end) - G(lo)))
        lo = hi
    return total


class Environment:
    """Inputs of a sample that may be histories, by key.

    In the value dicts of a sample a history of key ``k`` gives ``k#i`` for
    each of its values, ``k`` for today's, and ``change#j`` for the dates.
    """

    def __init__(self, inputs: Mapping[str, ValueLike | History | None]) -> None:
        self.inputs = {k: x for k, x in inputs.items() if x is not None}
        self.histories = {k: x for k, x in self.inputs.items() if isinstance(x, History)}
        self.dates: list[Value] = []
        self._index: dict[str, list[int]] = {}
        for k, h in self.histories.items():
            self._index[k] = []
            for b, e in zip(h.breaks, h.break_errors, strict=True):
                date = Value(b, e)
                if date not in self.dates:
                    self.dates.append(date)
                self._index[k].append(self.dates.index(date))

    def nominal(self) -> dict[str, float]:
        v = {}
        for k, x in self.inputs.items():
            if isinstance(x, History):
                v.update({f"{k}#{i}": q for i, q in enumerate(x.nominal())})
                v[k] = v[f"{k}#0"]
            else:
                v[k] = as_value(x).value
        v.update({f"change#{j}": d.value for j, d in enumerate(self.dates)})
        return v

    def sample(self, rng: np.random.Generator, n: int) -> dict[str, np.ndarray]:
        s = {}
        for k, x in self.inputs.items():
            if isinstance(x, History):
                s.update({f"{k}#{i}": a for i, a in enumerate(x.sample(rng, n))})
                s[k] = s[f"{k}#0"]
            else:
                s[k] = as_value(x).sample(rng, n)
        s.update({f"change#{j}": d.sample(rng, n) if d.sigma > 0 else np.full(n, d.value)
                  for j, d in enumerate(self.dates)})
        return s

    def sigmas(self) -> dict[str, float]:
        s = {}
        for k, x in self.inputs.items():
            if isinstance(x, History):
                s.update({f"{k}#{i}": q.sigma for i, q in enumerate(x.values)})
            else:
                s[k] = as_value(x).sigma
        s.update({f"change#{j}": d.sigma for j, d in enumerate(self.dates)})
        return s

    def _dates(self, k: str, v: Mapping[str, float]) -> list[float]:
        return sorted(max(v[f"change#{j}"], 1e-6) for j in self._index[k])

    def _value(self, k: str, v: Mapping[str, float], dates: Sequence[float], t: float) -> float:
        h = self.histories[k]
        i = int(np.searchsorted(dates, t, side="right"))
        if not h.gradual or i == len(dates):
            return v[f"{k}#{i}"]
        lo = dates[i - 1] if i else 0.0
        x = (t - lo) / (dates[i] - lo) if dates[i] > lo else 0.0
        return _between(v[f"{k}#{i}"], v[f"{k}#{i + 1}"], x, 1.0 if h.mid_ratio is None else h.mid_ratio[i])

    def profile(self, v: Mapping[str, float], keys: Sequence[str], rate: Callable[[dict[str, float]], float]
                ) -> tuple[tuple[float, ...], list[float]]:
        """``(breaks, rates)`` of a dose rate that depends on the inputs
        ``keys``, following their histories. ``rate`` gets the values of
        ``keys`` at one moment."""
        fixed = {k: v[k] for k in keys if k not in self.histories and k in v}
        moving = {k: self._dates(k, v) for k in keys if k in self.histories}
        cuts = sorted({b for d in moving.values() for b in d})

        def at(t: float) -> float:
            return rate({**fixed, **{k: self._value(k, v, d, t) for k, d in moving.items()}})

        breaks: list[float] = []
        rates: list[float] = []
        lo = 0.0
        for hi in cuts:
            if any(self.histories[k].gradual and hi <= d[-1] for k, d in moving.items() if d):
                eps = 1e-9 * (hi - lo)
                a, m, b = at(lo + eps), at((lo + hi) / 2), at(hi - eps)
                c2, c1 = 2 * (a + b - 2 * m), 4 * m - 3 * a - b
                for j in range(_STEPS):
                    x0, x1 = j / _STEPS, (j + 1) / _STEPS
                    rates.append(a + c1 * (x0 + x1) / 2 + c2 * (x0 * x0 + x0 * x1 + x1 * x1) / 3)
                    breaks.append(lo + (hi - lo) * x1)
            else:
                rates.append(at((lo + hi) / 2))
                breaks.append(hi)
            lo = hi
        rates.append(at(lo + 1.0 if cuts else 0.0))
        return tuple(breaks), rates


__all__ = ["Environment", "History", "integrate"]
