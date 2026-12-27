"""Beta attenuation in planar layers with curves simulated with Geant4.

An alternative to the one-group transport of :mod:`eprdating.onegroup`
(``ToothLayers(transport="geant4")``). One-group theory replaces the spectrum
of an emitter by electrons of its mean energy, which move in two directions.
Here every segment of the decay chains has curves simulated with Geant4 for
the full spectra: the dose at each depth of the enamel from a source in the
medium beside it, and what a source in the enamel itself misses near that
boundary (``tools/beta_kernels.py``, ``tests/validation/geant4``).

A source layer of finite thickness is a half-space minus the half-space that
starts at its far side, and the layers in between count as the thickness of
enamel that attenuates the same (the ratio is that of the one-group theory).
The curves were simulated for silica and for the default dentine; the dose of
other compositions changes only through their stopping power. The tests compare the result with simulations
of whole teeth and with DosiVox.
"""

from __future__ import annotations

import functools
import json
import math
from importlib import resources

import numpy as np
from scipy.interpolate import PchipInterpolator

#: energy (MeV) of the coefficients that convert the materials; their ratios hardly depend on it
E_RATIO = 0.5


@functools.lru_cache(maxsize=1)
def _curves() -> tuple[float, dict]:
    """Last depth, and ``{(medium, side, segment): integral from the boundary}``."""
    data = json.loads(resources.files("eprdating.data").joinpath("beta_kernels.json").read_text(encoding="utf-8"))
    x = np.array(data["x_g_cm2"])
    return float(x[-1]), {(m, side, seg): PchipInterpolator(x, y) for m in ("silica", "dentine")
                          for side in ("in", "out") for seg, y in data[m][side].items()}


def _mean(medium: str, side: str, segment: str, a: float, b: float) -> float:
    """Mean between the depths ``a`` and ``b`` (0 beyond the last one)."""
    top, curves = _curves()
    P = curves[medium, side, segment]
    return float(P(min(b, top)) - P(min(a, top))) / (b - a)


def segment_fraction(layers, target: int, z0: float, z1: float, segment: str) -> float:
    """Mean dose between the mass depths ``z0`` and ``z1`` of the layer
    ``target`` (enamel) over the infinite-matrix dose of the source, for a
    segment ("U238", "U234", "Th230", "Rn222", "U235", "Pa231", "Th", "K").

    ``layers`` as in :func:`eprdating.onegroup.solve_fluence`: the first and
    the last are the sediment."""
    from .onegroup import DENTINE, HYDROXYAPATITE, SILICA

    if z1 <= z0:
        raise ValueError("empty averaging interval")
    stop = lambda m: m.coefficients(E_RATIO)[0]

    def attenuation(m):
        """Of the one-group theory: it joins stopping and scattering."""
        a, s = m.coefficients(E_RATIO)
        return math.sqrt(a * (a + s))

    medium = ["silica" if i in (0, len(layers) - 1) else "dentine" for i in range(len(layers))]
    simulated = {"silica": stop(SILICA), "dentine": stop(DENTINE)}
    s = [attenuation(L.material) / attenuation(HYDROXYAPATITE) for L in layers]
    st = s[target]
    a, b, T = z0 * st, z1 * st, layers[target].thickness * st
    total = layers[target].source
    for side, (lo, hi) in ((range(target - 1, -1, -1), (a, b)), (range(target + 1, len(layers)), (T - b, T - a))):
        total -= layers[target].source * _mean(medium[side[0]], "out", segment, lo, hi)
        for i in side:  # outwards; lo, hi: distance from the averaged zone to the near face of the layer
            t = layers[i].thickness * s[i]
            if layers[i].source:
                far = 0.0 if math.isinf(t) else _mean(medium[i], "in", segment, lo + t, hi + t)
                k = simulated[medium[i]] / stop(layers[i].material) * stop(layers[target].material) / stop(HYDROXYAPATITE)
                total += layers[i].source * k * (_mean(medium[i], "in", segment, lo, hi) - far)
            lo, hi = lo + t, hi + t
    return total


__all__ = ["segment_fraction"]
