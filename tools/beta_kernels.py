"""Beta attenuation curves from Geant4: src/eprdating/data/beta_kernels.json.

    python tools/beta_kernels.py BOUNDARIES DECAYS

BOUNDARIES holds the files written by ``interface`` (``silica_outside_0.3.csv``,
``dentine_enamel_1.0.csv``...) and DECAYS those of ``decay_electrons``
(``Bi-214.csv``...), both programs in ``tests/validation/geant4``. The
response to electrons of one energy is folded with the full spectrum of each
emitter, and the emitters of a segment are added with the energies of Adamiec
& Aitken (1998) that the package uses. Three spectra (``SCALED``) are scaled to
the mean energy of those tables.

For each medium beside the enamel and each segment the file has, as integrals
from the boundary to a mass depth x in the enamel:

* ``in``: dose from the source in the medium, over the dose deep inside it;
* ``out``: what a source in the enamel misses near the boundary, relative to
  the dose deep inside the enamel.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

from eprdating.onegroup import K40_EMITTERS, TH232_EMITTERS, U235_EMITTERS, U238_EMITTERS

OUT = Path(__file__).resolve().parent.parent / "src" / "eprdating" / "data" / "beta_kernels.json"
MEDIA = ("silica", "dentine")
#: depths of the table, g/cm2
X = np.concatenate([[0.0], np.geomspace(2e-4, 1.8, 70)])


class Response:
    """Integrated dose near a boundary for electrons of one energy."""

    def __init__(self, folder: Path, medium: str, source: str) -> None:
        def rows(kind):
            r = [np.array([float(v) for v in p.read_text().strip().split(",")])
                 for p in folder.glob(f"{medium}_{kind}_*.csv")]
            return sorted(r, key=lambda q: q[0])

        out = rows("enamel")
        n = out[0].size - 3
        self.u = np.linspace(0, 1, n + 1)
        # bremsstrahlung absorbed far away: missing even deep inside the source
        lost = np.array([(r[-1] - r[2 + int(0.85 * n)]) / (0.15 + 1e-12) for r in out])
        E = np.array([r[0] for r in out])
        lost = np.clip(np.polyval(np.polyfit(E, lost, 1), E), 0, None)  # a smooth function of the energy
        self.lost = lost
        chosen = rows("outside") if source == "in" else out
        self.E, self.reach = E, np.array([r[1] for r in out])
        P = np.array([r[2:] for r in chosen])
        self.P = P / (1 - lost)[:, None] if source == "in" else (P - lost[:, None] * self.u) / (1 - lost)[:, None]

    def __call__(self, E: float, x: np.ndarray) -> np.ndarray:
        E = float(np.clip(E, self.E[0], self.E[-1]))
        lnE = np.log(self.E)
        reach = np.exp(np.interp(np.log(E), lnE, np.log(self.reach)))
        i = min(max(int(np.searchsorted(self.E, E)) - 1, 0), self.E.size - 2)
        t = (np.log(E) - lnE[i]) / (lnE[i + 1] - lnE[i])
        return reach * np.interp(x / reach, self.u, (1 - t) * self.P[i] + t * self.P[i + 1])


#: nearly pure beta emitters whose spectrum in Geant4 has a mean energy far from that of the tables (40K 5 % above,
#: 211Pb and 207Tl 23 % below); value: decays per decay of the chain. The other main emitters agree within 1-4 %, and
#: 228Ac has 10 % more energy because of its conversion electrons.
SCALED = {"K-40": 1.0, "Pb-211": 1.0, "Tl-207": 0.997}


def spectrum(folder: Path, emitter) -> tuple[np.ndarray, np.ndarray]:
    """Energies (MeV) and electrons per decay of an emitter."""
    s = np.loadtxt(folder / f"{emitter.name}.csv", delimiter=",", skiprows=1, ndmin=2)
    E, n = s[s[:, 1] > 0].T
    if emitter.name in SCALED:
        E = E * emitter.weight / (SCALED[emitter.name] * (E * n).sum())
    return E, n


def fold(response, spec: tuple[np.ndarray, np.ndarray], x) -> np.ndarray:
    """Mean of ``response(E, x)`` over a spectrum, weighted with the energy."""
    E, n = spec
    w = E * n
    return sum(wi * response(e, x) for e, wi in zip(E, w, strict=True)) / w.sum()


def build(boundaries: Path, decays: Path, x: np.ndarray = X) -> dict:
    out = {}
    for medium in MEDIA:
        out[medium] = {}
        for source in ("in", "out"):
            r = Response(boundaries, medium, source)
            curves = {}
            for seg, emitters in {**U238_EMITTERS, **U235_EMITTERS, "Th": TH232_EMITTERS, "K": K40_EMITTERS}.items():
                total = sum(e.weight for e in emitters)
                curves[seg] = sum(e.weight * fold(r, spectrum(decays, e), x) for e in emitters) / total
            out[medium][source] = curves
    return out


if __name__ == "__main__":
    curves = build(Path(sys.argv[1]), Path(sys.argv[2]))
    head = {
        "about": "Beta dose in enamel (hydroxyapatite) beside another medium, integrated from the boundary to a mass "
                 "depth x, for each segment. in: source in the medium, over the dose deep inside it; out: what a "
                 "source in the enamel misses. Geant4 11.3.2, made with tools/beta_kernels.py.",
        "x_g_cm2": [float(f"{v:.5g}") for v in X],
    }
    lines = [f' "{m}": {{"{s}": {{\n' + ",\n".join(
        f'  "{k}": ' + json.dumps([float(f"{v:.5g}") for v in c], separators=(",", ":")) for k, c in d.items()) + "}}"
        for m, sides in curves.items() for s, d in sides.items()]
    # {"silica": {"in": …}} and {"silica": {"out": …}} are written as one object per medium
    body = ",\n".join(a[:-1] + ",\n" + b.split("{", 1)[1] for a, b in zip(lines[::2], lines[1::2], strict=True))
    text = json.dumps(head, ensure_ascii=False)[:-1] + ",\n" + body + "\n}\n"
    json.loads(text)
    OUT.write_text(text, encoding="utf-8")
    print(OUT, OUT.stat().st_size, "bytes")
