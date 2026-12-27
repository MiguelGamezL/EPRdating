"""Figure of the beta attenuation check: docs/img/beta_check.png.

    python tools/plot_beta_check.py

Dose in the enamel over the infinite-matrix dose of the source, against the
thickness of the enamel: the two options of ToothLayers and the simulations of
tests/validation/geant4/results.json.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from eprdating import ToothLayers
from eprdating.onegroup import _NATURAL_U
from eprdating.plot import CATEGORICAL, GRID, INK, INK_2, SURFACE

ROOT = Path(__file__).resolve().parents[1]
DATA = json.loads((ROOT / "tests" / "validation" / "geant4" / "results.json").read_text(encoding="utf-8"))
W = {s: k * sum(e.weight for e in em) for segs, k in _NATURAL_U for s, em in segs.items()}


def uranium(f: dict) -> float:
    return sum(W[s] * f[s] for s in W) / sum(W.values())


def main(out=ROOT / "docs" / "img" / "beta_check.png"):
    fig, axes = plt.subplots(1, 3, figsize=(10.2, 3.5), facecolor=SURFACE)
    um = np.linspace(250, 2100, 60)
    for ax, source in zip(axes, ("dentine", "sediment", "enamel"), strict=True):
        ax.set_facecolor(SURFACE)
        for transport, color, label in (("one-group", CATEGORICAL[1], "One-group theory"),
                                        ("geant4", CATEGORICAL[0], "Curves from Geant4")):
            y = [ToothLayers(enamel_um=t, transport=transport).chain_fraction(source, "U") for t in um]
            ax.plot(um, y, color=color, lw=2, label=label)
        teeth = [c for c in DATA["teeth"] if c["source"] == source and c["removed_um"] == 0 and c["dentine_um"] == 2000
                 and c["sediment_water"] == 0]
        ax.plot([c["enamel_um"] for c in teeth], [uranium(c["fraction"]) for c in teeth], "s", ms=8, mfc="none", mec=INK,
                mew=1.4, label="Geant4, whole tooth")
        dv = [c for c in DATA["dosivox"] if c["source"] == source and "U" in c["fraction"]]
        ax.plot([c["enamel_um"] for c in dv], [c["fraction"]["U"] for c in dv], "o", ms=5, color=INK, label="DosiVox")
        ax.set_title(f"U in the {source}", loc="left", fontsize=11, color=INK)
        ax.set_xlabel("Enamel thickness (µm)", color=INK_2)
        ax.set_xticks([500, 1000, 1500, 2000])
        ax.set_ylim(0, None)
        ax.grid(axis="y", color=GRID, lw=0.7)
        ax.tick_params(colors=INK_2, length=0)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        for s in ("left", "bottom"):
            ax.spines[s].set_color(GRID)
    axes[0].set_ylabel("Beta dose / infinite-matrix dose", color=INK_2)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=4, frameon=False, fontsize=9.5, labelcolor=INK)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    fig.savefig(out, dpi=130, facecolor=SURFACE)
    print(out)


if __name__ == "__main__":
    main()
