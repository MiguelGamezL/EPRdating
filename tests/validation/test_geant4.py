"""Beta attenuation and alpha escape against Geant4 and DosiVox (see GEANT4_FINDINGS.md)."""

import json
from pathlib import Path

import pytest

from eprdating import ToothLayers
from eprdating.alpha import alpha_range, surface_fraction
from eprdating.onegroup import DENTINE, HYDROXYAPATITE, SILICA

DATA = json.loads((Path(__file__).parent / "geant4" / "results.json").read_text(encoding="utf-8"))
CHAINS = ("U", "Th", "K")


def geometry(case, transport):
    um = case.get("removed_um", 0)
    return ToothLayers(enamel_um=case["enamel_um"], dentine_um=case.get("dentine_um", 2000), strip_outer_um=um,
                       strip_inner_um=um, sediment_water=case.get("sediment_water", 0), transport=transport)


def name(case):
    return "-".join(str(v) for k, v in case.items() if k != "fraction")


@pytest.mark.parametrize("case", DATA["teeth"], ids=name)
def test_curves_against_whole_teeth(case):
    geo = geometry(case, "geant4")
    for seg in ("U238", "Rn222", "Th", "K"):  # the others hardly leave their layer
        assert geo.chain_fraction(case["source"], seg) == pytest.approx(case["fraction"][seg], rel=0.04), seg


@pytest.mark.parametrize("case", DATA["dosivox"], ids=name)
def test_curves_against_dosivox(case):
    geo = geometry(case, "geant4")
    for chain, want in case["fraction"].items():
        # DosiVox's 40K spectrum is softer than that of the tables (mean 0.51 against 0.56 MeV)
        tolerance = 0.02 if chain != "K" else 0.04
        assert geo.chain_fraction(case["source"], chain) == pytest.approx(want, rel=tolerance), chain


@pytest.mark.parametrize("case", [c for c in DATA["dosivox"] if "U" in c["fraction"]], ids=name)
def test_one_group_against_dosivox(case):
    """The one-group theory gives more beta dose from outside the enamel and less from inside."""
    ratio = geometry(case, "one-group").chain_fraction(case["source"], "U") / case["fraction"]["U"]
    assert (0.92 < ratio < 1) if case["source"] == "enamel" else (1.04 < ratio < 1.12)


@pytest.mark.parametrize("case", [c for c in DATA["curved_teeth"] if c["radius_mm"] < 50], ids=name)
def test_curvature_of_the_tooth(case):
    """The dose from outside the enamel changes by the radius of the surface it crosses over the mean radius."""
    plane = next(c for c in DATA["curved_teeth"] if c["radius_mm"] == 50 and c["source"] == case["source"]
                 and c["removed_um"] == case["removed_um"])
    um = case["removed_um"]
    factor = lambda r: ToothLayers(1000, radius_mm=r, strip_outer_um=um, strip_inner_um=um).curvature(case["source"])
    for seg in ("U238", "Rn222", "Th", "K"):
        simulated = case["fraction"][seg] / plane["fraction"][seg]
        assert factor(case["radius_mm"]) / factor(50) == pytest.approx(simulated, rel=0.055 if case["radius_mm"] == 3 else 0.03), seg


@pytest.mark.parametrize("case", DATA["alpha_exchange"], ids=lambda c: f"{c['source']}-{c['energy_MeV']}")
def test_alpha_escape(case):
    """Alpha dose lost through a surface, or received from beyond it, by the length of the tracks."""
    E, medium = case["energy_MeV"], {"enamel": HYDROXYAPATITE, "silica": SILICA, "dentine": DENTINE}[case["source"]]
    um = alpha_range(E) / 3 * 1e4
    assert um == pytest.approx(case["range_um"], rel=0.02)
    exchange = 200 * surface_fraction(0, 200, um) * alpha_range(E, medium) / alpha_range(E)
    # the loss of the enamel is a small difference in the simulation: it carries more statistical error
    assert exchange == pytest.approx(case["track_um"], rel=0.10 if case["source"] == "enamel" else 0.04)
    assert case["energy_um"] > 0.98 * case["track_um"]  # what escapes is the end of the track, the densest part
