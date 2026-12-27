"""Beta attenuation against Geant4 and DosiVox (see GEANT4_FINDINGS.md)."""

import json
from pathlib import Path

import pytest

from eprdating import ToothLayers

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
        assert geo.chain_fraction(case["source"], seg) == pytest.approx(case["fraction"][seg], rel=0.055), seg


@pytest.mark.parametrize("case", DATA["dosivox"], ids=name)
def test_curves_against_dosivox(case):
    geo = geometry(case, "geant4")
    for chain, want in case["fraction"].items():
        # DosiVox's 40K spectrum is softer than that of the tables (mean 0.51 against 0.56 MeV)
        tolerance = 0.05 if chain != "K" else 0.12
        assert geo.chain_fraction(case["source"], chain) == pytest.approx(want, rel=tolerance), chain


@pytest.mark.parametrize("case", [c for c in DATA["dosivox"] if "U" in c["fraction"]], ids=name)
def test_one_group_against_dosivox(case):
    """The one-group theory gives more beta dose from outside the enamel and less from inside."""
    ratio = geometry(case, "one-group").chain_fraction(case["source"], "U") / case["fraction"]["U"]
    assert (0.9 < ratio < 1) if case["source"] == "enamel" else (1 < ratio < 1.15)
