"""Beta attenuation with the curves simulated with Geant4."""

import json
from dataclasses import replace

import numpy as np
import pytest

from eprdating import Sediment, ToothLayers, ToothSample, load_record, save_record
from eprdating.betakernel import _curves
from eprdating.onegroup import CALCITE

SEGMENTS = ("U238", "U234", "Th230", "Rn222", "U235", "Pa231", "Th", "K")


def geo(**kw):
    return ToothLayers(**{"enamel_um": 1000, "dentine_um": 2000, "transport": "geant4", **kw})


def test_curves_are_physical():
    top, curves = _curves()
    x = np.linspace(0, top, 400)
    assert len(curves) == 2 * 2 * len(SEGMENTS)
    for key, P in curves.items():
        dose = np.diff(P(x)) / np.diff(x)
        assert P(0) == 0, key
        assert dose.max() < 0.6, key  # at most about half of the dose at the boundary
        assert dose.min() > -0.01, key
        assert dose[-1] == pytest.approx(0, abs=0.003), key


@pytest.mark.parametrize("chain", ["U", "Th", "K"])
def test_the_three_sources_add_up(chain):
    # with the same activity everywhere the enamel is in an infinite matrix, but for the
    # different stopping powers of the media (a few %)
    for um in (300, 1000, 3000):
        total = sum(geo(enamel_um=um).chain_fraction(s, chain) for s in ("enamel", "dentine", "sediment"))
        assert total == pytest.approx(1, abs=0.06)


def test_limits():
    assert geo(enamel_um=50_000).chain_fraction("enamel", "U") == pytest.approx(1, abs=0.01)
    assert geo(enamel_um=50_000).chain_fraction("sediment", "U") < 0.01
    both = geo(dentine_um=0).chain_fraction("sediment", "K")
    one = geo(dentine_um=20_000).chain_fraction("sediment", "K")
    assert both == pytest.approx(2 * one, rel=0.02)
    thin, thick = (geo(dentine_um=t).chain_fraction("dentine", "U") for t in (300, 5000))
    assert 0 < thin < thick


def test_layers_split_as_they_should():
    a = geo()
    assert a.chain_fraction("sediment", "Th") == pytest.approx(
        a.chain_fraction("sediment_outer", "Th") + a.chain_fraction("sediment_inner", "Th"))
    # cementum takes the place of the sediment it stops
    c = geo(cementum_um=1000)
    assert c.chain_fraction("sediment", "U") < a.chain_fraction("sediment", "U")
    assert c.chain_fraction("cementum", "U") > 0
    # removing the surface lowers what comes from outside
    s = geo(strip_outer_um=100, strip_inner_um=100)
    assert s.chain_fraction("dentine", "U") < a.chain_fraction("dentine", "U")
    assert s.chain_fraction("enamel", "U") > a.chain_fraction("enamel", "U")


def test_other_materials_only_by_their_stopping_power():
    a, b = geo(), geo(sediment=CALCITE)
    assert b.chain_fraction("sediment", "K") == pytest.approx(a.chain_fraction("sediment", "K"), rel=0.02)


def test_wrong_options():
    with pytest.raises(ValueError, match="transport"):
        ToothLayers(enamel_um=1000, transport="magic")
    with pytest.raises(ValueError, match="unknown chain"):
        geo().chain_fraction("enamel", "Ra")


def test_a_changed_geometry_forgets_its_factors():
    for transport in ("one-group", "geant4"):
        a = geo(transport=transport)
        old = a.chain_fraction("dentine", "U")
        fresh = geo(transport=transport, enamel_um=300).chain_fraction("dentine", "U")
        assert replace(a, enamel_um=300).chain_fraction("dentine", "U") == fresh
        a.enamel_um = 300
        assert a.chain_fraction("dentine", "U") == fresh != old
    t = ToothSample(De=60, enamel_U=0.5, dentine_U=20, cosmic=0.2, sediment=Sediment(U=2, Th=6, K=1),
                    beta=ToothLayers(enamel_um=1000))
    before = t.age().age
    t.beta.transport = "geant4"
    assert t.age().age > 1.005 * before


def test_in_an_age(tmp_path):
    t = ToothSample(De=(60, 3), enamel_U=(0.5, 0.05), dentine_U=(20, 2), cosmic=0.2,
                    sediment=Sediment(U=(2, 0.1), Th=(6, 0.3), K=(1, 0.05), water=(0.1, 0.05)),
                    beta=ToothLayers(enamel_um=(1000, 100)))
    g = replace(t, beta=replace(t.beta, transport="geant4"))
    assert 1.005 < g.age().age / t.age().age < 1.08  # less beta dose from outside
    assert g.age_mc(n=50, seed=1).std > 0
    save_record(g, tmp_path / "g.json")
    assert json.loads((tmp_path / "g.json").read_text())["sample"]["beta"]["transport"] == "geant4"
    assert load_record(tmp_path / "g.json").age().age == pytest.approx(g.age().age)
