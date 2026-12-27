"""Dose rates and ages of clays against published ones (see CLAY_FINDINGS.md)."""

import json
from pathlib import Path

import pytest

from eprdating import ClaySample, Sediment, fluence_to_dose

DATA = json.loads((Path(__file__).parent / "clays" / "published.json").read_text(encoding="utf-8"))
K_IN_K2O = 0.8302
OPTIONS = ("quartz", "quartz_radius_um", "clay", "radon", "thoron", "Th_in_clay")


def sample(case, **kw):
    return ClaySample(De=1e3 * case["De"],
                      sediment=Sediment(U=case["U"], Th=case["Th"], K=K_IN_K2O * case["K2O"], water=case.get("water", 0.0)),
                      **{**{k: case[k] for k in OPTIONS if k in case}, "decay": False, **kw})


@pytest.mark.parametrize("case", DATA["cases"], ids=lambda c: f"{c['source']}: {c['name']}")
def test_published_clay(case):
    c = sample(case)
    assert c.dose_rate() == pytest.approx(case["dose_rate"], rel=0.03)
    # the published ages have two or three figures
    assert c.age().age / 1e3 == pytest.approx(case["age"], rel=0.03)


def test_the_decay_of_the_parents_is_small_for_these_ages():
    for case in DATA["cases"]:
        ratio = sample(case, decay=True).age().age / sample(case).age().age
        assert 0.99 < ratio <= 1


def test_dose_of_a_helium_fluence():
    # 234 kGy for 1e12 He+/cm2 of 1.5 MeV in 4 um of kaolinite (allard2025)
    assert fluence_to_dose(1e12) == pytest.approx(234e3, rel=0.02)
