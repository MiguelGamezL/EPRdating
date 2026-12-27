"""Error budget and the calculations with part of the data."""

import warnings
from dataclasses import replace

import numpy as np
import pytest

import eprdating
from eprdating import (
    History,
    LinearUptake,
    Sediment,
    ToothLayers,
    ToothSample,
    UseriesData,
    USESRSample,
    Value,
    age_from_dose_rate,
    language,
)
from eprdating.budget import label_of


@pytest.fixture
def tooth():
    return ToothSample(
        De=(60, 3), enamel_U=(0.5, 0.05), dentine_U=(20, 2),
        sediment=Sediment(U=(2, 0.1), Th=(6, 0.3), K=(1, 0.05), water=(0.1, 0.05)),
        beta=ToothLayers(enamel_um=(1000, 100), strip_outer_um=(50, 20), strip_inner_um=(50, 20)),
        cosmic=(0.2, 0.02), uptake_enamel=LinearUptake(), uptake_dentine=LinearUptake())


def test_budget_matches_monte_carlo(tooth):
    b = tooth.error_budget()
    mc = tooth.age_mc(n=600, seed=1)
    assert b.age == pytest.approx(tooth.age().age)
    assert b.sigma == pytest.approx(mc.std, rel=0.12)
    assert sum(r.share for r in b.rows) == pytest.approx(1)
    assert [r.share for r in b.rows] == sorted((r.share for r in b.rows), reverse=True)
    assert b.row("De").effect > 0 > b.row("cosmic").effect
    assert b.row("sed_water").value == 0.1 and b.row("sed_water").sigma == 0.05


def test_if_halved_is_what_halving_does(tooth):
    b = tooth.error_budget()
    better = replace(tooth, De=(60, 1.5)).error_budget()
    assert b.if_halved("De") == pytest.approx(better.sigma, rel=0.01)
    assert b.if_halved("De", "sed_water") < b.if_halved("De") < b.sigma


def test_inputs_without_uncertainty_are_listed(tooth):
    b = tooth.error_budget()
    assert b.without_sigma == ["geo_dentine_um"]
    b = replace(tooth, cosmic=0.2).error_budget()
    assert "cosmic" in b.without_sigma and "Cosmic dose rate" in b.summary()
    lo, hi = b.uptake_range["EU"], b.uptake_range["LU"]
    assert lo < hi == pytest.approx(b.age)


def test_budget_of_histories_and_useries(tooth):
    wet = replace(tooth, sediment=replace(tooth.sediment, water=History([(0.1, 0.05), (0.3, 0.1)], [20])))
    b = wet.error_budget()
    assert b.row("sed_water#1").label == "Sediment water, value 2 of its history"
    with language("es"):
        assert b.row("sed_water#1").label == "Agua del sedimento, valor 2 de su historia"
        assert "Sediment water" in b.summary()  # the text summary stays in English
    us = USESRSample(tooth=tooth, enamel=UseriesData((0.15, 0.01), (1.2, 0.02)),
                     dentine=UseriesData((0.2, 0.01), (1.2, 0.02)))
    b = us.error_budget()
    assert b.age == pytest.approx(us.age().age) and b.uptake_range is None
    assert b.row("us_dentine_th").sigma == 0.01
    assert label_of("us_enamel_r")[0] == "²³⁴U/²³⁸U enamel"


def test_dose_rate_without_De(tooth):
    bare = replace(tooth, De=None)
    with pytest.raises(ValueError, match="dose_at"):
        bare.age()
    with pytest.raises(ValueError, match="De"):
        bare.error_budget()
    T = tooth.age().age
    r = bare.dose_at(T)
    assert r.De == pytest.approx(60, rel=1e-6)  # the inverse of the age
    assert r.accumulated == pytest.approx(tooth.age().accumulated, rel=1e-6)
    mc = bare.dose_mc((T, 2.0), n=200, seed=1)
    assert mc.mean == pytest.approx(60, rel=0.05) and 2 < mc.std < 10
    assert "Dose after" in mc.summary()
    with pytest.raises(ValueError, match="positive"):
        bare.dose_at(0)


def test_age_from_a_known_dose_rate():
    mc = age_from_dose_rate((60, 3), (1.2, 0.1), n=20000, seed=1)
    assert mc.nominal.age == pytest.approx(50)
    assert mc.std == pytest.approx(50 * np.hypot(0.05, 0.1 / 1.2), rel=0.05)
    parts = age_from_dose_rate(60, {"beta": 0.2, "gamma": 0.6, "cosmic": 0.4}, n=100)
    assert parts.nominal.age == pytest.approx(50) and parts.std == pytest.approx(0, abs=1e-9)
    assert parts.nominal.accumulated["gamma"] == pytest.approx(30)
    with pytest.raises(ValueError, match="positive"):
        age_from_dose_rate(60, 0)


def test_sediment_in_activities():
    s = Sediment.from_activity(Ra226=(24.7, 1.0), Th232=(40.57, 2.0), K40=(316.5, 10), water=0.1)
    assert (s.U.value, s.Th.value, s.K.value) == pytest.approx((2.0, 10.0, 1.0))
    assert s.U.sigma == pytest.approx(1.0 / 12.35) and s.U_ra226 is None
    back = s.activities()
    assert back["Ra226"].value == pytest.approx(24.7) and back["K40"].sigma == pytest.approx(10)
    split = Sediment.from_activity(U238=12.35, Ra226=24.7)
    assert (split.U.value, split.U_ra226.value) == pytest.approx((1.0, 2.0))
    assert split.activities()["Ra226"] == Value(24.7, 0.0)


def test_plot_error_budget(tooth):
    pytest.importorskip("matplotlib").use("Agg")
    from eprdating import plot

    b = tooth.error_budget()
    ax = plot.plot_error_budget(b, n=4)
    names = [t.get_text() for t in ax.get_yticklabels()]
    assert len(names) == 4 and names[0] == b.rows[0].label and names[-1].endswith("others")
    with language("es"):
        assert plot.plot_error_budget(b).get_xlabel() == "Error de la edad por cada dato (ka)"


def test_language_is_restored():
    with pytest.raises(ValueError, match="unknown language"):
        eprdating.set_language("xx")
    with warnings.catch_warnings(), language("es"):
        assert eprdating.get_language() == "es"
    assert eprdating.get_language() == "en"
