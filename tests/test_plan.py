"""Plan of a dose series."""

from dataclasses import replace

import numpy as np
import pytest

from eprdating import Sediment, ToothLayers, ToothSample, error_budget, fit_dose_response, plan_series
from eprdating.plan import expected_De_error, plan_from_pilot, useful_De_error, with_doses


def test_expected_error_of_a_line():
    # least squares with known errors: the textbook formula of the x-intercept
    d, De, s = np.array([0, 50, 100, 150.0]), 60.0, 0.05
    got = expected_De_error(d, De, model="LIN", scatter=0, noise=s)
    slope = 1 / De
    want = s / slope * np.sqrt(1 / 4 + (De + d.mean()) ** 2 / np.sum((d - d.mean()) ** 2))
    assert got == pytest.approx(want, rel=1e-4)


def test_the_plan_is_what_simulated_series_give():
    p = plan_series(150, 1500, aliquots=12, scatter=0.02)
    sim = p.simulate(n=200, seed=1)
    assert p.De_sigma == pytest.approx(sim["std"], rel=0.15)


def test_the_plan_beats_a_short_series():
    p = plan_series(150, 1500, aliquots=12, scatter=0.02)
    short = with_doses(p, np.linspace(0, 400, 12))
    assert p.De_sigma < 0.6 * short.De_sigma
    assert p.doses.min() == 0
    assert len(p.doses) == 12


def test_more_aliquots_and_scans():
    p = plan_series(150, 1500, aliquots=8, scatter=0.03, noise=0.1)
    assert p.error(aliquots=16) < p.error()
    assert p.error(scans=10) < p.error()
    n = p.aliquots_for(0.05)
    assert p.error(aliquots=n) / p.De <= 0.05
    assert p.error(aliquots=n - 1) / p.De > 0.05
    assert p.limited_by == "noise"
    assert "more scans" in p.summary()


def test_maximum_dose_is_respected():
    p = plan_series(200, 900, aliquots=9, max_dose=500)
    assert p.doses.max() <= 500


def test_plan_from_a_pilot():
    d = np.repeat([0, 50, 200, 800, 2000.0], 6)
    y = 5 * (1 - np.exp(-(d + 80) / 1000))
    rng = np.random.default_rng(4)
    noisy = y * (1 + 0.05 * rng.standard_normal(d.size))
    p = plan_from_pilot(fit_dose_response(d, noisy, model="SSE"), aliquots=10)
    assert (p.De, p.D0) == (pytest.approx(80, rel=0.2), pytest.approx(1000, rel=0.2))
    assert (p.scatter, p.noise) == (pytest.approx(0.05, rel=0.35), 0)
    s = np.full(d.size, 0.02)
    p = plan_from_pilot(fit_dose_response(d, y + 0.02 * rng.standard_normal(d.size), sigma=s), scans=4, pilot_scans=2)
    assert p.noise == pytest.approx(0.02 / 5 / (1 - np.exp(-0.08)) * np.sqrt(2), rel=0.05)
    assert p.scans == 4


def test_useful_error():
    t = ToothSample(De=(60, 3), enamel_U=0.5, dentine_U=(20, 4), cosmic=0.2,
                    sediment=Sediment(U=(2, 0.2), Th=(6, 0.5), K=(1, 0.1), water=(0.1, 0.05)), beta=ToothLayers(enamel_um=1000))
    b = error_budget(t)
    x = useful_De_error(b)
    # with that error, De brings a fifth of the variance
    r = {q.key: q for q in error_budget(replace(t, De=(60, x))).rows}
    assert r["De"].share == pytest.approx(0.2, abs=0.02)


@pytest.mark.parametrize("kw", [{"De": -1}, {"De": 60, "aliquots": 2}])
def test_wrong_plans(kw):
    De = kw.pop("De")
    with pytest.raises(ValueError):
        plan_series(De, 900, **kw)


def test_explin_without_a_linear_part():
    """The linear part is fitted although it is expected to be zero: more error than SSE."""
    zero, small = (plan_series((200, 40), 1500, model="EXPLIN", linear=x) for x in (0.0, 1e-3))
    assert zero.De_sigma == pytest.approx(small.De_sigma, rel=0.01)
    assert zero.De_sigma > plan_series((200, 40), 1500).De_sigma
    sim = zero.simulate(300, seed=1)
    assert sim["std"] == pytest.approx(zero.De_sigma, rel=0.25)
