"""Clays: alpha dose, quartz, radon, decay of the parents and errors."""

import math
from dataclasses import replace

import numpy as np
import pytest

from eprdating import (
    ClaySample,
    History,
    LinearUptake,
    Sediment,
    USModel,
    error_budget,
    f_test,
    fit_dose_response,
    fluence_to_dose,
)
from eprdating.clay import DECAY, shell_fraction

ROCK = Sediment(U=(11.5, 0.6), Th=(25.3, 1.3), K=(0.02, 0.002), water=(0.05, 0.02))


@pytest.fixture
def clay():
    return ClaySample(De=(334e3, 47e3), sediment=ROCK, quartz=(0.10, 0.02), quartz_radius_um=(80, 15))


def test_the_dose_is_mostly_alpha(clay):
    r = clay.age()
    alpha = sum(v for k, v in r.accumulated.items() if k.startswith("alpha"))
    assert alpha / r.De > 0.85
    assert r.unit == "Ma"
    assert "Ma" in r.summary()
    assert "kGy" in r.summary()
    assert r.age * r.mean_dose_rate == pytest.approx(334e3)


def test_components_follow_the_infinite_matrix_doses():
    c = ClaySample(De=None, sediment=ROCK)
    dose = {k.name: k.rate for k in c.components()}
    for rad in ("beta", "gamma"):
        assert dose[rad] == pytest.approx(ROCK.dose_rate(rad))
    assert dose["alpha, uranium"] + dose["alpha, thorium"] == pytest.approx(ROCK.dose_rate("alpha"))
    assert c.dose_rate() == pytest.approx(sum(dose.values()))


def test_quartz_concentrates_the_alpha_dose():
    assert shell_fraction(20) == shell_fraction(5) == 1  # alphas reach the centre
    assert shell_fraction(40) == pytest.approx(1 - 0.5**3)
    assert shell_fraction(1e6) == pytest.approx(6e-5, rel=0.01)
    base = ClaySample(De=None, sediment=ROCK)
    fine = ClaySample(De=None, sediment=ROCK, quartz=0.5, quartz_radius_um=10)
    coarse = ClaySample(De=None, sediment=ROCK, quartz=0.5, quartz_radius_um=1e6)
    assert base.alpha_concentration() == 1
    assert fine.alpha_concentration() == pytest.approx(1)
    assert coarse.alpha_concentration() == pytest.approx(2, rel=1e-3)  # all the alphas in half of the mass


def test_radon_and_coarse_minerals():
    def rate(**kw):
        return {c.name: c.rate for c in ClaySample(De=None, sediment=ROCK, **kw).components()}

    full, no_rn, no_tn, no_th = rate(), rate(radon=0), rate(thoron=0), rate(Th_in_clay=0)
    assert no_rn["alpha, uranium"] < 0.5 * full["alpha, uranium"]
    assert no_rn["alpha, thorium"] == full["alpha, thorium"]
    assert no_tn["alpha, thorium"] == pytest.approx(0.305 / 0.732 * full["alpha, thorium"])
    assert no_th["alpha, thorium"] == 0
    assert no_th["gamma"] == full["gamma"]  # gammas do leave a zircon


def test_decay_of_the_parents():
    # only thorium: the age has a closed form
    c = ClaySample(De=1e6, sediment=Sediment(U=0, Th=10, K=0))
    rate, lam = c.dose_rate(), DECAY["Th232"]
    assert c.age().age == pytest.approx(math.log1p(lam * 1e6 / rate) / lam, rel=1e-6)
    young = ClaySample(De=334e3, sediment=ROCK)
    old = ClaySample(De=2.8e7, sediment=ROCK)
    for sample, low in ((young, 0.99), (old, 0.8)):
        still = ClaySample(De=sample.De, sediment=ROCK, decay=False).age().age
        assert low < sample.age().age / still < 1


def test_measured_gamma_and_cosmic():
    c = ClaySample(De=334e3, sediment=ROCK, gamma=5.0, cosmic=0.1)
    dose = {k.name: k.rate for k in c.components()}
    assert (dose["gamma"], dose["cosmic"]) == (5.0, 0.1)


def test_budget_agrees_with_the_monte_carlo(clay):
    b = error_budget(clay)
    mc = clay.age_mc(n=1500, seed=2)
    assert b.sigma == pytest.approx(mc.std, rel=0.12)
    assert b.unit == "Ma"
    assert b.rows[0].key == "De"
    assert "Ma" in b.summary()


def test_dose_of_a_known_time(clay):
    T = clay.age().age
    assert clay.dose_at(T).De == pytest.approx(334e3)
    d = clay.dose_mc((T, 0.05 * T), n=400, seed=1)
    assert np.mean(d.samples) == pytest.approx(334e3, rel=0.03)
    without = ClaySample(De=None, sediment=ROCK)
    with pytest.raises(ValueError, match="give De"):
        without.age()
    assert without.dose_at(6000).De > 0


@pytest.mark.parametrize("kw", [{"quartz": 1.0}, {"quartz": -0.1}, {"quartz": 0.7, "clay": 0.5}, {"clay": 0}])
def test_wrong_fractions(kw):
    with pytest.raises(ValueError, match="mass fractions"):
        ClaySample(De=1e5, sediment=ROCK, **kw)


def test_histories_of_the_rock():
    """Two periods, by hand; dates in ka."""
    De, t1 = 334e3, 2000.0
    kw = {"decay": False}
    now = ClaySample(De=De, sediment=Sediment(U=10, Th=20, K=0.5, water=0.05), **kw).dose_rate()
    then = ClaySample(De=De, sediment=Sediment(U=15, Th=20, K=0.5, water=0.40), **kw).dose_rate()
    c = ClaySample(De=De, sediment=Sediment(U=History([10, 15], [t1]), Th=20, K=0.5, water=History([0.05, 0.40], [t1])),
                   **kw)
    assert c.dose_rate() == pytest.approx(now)
    assert c.age().age == pytest.approx(t1 + (De - now * t1) / then, rel=1e-9)
    # the two changes are one event: one date
    b = ClaySample(De=De, sediment=Sediment(U=History([10, 15], [(t1, 500)]), Th=20, K=0.5,
                                            water=History([0.05, 0.40], [(t1, 500)])), **kw).error_budget()
    assert [r.key for r in b.rows] == ["change#0"]
    assert b.rows[0].label == "Date of change 1" and b.rows[0].effect < 0  # more recent U-rich period: older
    # with the decay of the parents, the same dose in the other direction
    d = replace(c, decay=True)
    T = d.age().age
    assert T < c.age().age
    assert d.dose_at(T).De == pytest.approx(De, rel=1e-9)
    with pytest.raises(TypeError, match="cannot be a history"):
        ClaySample(De=De, sediment=ROCK, quartz=History([0.1, 0.2], [10]))


def test_uranium_that_entered_steadily():
    rock = Sediment(U=10, Th=0, K=0)
    closed = ClaySample(De=334e3, sediment=rock, decay=False)
    steady = replace(closed, uptake=LinearUptake())
    assert steady.age().age == pytest.approx(2 * closed.age().age, rel=1e-3)
    assert replace(closed, uptake=USModel(-1.0)).age().age == pytest.approx(closed.age().age, rel=1e-9)
    # a recent entry needs a long time; the thorium limits the age
    with_th = ClaySample(De=334e3, sediment=Sediment(U=10, Th=20, K=0), uptake=USModel(2.0))
    assert with_th.age().age < ClaySample(De=334e3, sediment=Sediment(U=0, Th=20, K=0)).age().age
    with pytest.raises(ValueError, match="not both"):
        ClaySample(De=1e5, sediment=Sediment(U=History([1, 2], [10])), uptake=LinearUptake())


def test_uranium_range(clay):
    r = clay.uranium_range()
    assert r[1.0] == pytest.approx(clay.age().age)
    assert r[2.0] < r[1.0] < r[0.5]
    steady = replace(clay, uptake=LinearUptake()).age().age
    assert r[0.5] == pytest.approx(steady, rel=0.01)
    b = clay.error_budget()
    assert b.uptake_range == {"mean uranium half of today's": r[0.5], "mean uranium twice today's": r[2.0]}
    assert "Ma" in b.uptake_text()
    assert ClaySample(De=1e5, sediment=ROCK, gamma=5.0).uranium_range()[2.0] > 0
    with pytest.raises(ValueError, match="already given"):
        replace(clay, uptake=LinearUptake()).uranium_range()


def test_fluence():
    assert fluence_to_dose(2e12) == pytest.approx(2 * fluence_to_dose(1e12))
    assert fluence_to_dose([0, 1e12]) == pytest.approx([0, fluence_to_dose(1e12)])
    assert fluence_to_dose(1e12, thickness_um=8) == pytest.approx(fluence_to_dose(1e12) / 2)


def test_f_test_of_a_linear_term():
    d = np.array([0, 50, 100, 200, 400, 800, 1600, 3200, 6400.0])
    rng = np.random.default_rng(3)
    noise = 1 + 0.01 * rng.standard_normal(d.size)
    saturating = 1 - np.exp(-(d + 300) / 1500)
    for y, needed in ((saturating, False), (saturating + 1e-4 * (d + 300), True)):
        fits = [fit_dose_response(d, y * noise, model=m) for m in ("SSE", "EXPLIN")]
        assert (f_test(*fits) < 0.1) == needed


def test_uranium_range_with_a_history_of_radium():
    from eprdating import History

    ages = [ClaySample(De=3e5, sediment=Sediment(U=3.0, Th=10.0, K=0.5, water=0.1, U_ra226=ra)).uranium_range()
            for ra in (3.0, History([3.0, 3.0], [5000]))]
    for f in (0.5, 1.0, 2.0):
        assert ages[1][f] == pytest.approx(ages[0][f], rel=1e-9)
