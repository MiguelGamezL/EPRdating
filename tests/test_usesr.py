import math

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from eprdating import AUModel, Sediment, ToothLayers, ToothSample, USModel, joint_age
from eprdating.series import _G_U234, LAMBDA, _G_Th230
from eprdating.usesr import (
    UseriesData,
    USESRSample,
    closed_system_age,
    incoming_ratio,
    predicted_ratios,
    solve_n,
    solve_p,
    th230_u234,
)

BASE = dict(  # noqa: C408
    enamel_U=2.0, dentine_U=40.0, sediment=Sediment(U=2, Th=6, K=1, water=0.1),
    beta=ToothLayers(1000), cosmic=0.15,
)


def _synthetic(T, pe, pd, rin_e, rin_d):
    r48e, th_e = predicted_ratios(T, pe, rin_e)
    r48d, th_d = predicted_ratios(T, pd, rin_d)
    fwd = ToothSample(De=1.0, uptake_enamel=USModel(pe), uptake_dentine=USModel(pd),
                      u234_u238_enamel=rin_e, u234_u238_dentine=rin_d, u234_u238_is="initial", **BASE)
    De = sum(c.accumulated(T) for c in fwd.components())
    return De, (th_e, r48e), (th_d, r48d)


@pytest.mark.parametrize("T,pe,pd,rin_e,rin_d", [
    (300.0, 0.4, -0.5, 1.25, 1.35),
    (80.0, -1.0, 0.0, 1.10, 1.10),
    (600.0, 2.0, 0.5, 1.0, 1.4),
])
def test_round_trip_recovers_age_and_p(T, pe, pd, rin_e, rin_d):
    De, (th_e, r_e), (th_d, r_d) = _synthetic(T, pe, pd, rin_e, rin_d)
    us = USESRSample(ToothSample(De=De, **BASE), enamel=UseriesData(th_e, r_e), dentine=UseriesData(th_d, r_d))
    res = us.age()
    assert res.status == "ok"
    assert res.age == pytest.approx(T, rel=1e-6)
    assert res.p_enamel == pytest.approx(pe, abs=1e-5)
    assert res.p_dentine == pytest.approx(pd, abs=1e-5)
    assert res.r_in_dentine == pytest.approx(rin_d, rel=1e-6)


def test_closed_system_age_matches_textbook_equation():
    # 230Th/234U age equation with the measured (present-day) 234U/238U
    l0, l4 = LAMBDA["Th230"], LAMBDA["U234"]
    T, r = 150.0, 1.3
    d = r - 1
    th238 = 1 - math.exp(-l0 * T) + d * l0 / (l0 - l4) * (1 - math.exp(-(l0 - l4) * T))
    assert closed_system_age(th238 / r, r) == pytest.approx(T, rel=1e-6)


def test_p_monotonic_and_bounds():
    th = th230_u234(200.0, 0.0, 1.2)
    assert solve_p(200.0, th, 1.2) == pytest.approx(0.0, abs=1e-6)
    # later uptake -> less 230Th
    assert th230_u234(200.0, 2.0, 1.2) < th < th230_u234(200.0, -1.0, 1.2)
    # an age younger than the closed-system age cannot reproduce the ratio
    assert solve_p(50.0, th, 1.2) is None
    assert incoming_ratio(200.0, -1.0, 1.0) == pytest.approx(1.0)


def test_no_solution_when_esr_younger_than_useries():
    _, enamel, dentine = _synthetic(300.0, 0.0, 0.0, 1.2, 1.2)
    us = USESRSample(ToothSample(De=5.0, **BASE), enamel=UseriesData(*enamel), dentine=UseriesData(*dentine))
    res = us.age()
    assert res.status == "no_solution" and res.age is None
    assert "leaching" in res.summary()


def test_tissue_without_data_keeps_its_uptake_model():
    De, enamel, _ = _synthetic(250.0, 0.3, 0.0, 1.2, 1.0)
    us = USESRSample(ToothSample(De=De, uptake_dentine=USModel(0.0), **BASE), enamel=UseriesData(*enamel))
    res = us.age()
    assert res.p_dentine is None
    assert res.age == pytest.approx(250.0, rel=1e-4)


def test_monte_carlo():
    De, (th_e, r_e), (th_d, r_d) = _synthetic(300.0, 0.4, -0.5, 1.25, 1.35)
    us = USESRSample(
        ToothSample(De=(De, 0.05 * De), **BASE),
        enamel=UseriesData((th_e, 0.01), (r_e, 0.005)),
        dentine=UseriesData((th_d, 0.01), (r_d, 0.005)),
    )
    mc = us.age_mc(n=60, seed=1)
    assert mc.ages.size + mc.n_failed == 60
    assert 250 < mc.mean < 350 and mc.std > 0
    assert mc.solved_fraction == pytest.approx(mc.ages.size / 60)
    assert not mc.marginal and "WARNING" not in mc.summary()


def test_monte_carlo_without_any_solution():
    _, enamel, dentine = _synthetic(300.0, 0.0, 0.0, 1.2, 1.2)
    us = USESRSample(ToothSample(De=(5.0, 0.2), **BASE), enamel=UseriesData(*enamel), dentine=UseriesData(*dentine))
    mc = us.age_mc(n=10, seed=0)
    assert mc.solved_fraction == 0.0 and mc.marginal
    assert math.isnan(mc.mean)
    assert "no draw has a solution" in mc.summary()


# --- CSUS-ESR (Grün 2000) -------------------------------------------------
def _csus_synthetic(T, tu_e, tu_d, rin_e, rin_d):
    from eprdating.uptake import DelayedUptake

    r48e, th_e = predicted_ratios(tu_e, -1.0, rin_e)  # closed system since uptake
    r48d, th_d = predicted_ratios(tu_d, -1.0, rin_d)
    fwd = ToothSample(De=1.0, uptake_enamel=DelayedUptake(tu_e), uptake_dentine=DelayedUptake(tu_d),
                      u234_u238_enamel=rin_e, u234_u238_dentine=rin_d, u234_u238_is="initial", **BASE)
    De = sum(c.accumulated(T) for c in fwd.components())
    return De, (th_e, r48e), (th_d, r48d)


@pytest.mark.parametrize("T,tu_e,tu_d", [(300.0, 120.0, 200.0), (80.0, 80.0, 30.0)])
def test_csus_round_trip(T, tu_e, tu_d):
    De, enamel, dentine = _csus_synthetic(T, tu_e, tu_d, 1.2, 1.3)
    us = USESRSample(ToothSample(De=De, **BASE), enamel=UseriesData(*enamel), dentine=UseriesData(*dentine))
    r = us.age(model="CSUS")
    assert r.status == "ok" and r.model == "CSUS"
    assert r.age == pytest.approx(T, rel=1e-6)
    assert r.uptake_ka["enamel"] == pytest.approx(tu_e, rel=1e-6)
    assert r.uptake_ka["dentine"] == pytest.approx(tu_d, rel=1e-6)
    assert "CSUS-ESR age" in r.summary()


def test_csus_no_solution_and_mc():
    De, enamel, dentine = _csus_synthetic(300.0, 250.0, 280.0, 1.2, 1.2)
    young = USESRSample(ToothSample(De=0.2 * De, **BASE), enamel=UseriesData(*enamel), dentine=UseriesData(*dentine))
    assert young.age(model="CSUS").status == "no_solution"
    us = USESRSample(ToothSample(De=(De, 0.05 * De), **BASE),
                     enamel=UseriesData((enamel[0], 0.01), (enamel[1], 0.005)),
                     dentine=UseriesData((dentine[0], 0.01), (dentine[1], 0.005)))
    mc = us.age_mc(n=40, seed=2, model="CSUS")
    assert mc.ages.size > 20 and 250 < mc.mean < 350
    with pytest.raises(ValueError):
        us.age(model="XX")


# --- AU-ESR (Shao et al. 2012) ---------------------------------------------
def _au_forward(T, n, r_in):
    """234U/238U, 230Th/234U and the accumulated activities (234U, 230Th) of a
    tissue, from the differential equations of the model."""
    l4, l0 = LAMBDA["U234"], LAMBDA["Th230"]
    U = lambda t: (t + n * t * t / 2) / (T + n * T * T / 2)
    rate = lambda t: (1 + n * t) / (T + n * T * T / 2)

    def f(t, y):
        u4, th, *_ = y
        return [r_in * rate(t) + l4 * (U(t) - u4), l0 * (u4 - th), u4, th]
    y = solve_ivp(f, (0, T), [0, 0, 0, 0], rtol=1e-10, atol=1e-13).y[:, -1]
    return y[0], y[1] / y[0], y[2], y[3]


@pytest.mark.parametrize("T,n,r_in", [(150.0, -0.0105, 1.3), (300.0, -0.002, 1.2), (80.0, 0.05, 1.1), (50.0, 0.0, 1.4)])
def test_au_ratios_and_dose_against_the_differential_equations(T, n, r_in):
    r48, th, a4, a0 = _au_forward(T, n, r_in)
    assert solve_n(T, th, r48) == pytest.approx(n, abs=1e-7)
    m, k = AUModel(n), r_in - 1
    assert m.accumulated(T, lambda tau: _G_U234(tau, k)) == pytest.approx(a4, rel=1e-6)
    assert m.accumulated(T, lambda tau: _G_Th230(tau, k)) == pytest.approx(a0, rel=1e-6)


def test_au_model_uptake():
    assert AUModel(0.0).accumulated(100.0) == pytest.approx(USModel(0.0).accumulated(100.0))
    m = AUModel(-0.012)  # leaves from 83 ka on
    assert m.leaching_from == pytest.approx(1 / 0.012)
    assert m.fraction(1 / 0.012, 100.0) > m.fraction(100.0, 100.0) == pytest.approx(1.0)
    assert m.accumulated(100.0) == pytest.approx(m.mean(lambda tau: tau, 100.0))
    with pytest.raises(ValueError):
        AUModel(-0.03).accumulated(100.0)  # nothing would be left


def _au_synthetic(T, n_e, n_d, rin_e, rin_d):
    e, d = _au_forward(T, n_e, rin_e), _au_forward(T, n_d, rin_d)
    fwd = ToothSample(De=1.0, uptake_enamel=AUModel(n_e), uptake_dentine=AUModel(n_d),
                      u234_u238_enamel=rin_e, u234_u238_dentine=rin_d, u234_u238_is="initial", **BASE)
    De = sum(c.accumulated(T) for c in fwd.components())
    return De, (e[1], e[0]), (d[1], d[0])


@pytest.mark.parametrize("T,n_e,n_d", [(150.0, -0.0105, -0.009), (100.0, -0.015, -0.002), (300.0, 0.0, 0.01)])
def test_au_round_trip(T, n_e, n_d):
    De, enamel, dentine = _au_synthetic(T, n_e, n_d, 1.2, 1.3)
    us = USESRSample(ToothSample(De=De, **BASE), enamel=UseriesData(*enamel), dentine=UseriesData(*dentine))
    r = us.age(model="AU")
    assert r.status == "ok" and r.age == pytest.approx(T, rel=1e-6)
    assert r.n_au["enamel"] == pytest.approx(n_e, abs=1e-7)
    assert r.n_au["dentine"] == pytest.approx(n_d, abs=1e-7)
    assert r.p_enamel is None and "AU-ESR age" in r.summary()
    assert sum(r.detail.accumulated.values()) == pytest.approx(De, rel=1e-6)


def test_us_au_uses_the_au_model_only_where_uranium_was_lost():
    # enamel that lost uranium, dentine with a normal uptake
    T, n_e, p_d = 100.0, -0.015, -0.3
    _, enamel, _ = _au_synthetic(T, n_e, 0.0, 1.2, 1.2)
    r48, th = predicted_ratios(T, p_d, 1.2)
    fwd = ToothSample(De=1.0, uptake_enamel=AUModel(n_e), uptake_dentine=USModel(p_d), u234_u238_enamel=1.2,
                      u234_u238_dentine=1.2, u234_u238_is="initial", **BASE)
    De = sum(c.accumulated(T) for c in fwd.components())
    us = USESRSample(ToothSample(De=(De, 0.03 * De), **BASE), enamel=UseriesData((enamel[0], 0.01), enamel[1]),
                     dentine=UseriesData((th, 0.01), r48))
    none = us.age()
    assert none.status == "no_solution" and 'model="US-AU"' in none.summary()
    r = us.age(model="US-AU")
    assert r.age == pytest.approx(T, rel=1e-6)
    assert r.p_dentine == pytest.approx(p_d, abs=1e-5) and set(r.n_au) == {"enamel"}
    assert "U leaving since 66.7 ka after burial" in r.summary() and "p(dentine) = -0.3" in r.summary()
    mc = us.age_mc(n=30, seed=1, model="US-AU")
    assert mc.solved_fraction == 1.0 and 80 < mc.mean < 120 and "US-AU-ESR MC" in mc.summary()
    assert mc.n_au["enamel"].size == 30
    assert us.error_budget("US-AU").age == pytest.approx(T, rel=1e-6)
    # with a US solution, US-AU gives the same age as US
    De, enamel, dentine = _synthetic(300.0, 0.4, -0.5, 1.25, 1.35)
    normal = USESRSample(ToothSample(De=(De, 0.03 * De), **BASE), enamel=UseriesData(*enamel),
                         dentine=UseriesData(*dentine))
    assert normal.age("US-AU").age == pytest.approx(normal.age().age)
    assert normal.age("US-AU").n_au == {}
    both = joint_age({"a": us, "b": normal}, model=["US-AU", "US"])
    assert both.ages == pytest.approx([100.0, 300.0], rel=1e-5)


def test_au_without_solution():
    De, enamel, dentine = _synthetic(100.0, 5.0, 5.0, 1.2, 1.2)  # uptake later than t², out of the AU model
    us = USESRSample(ToothSample(De=De, **BASE), enamel=UseriesData(*enamel), dentine=UseriesData(*dentine))
    r = us.age("AU")
    assert r.status == "no_solution" and "No AU-ESR solution" in r.summary()
    assert solve_n(100.0, enamel[0], enamel[1]) is None
    assert "no draw has a solution" in us.age_mc(n=3, seed=1, model="AU").summary()


def test_au_finds_every_age_that_the_ratios_allow():
    """Random teeth, also with 234U/238U below 1 and at the oldest age that they allow."""
    rng = np.random.default_rng(3)
    for _ in range(25):
        data = {k: UseriesData(rng.uniform(0.1, 1.4), rng.uniform(0.85, 1.6)) for k in ("enamel", "dentine")}
        us = USESRSample(ToothSample(De=1.0, **BASE), **data)
        v, ages, doses = us._nominal(), np.geomspace(1, 1500, 25), []
        for T in ages:
            try:
                doses.append(us._dose(float(T), v, ("enamel", "dentine")))
            except ValueError:
                break
        assert np.all(np.diff(doses) > 0)
        for i in (0, len(doses) // 2, -1):
            r = us._solve({**v, "De": doses[i]}, "AU")
            assert r.age == pytest.approx(ages[:len(doses)][i], rel=1e-5)


@pytest.mark.parametrize("sample,T,tissue,th,r,n,err", [
    # Falguères et al. (2025), Fumane
    ("FU0006", 134, "dentine", 0.762, 1.096, -0.0108, 0.0006),
    ("FU9623", 186, "enamel", 1.106, 1.23, -0.0082, 0.0009),
    ("FU9623", 186, "dentine", 0.72, 1.386, -0.0061, 0.0010),
    ("FU9624", 152, "dentine", 0.783, 1.083, -0.0094, 0.0008),
    # Pereira et al. (2018), Isoletta
    ("ISOL1401", 370, "enamel", 0.95, 1.32, -0.0031, 0.0004),
])
def test_published_n(sample, T, tissue, th, r, n, err):
    """n at the published age, from the measured ratios."""
    assert solve_n(T, th, r) == pytest.approx(n, abs=err)


def test_reason_when_there_is_no_age():
    from eprdating import language

    def tooth(th, r=1.3, De=150):
        plain = ToothSample(De=De, enamel_U=1.0, dentine_U=20.0, sediment=Sediment(U=1.5, Th=5.0, K=1.0),
                            beta=ToothLayers(enamel_um=1000), gamma=0.5, cosmic=0.15)
        return USESRSample(plain, enamel=UseriesData(th, r), dentine=UseriesData(0.5, r))

    cases = [(tooth(0.9, De=5), "US", "before the U-series age", "antes de la edad por series"),
             (tooth(1.5), "US", "higher than uptake alone", "sola entrada"),
             (tooth(1.5, 0.8), "AU", "linearly with time", "linealmente con el tiempo")]
    for us, model, en, es in cases:
        res = us.age(model=model)
        assert res.status == "no_solution" and en in res.reason() and "inf" not in res.summary()
        with language("es"):
            assert es in res.reason()
    assert tooth(0.5).age().reason() == ""
