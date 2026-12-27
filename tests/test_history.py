"""Time-varying sediment water and burial depth (piecewise histories)."""

from dataclasses import replace

import numpy as np
import pytest

from eprdating import (
    BetaGeometry,
    History,
    Sediment,
    ToothLayers,
    ToothSample,
    USModel,
    Value,
    cosmic_dose_rate,
    cosmic_history,
    load_record,
    mixture,
    save_record,
    water_correction,
)
from eprdating.dose_rate import matrix_dose_rates
from eprdating.history import integrate
from eprdating.onegroup import CALCITE, SILICA
from eprdating.record import from_record, to_record
from eprdating.usesr import UseriesData, USESRSample, predicted_ratios

SED = dict(U=2.0, Th=6.0, K=1.0)  # noqa: C408
GEO = BetaGeometry(internal=1.0, dentine=0.0, external=0.3)


def _external_only(water, De=50.0, **kw):
    """No U in the tooth: only sediment beta, gamma and cosmic."""
    return ToothSample(De=De, k_alpha=0.13, enamel_U=0.0, dentine_U=0.0, sediment=Sediment(**SED, water=water),
                       beta=GEO, **{"cosmic": 0.15, **kw})


def _rate(w, cosmic=0.15):
    dry = matrix_dose_rates(**SED)
    return 0.3 * water_correction(dry["beta"], w, "beta") + water_correction(dry["gamma"], w, "gamma") + cosmic


def test_history_validation_and_helpers():
    h = History([0.1, (0.3, 0.05), Value(0.2, 0.02)], breaks=[10, 60])
    assert h.nominal() == [0.1, 0.3, 0.2] and len(h) == 3
    assert h.at(5) == 0.1 and h.at(10) == 0.3 and h.at(500) == 0.2
    assert h.mean(100) == pytest.approx((0.1 * 10 + 0.3 * 50 + 0.2 * 40) / 100)
    for bad in ([[0.1, 0.2], []], [[0.1, 0.2], [0]], [[0.1, 0.2, 0.3], [20, 10]]):
        with pytest.raises(ValueError):
            History(*bad)
    assert integrate([10, 60], [1.0, 2.0, 3.0], 5) == 5
    assert integrate([10, 60], [1.0, 2.0, 3.0], 70) == 10 + 100 + 30


def test_constant_history_reproduces_constant_inputs():
    ref = _external_only(0.15).age().age
    assert _external_only(History([0.15])).age().age == pytest.approx(ref, rel=1e-12)
    assert _external_only(History([0.15, 0.15], [20])).age().age == pytest.approx(ref, rel=1e-12)
    assert _external_only(0.15, cosmic=History([0.15, 0.15], [5])).age().age == pytest.approx(ref, rel=1e-12)


def test_two_segment_water_history_matches_hand_calculation():
    De, t1 = 50.0, 20.0
    r1, r2 = _rate(0.10), _rate(0.35)
    assert r1 * t1 < De  # the age falls in the second segment
    expected = t1 + (De - r1 * t1) / r2
    res = _external_only(History([0.10, 0.35], [t1]), De=De).age()
    assert res.age == pytest.approx(expected, rel=1e-9)
    # present-day rates are those of the first segment; the dose is the integral
    assert res.components["gamma"] + res.components["sediment beta"] + 0.15 == pytest.approx(r1)
    assert sum(res.accumulated.values()) == pytest.approx(De)
    # a wetter past lowers the dose rate: older than with today's water throughout
    assert res.age > _external_only(0.10, De=De).age().age


def test_cosmic_history_from_burial_depth():
    site = dict(density=1.8, lat_deg=4.6, lon_deg=-74.1, altitude_m=2600.0)  # noqa: C408
    h = cosmic_history(History([(3.0, 0.3), 0.5], breaks=[30]), **site)
    deep = cosmic_dose_rate(3.0, **site)
    assert h.values[0].value == pytest.approx(deep.value)
    assert h.values[0].sigma > deep.sigma  # the depth uncertainty is propagated
    assert h.values[1].value > h.values[0].value  # shallower in the past
    assert h.values[1].sigma == pytest.approx(cosmic_dose_rate(0.5, **site).sigma)
    # in the age: T = t1 + (De - R1 t1) / R2
    De, t1 = 50.0, 30.0
    c1, c2 = h.nominal()
    expected = t1 + (De - _rate(0.1, c1) * t1) / _rate(0.1, c2)
    assert _external_only(0.1, De=De, cosmic=h).age().age == pytest.approx(expected, rel=1e-9)


def test_in_situ_gamma_follows_the_water_history():
    w = History([0.10, 0.30], [15])
    comps = {c.name: c for c in _external_only(w, gamma=0.8).components()}
    rates = comps["gamma"].profile[1]
    assert rates[0] == 0.8
    assert rates[1] == pytest.approx(0.8 * (1 + 1.14 * 0.10) / (1 + 1.14 * 0.30))
    # a gamma history is used as given
    g = {c.name: c for c in _external_only(w, gamma=History([0.8, 0.6], [40])).components()}["gamma"]
    assert g.profile == ((40.0,), [0.8, 0.6])


def test_onegroup_geometry_and_monte_carlo():
    geo = ToothLayers(enamel_um=1000, strip_outer_um=50, strip_inner_um=50)
    kw = dict(De=(150.0, 10.0), enamel_U=1.0, dentine_U=20.0, beta=geo, cosmic=0.1,  # noqa: C408
              uptake_enamel=USModel(0.0), uptake_dentine=USModel(0.0))
    dry = ToothSample(sediment=Sediment(**SED, water=0.1), **kw)
    wet_past = ToothSample(sediment=Sediment(**SED, water=History([0.1, (0.4, 0.1)], [30])), **kw)
    a, b = dry.age(), wet_past.age()
    assert b.age > a.age
    # the internal components keep the present-day water
    assert b.components["dentine beta"] == pytest.approx(a.components["dentine beta"])
    mc_a, mc_b = dry.age_mc(n=300, seed=1), wet_past.age_mc(n=300, seed=1)
    assert mc_b.n_failed == 0 and mc_b.std > mc_a.std


def test_us_esr_with_a_water_history():
    base = dict(enamel_U=2.0, dentine_U=40.0, beta=ToothLayers(1000), cosmic=0.15)  # noqa: C408
    sed = Sediment(**SED, water=History([0.1, 0.3], [50]))
    T, pe, pd, r = 200.0, 0.2, -0.3, 1.2
    (r_e, th_e), (r_d, th_d) = predicted_ratios(T, pe, r), predicted_ratios(T, pd, r)
    fwd = ToothSample(De=1.0, sediment=sed, uptake_enamel=USModel(pe), uptake_dentine=USModel(pd),
                      u234_u238_enamel=r, u234_u238_dentine=r, u234_u238_is="initial", **base)
    De = sum(c.accumulated(T) for c in fwd.components())
    res = USESRSample(ToothSample(De=De, sediment=sed, **base), enamel=UseriesData(th_e, r_e),
                      dentine=UseriesData(th_d, r_d)).age()
    assert res.status == "ok" and res.age == pytest.approx(T, rel=1e-6)


# --- dates with an error, gradual changes, contents that change ---------------
def test_dates_with_an_error():
    h = History([0.1, 0.3], breaks=[(20, 4)])
    assert h.breaks == (20.0,) and h.break_errors == (4.0,)
    s = _external_only(h, De=(50.0, 0.0))
    b = s.error_budget()
    assert [r.key for r in b.rows] == ["change#0"] and b.rows[0].unit == "ka"
    r1, r2 = _rate(0.1), _rate(0.3)
    assert b.rows[0].effect == pytest.approx(4 * (1 - r1 / r2), rel=1e-6)  # dT/dt1
    mc = s.age_mc(n=800, seed=1)
    assert mc.std == pytest.approx(b.sigma, rel=0.1) and mc.n_failed == 0
    # a change of water and of cosmic dose at the same date is one event
    both = _external_only(h, De=(50.0, 0.0), cosmic=History([0.15, 0.25], [(20, 4)]))
    assert [r.key for r in both.error_budget().rows] == ["change#0"]
    apart = _external_only(h, De=(50.0, 0.0), cosmic=History([0.15, 0.25], [(20, 5)]))
    assert {r.key for r in apart.error_budget().rows} == {"change#0", "change#1"}
    with pytest.raises(ValueError):
        History([0.1, 0.2], [(20, -1)])


def test_gradual_change():
    h = History([0.10, 0.30, 0.20], breaks=[20, 60], gradual=True)
    assert h.at(0) == 0.10 and h.at(10) == pytest.approx(0.20) and h.at(20) == pytest.approx(0.30)
    assert h.at(40) == pytest.approx(0.25) and h.at(500) == 0.20
    assert h.mean(60) == pytest.approx((0.20 * 20 + 0.25 * 40) / 60)
    # dose against a fine numerical integral
    t = (np.arange(200_000) + 0.5) * 80 / 200_000
    w = np.interp(t, [0, 20, 60], [0.10, 0.30, 0.20])
    dry = matrix_dose_rates(**SED)
    exact = np.mean(0.3 * dry["beta"] / (1 + 1.25 * w) + dry["gamma"] / (1 + 1.14 * w) + 0.15) * 80
    s = _external_only(h)
    assert s.dose_at(80).De == pytest.approx(exact, rel=1e-5)
    assert s.dose_at(1e-6).De == pytest.approx(_rate(0.10) * 1e-6, rel=0.02)
    # between today's water throughout and the wettest value throughout
    assert _external_only(0.10).age().age < s.age().age < _external_only(0.30).age().age
    assert s.components()[-2].rate == pytest.approx(water_correction(dry["gamma"], 0.10, "gamma"))
    assert s.age_mc(n=20, seed=1).n_failed == 0


def test_gradual_burial():
    site = dict(density=1.8, lat_deg=4.6, lon_deg=-74.1, altitude_m=2600.0)  # noqa: C408
    h = cosmic_history(History([6.0, 0.0], breaks=[(50, 5)], gradual=True), **site)
    assert h.gradual and h.break_errors == (5.0,)
    # the dose of the burial, against depths that change metre by metre
    d = [cosmic_dose_rate(6.0 * (1 - (i + 0.5) / 400), **site).value for i in range(400)]
    assert h.mean(50) == pytest.approx(sum(d) / 400, rel=1e-3)
    assert h.mean(50) < (h.values[0].value + h.values[1].value) / 2  # it is not a straight line


def test_radon_and_contents_of_the_sediment_that_changed():
    De, t1 = 60.0, 15.0

    def sample(**sed):
        return ToothSample(De=De, enamel_U=0.0, dentine_U=0.0, sediment=Sediment(**{**SED, "water": 0.1, **sed}),
                           beta=ToothLayers(1000), cosmic=0.15)
    now = sample(U_ra226=1.0).dose_at(1).De
    before = sample(U_ra226=2.0).dose_at(1).De
    changed = sample(U_ra226=History([1.0, 2.0], [t1]))
    assert before > now
    assert changed.age().age == pytest.approx(t1 + (De - now * t1) / before, rel=1e-9)
    more = sample(Th=History([6.0, 9.0], [t1]))
    assert more.age().age < sample().age().age
    # a measured gamma is today's and follows the contents
    g = replace(more, gamma=1.0)
    rates = {c.name: c for c in g.components()}["gamma"].profile[1]
    dry = [matrix_dose_rates(2.0, th, 1.0)["gamma"] for th in (6.0, 9.0)]
    assert rates == pytest.approx([1.0, dry[1] / dry[0]])
    assert g.sediment.activities()["Th232"].value == pytest.approx(6 * 4.057)


def test_histories_are_saved_and_read_back(tmp_path):
    s = _external_only(History([(0.1, 0.02), 0.3], [(20, 3)], gradual=True), De=(50, 2),
                       cosmic=cosmic_history(History([3.0, 0.5], [30], gradual=True), density=1.8, lat_deg=4.6,
                                             lon_deg=-74.1, altitude_m=2600.0))
    back = load_record(save_record(s, tmp_path / "s.json"))
    assert back.sediment.water == s.sediment.water and back.cosmic == s.cosmic
    assert back.age().age == s.age().age
    # two exact dates were read back as a value and its error up to 0.4
    two = _external_only(History([0.1, 0.3, 0.2], [20, 60]))
    record = to_record(two)
    assert from_record(record).sediment.water == two.sediment.water
    record["sample"]["sediment"]["water"] |= {"breaks": {"value": 20.0, "sigma": 60.0}}
    del record["sample"]["sediment"]["water"]["break_errors"]
    assert from_record(record).sediment.water == two.sediment.water


def test_composition_of_the_layers_with_its_error():
    kw = dict(De=(60.0, 0.0), enamel_U=0.5, dentine_U=20.0, sediment=Sediment(**SED, water=0.1), cosmic=0.15,  # noqa: C408
              k_alpha=0.13)
    plain = ToothSample(beta=ToothLayers(1000), **kw)
    same = ToothSample(beta=ToothLayers(1000, dentine_mineral=0.7, sediment_calcite=0.0), **kw)
    assert same.age().age == pytest.approx(plain.age().age, rel=1e-9)
    half = ToothSample(beta=ToothLayers(1000, sediment_calcite=0.5), **kw)
    by_hand = ToothSample(beta=ToothLayers(1000, sediment=mixture("m", [(SILICA, 1), (CALCITE, 1)])), **kw)
    assert half.age().age == pytest.approx(by_hand.age().age, rel=1e-9) != plain.age().age
    for transport in ("one-group", "geant4"):
        s = ToothSample(beta=ToothLayers(1000, dentine_mineral=(0.7, 0.1), sediment_calcite=(0.2, 0.2),
                                         transport=transport), alpha_escape=True, **kw)
        b = s.error_budget()
        assert {r.key for r in b.rows} == {"geo_dentine_mineral", "geo_sediment_calcite"}
        assert 0 < b.sigma < 0.01 * b.age  # it matters little
        assert s.age_mc(n=20, seed=1).n_failed == 0
    with pytest.raises(ValueError, match="mass fraction"):
        ToothLayers(1000, sediment_calcite=1.2)
    with pytest.raises(ValueError, match="not both"):
        ToothLayers(1000, dentine=SILICA, dentine_mineral=0.7)


def test_the_date_of_a_change_is_shared_by_the_teeth_of_a_level():
    from eprdating import joint_age

    water = History([(0.1, 0.02), (0.3, 0.05)], [(20, 4)])
    a, b = (_external_only(water, De=(d, 2.0)) for d in (50.0, 52.0))
    assert "change#0" in joint_age([a, b]).common
