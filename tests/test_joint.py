"""Joint age of several samples."""

from dataclasses import replace

import numpy as np
import pytest

from eprdating import ClaySample, Sediment, ToothLayers, ToothSample, combine_ages, joint_age


@pytest.fixture
def teeth():
    t = ToothSample(De=(60, 3), enamel_U=(0.5, 0.05), dentine_U=(20, 2),
                    sediment=Sediment(U=(2, 0.1), Th=(6, 0.3), K=(1, 0.05), water=(0.1, 0.05)),
                    beta=ToothLayers(enamel_um=(1000, 100)), cosmic=(0.2, 0.02))
    return {"T1": t, "T2": replace(t, De=(64, 3), dentine_U=(18, 2)), "T3": replace(t, De=(58, 3), enamel_U=(0.4, 0.05))}


def test_shared_errors_are_not_averaged(teeth):
    j = joint_age(teeth)
    assert "sed_water" in j.common
    assert "De" not in j.common
    assert j.consistent
    assert j.sigma == pytest.approx(np.hypot(j.sigma_own, j.sigma_common))
    assert j.sigma > combine_ages([(a, s) for a, s in zip(j.ages, j.total, strict=True)]).sigma
    assert min(j.ages) < j.age < max(j.ages)
    assert sum(j.weights) == pytest.approx(1)
    assert "Joint age" in j.summary()


def test_many_samples_do_not_beat_the_shared_error(teeth):
    few = joint_age([teeth["T1"]] * 2)
    many = joint_age([teeth["T1"]] * 12)
    assert many.sigma_common == pytest.approx(few.sigma_common, rel=1e-6)
    assert many.sigma_own == pytest.approx(few.sigma_own * np.sqrt(2 / 12), rel=1e-3)


def test_inputs_measured_apart_are_not_shared(teeth):
    other = replace(teeth["T2"], sediment=Sediment(U=(2.2, 0.1), Th=(6, 0.3), K=(1, 0.05), water=(0.1, 0.05)))
    j = joint_age([teeth["T1"], other])
    assert "sed_U" not in j.common
    assert "sed_Th" in j.common
    assert joint_age([teeth["T1"], other], common=["sed_water"]).common == ["sed_water"]


def test_calibration_of_the_doses(teeth):
    j, k = joint_age(teeth), joint_age(teeth, dose_calibration=0.03)
    assert k.sigma > j.sigma
    assert k.age == pytest.approx(j.age, rel=0.02)


def test_a_sample_of_another_age(teeth):
    j = joint_age({**teeth, "old": replace(teeth["T1"], De=(100, 4))})
    assert not j.consistent
    assert j.extra_scatter > 0
    d = dict(zip(j.names, j.departures(), strict=True))
    assert max(d, key=d.get) == "old"
    assert "scatter" in j.summary()


def test_ages_already_calculated():
    j = combine_ages([(50, 3), (54, 4)])
    w = np.array([1 / 9, 1 / 16])
    assert j.age == pytest.approx((w @ [50, 54]) / w.sum())
    assert j.sigma == pytest.approx(w.sum() ** -0.5)
    assert combine_ages({"a": (50, 3), "b": (54, 4)}, common_error=0.05).sigma > j.sigma
    with pytest.raises(ValueError, match="two"):
        combine_ages([(50, 3)])


def test_clays_in_millions_of_years():
    c = ClaySample(De=(334e3, 30e3), sediment=Sediment(U=(11.5, 0.6), Th=(25.3, 1.3), K=0.02, water=(0.05, 0.02)))
    j = joint_age({"a": c, "b": replace(c, De=(350e3, 30e3))})
    assert j.unit == "Ma"
    assert " Ma" in j.summary()


def test_the_extra_scatter_is_recovered():
    rng = np.random.default_rng(5)
    found = [combine_ages([(a, 2.0) for a in rng.normal(100, np.hypot(2, 6), 15)]).extra_scatter for _ in range(60)]
    assert np.median(found) == pytest.approx(6, rel=0.15)
