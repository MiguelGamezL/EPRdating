"""Recompute published ESR tooth ages (benchmark in the spirit of DRAC's validation).

Inputs and published ages are in ``published/*.json`` (format in
``published/SCHEMA.md``), transcribed from the papers and checked
independently against the sources. ``published_cases.py`` translates them
with the conventions of the program each study used. See
``PUBLISHED_FINDINGS.md``.
"""

import math
from dataclasses import replace

import pytest
from published_cases import (
    AU_MODELS,
    UPTAKE_SOLVED,
    benchmark,
    build,
    late_dentine_p,
    load_studies,
    recompute,
)

from eprdating.usesr import UseriesData, solve_n, solve_p

pytestmark = pytest.mark.validation

STUDIES = load_studies()
ROWS = benchmark()
COMPARED = [r for r in ROWS if not r.get("excluded") and r.get("ours")]


def _dev(r):
    return 100 * (r["ours"] / r["published"] - 1)


def _published_sigma(r):
    s = next(x for x in STUDIES[r["study"]]["samples"] if x["sample"] == r["sample"])
    a = s["published"]["ages_ka"][r["model"]]
    up = a[1]
    down = a[2] if len(a) > 2 and a[2] is not None else a[1]
    f = 0.5 if r["study"].startswith("dirks") else 1.0  # Dirks et al. print 2σ
    return f * (up if r["ours"] > r["published"] else down)


def test_benchmark_size():
    assert len({r["study"] for r in COMPARED}) == 9
    assert len(COMPARED) == 58


def test_every_age_within_ten_percent():
    worst = max(COMPARED, key=lambda r: abs(_dev(r)))
    assert abs(_dev(worst)) < 10, worst


def test_most_ages_within_five_percent_and_one_sigma():
    assert sum(abs(_dev(r)) <= 5 for r in COMPARED) >= 0.75 * len(COMPARED)
    inside = sum(abs(r["ours"] - r["published"]) <= _published_sigma(r) for r in COMPARED)
    assert inside >= len(COMPARED) - 2


def test_systematic_offset():
    # EPRdating's beta doses are a few % higher than DATA's and USESR's
    mean = sum(_dev(r) for r in COMPARED) / len(COMPARED)
    assert -5 < mean < -1


@pytest.mark.parametrize("study,lo,hi", [
    ("richard2023_lovedale", -4, 0),          # DATA, EU
    ("duval2019_khok_sung", -6, 1),           # DATA, US and CS-US
    ("bahain2020_tourville_cenieh", -4.5, -2.5),
    ("bahain2020_tourville_mnhn", -7, 3.5),   # USESR, Rn loss per tissue
    ("dirks2017_rising_star", -8, -1),        # USESR, 234U/238U ~6
    ("rizal2020_ngandong", -7, -2.5),
    ("duval2021_olieboomspoort", -1.5, 0),
    ("falgueres2025_fumane", -10, 0.5),
    ("carvajal2011_aguazuque", 2, 5),         # ROSY, external dose only
])
def test_study_ranges(study, lo, hi):
    d = [_dev(r) for r in COMPARED if r["study"] == study]
    assert d and lo < min(d) and max(d) < hi, d


def test_khok_sung_late_dentine_uptake():
    # as in the synthetic cases, a dentine much later than its enamel has a p
    # that does not give back the measured 230Th/234U; the enamel p always do
    st = STUDIES["duval2019_khok_sung"]
    flagged = [s["sample"] for s in st["samples"] if late_dentine_p(s)]
    assert len(flagged) == 9
    assert not any(x.startswith("3548") for x in flagged)  # dentine not late
    late = [r for r in ROWS if r["study"] == "duval2019_khok_sung" and "dentine p" in (r.get("excluded") or "")]
    # where the dentine carries U (3545, 3547, 3549) the age depends on that p
    assert max(_dev(r) for r in late) > 10


def test_lovedale_dose_components():
    # DATA's U-series screen: 234U/238U back-corrected with the closed-system age
    st = STUDIES["richard2023_lovedale"]
    for s in st["samples"]:
        res = recompute(build(st, s))["EU"]
        pub = s["published"]["dose_rates_uGy_a"]
        dr = res["dose_rates"]
        assert dr["internal"] == pytest.approx(pub["internal"][0], rel=0.04)
        assert dr["beta_dentine"] == pytest.approx(pub["beta_dentine"][0], rel=0.06)
        assert dr["gamma_cosmic"] == pytest.approx(pub["gamma_cosmic"][0], abs=1)


def test_carvajal_external_dose():
    st = STUDIES["carvajal2011_aguazuque"]
    rc = build(st, st["samples"][0])
    rates = {c.name: c.rate * 1000 for c in rc.tooth.components()}
    assert rates["gamma"] == pytest.approx(347.31, rel=0.03)
    assert rates["cosmic"] == pytest.approx(251.0)


def test_excluded_cases_are_documented():
    for sid, st in STUDIES.items():
        if not st.get("benchmark"):
            assert st.get("benchmark_reason"), sid
    assert any(r.get("excluded", "").startswith("the printed dentine U") for r in ROWS)
    assert all(math.isfinite(r["ours"]) for r in COMPARED)


def test_au_esr_ages():
    """AU-ESR (Shao et al. 2012) in Fumane: the same offset as the US-ESR ages of the study."""
    rows = [r for r in benchmark(AU_MODELS) if r["model"].upper() in AU_MODELS]
    assert len(rows) == 4 and all(r["status"] == "ok" for r in rows)
    mean = sum(_dev(r) for r in rows) / 4
    us = [_dev(r) for r in COMPARED if r["study"] == "falgueres2025_fumane"]
    assert mean == pytest.approx(sum(us) / len(us), abs=2.0)
    assert max(abs(_dev(r)) for r in rows) < 12


# ---- AU-ESR: Arago (Falguères et al. 2015) and Italian sites (Bahain et al. 2021) ----------------

AU_STUDIES = {k: s for k, s in STUDIES.items() if s.get("au_benchmark")}
AU_ROWS = benchmark(set(UPTAKE_SOLVED), flag="au_benchmark")


def _tissues(study, sample):
    """(tissue, published parameter, error, 230Th/234U, 234U/238U) at the published age."""
    pub = sample["published"]
    for tissue, key in (("enamel", "p_enamel"), ("dentine", "p_dentine"), ("dentine2_or_cementum", "p_cementum")):
        if pub.get(key) and sample.get(tissue):
            t = sample[tissue]
            yield tissue, pub[key][0], pub[key][1] or 0.0, t["th230_u234"][0], t["u234_u238"][0]


def test_au_uptake_parameters():
    """n and p at the published age: they depend on the U-series data only."""
    n, p, missed = [], [], []
    for sid, st in AU_STUDIES.items():
        for s in st["samples"]:
            if s["sample"].startswith("Po2012"):
                continue  # printed in the opposite order, see the next test
            T = next(iter(s["published"]["ages_ka"].values()))[0]
            for tissue, value, err, th, r in _tissues(st, s):
                au = abs(value) < 0.01
                ours = solve_n(T, th, r) if au else solve_p(T, th, r)
                (n if au else p).append(ours)
                half_digit = {"falgueres2015_arago": 5e-4}.get(sid, 5e-5) if au else 5e-3
                if ours is None or abs(ours - value) > max(err, half_digit):
                    missed.append((s["sample"], tissue))
    assert (len(n), len(p)) == (25, 55)
    # ARA0107: ratios out of the range of the model, see below; VN1201: at the bound p = -1, with
    # an apparent U-series age of the dentine (217 ka) above the ESR age (208 ka); VN1203: -0.93
    # against -0.898 ± 0.024
    assert missed == [("VN1201", "enamel"), ("VN1201", "dentine"), ("VN1203", "enamel"), ("ARA0107", "enamel")]


def test_polledrara_parameters_in_the_opposite_order():
    for s in AU_STUDIES["bahain2021_italy"]["samples"]:
        if s["sample"].startswith("Po2012"):
            T, pub = s["published"]["ages_ka"]["US"][0], s["published"]
            for tissue, other in (("enamel", "p_dentine"), ("dentine", "p_enamel")):
                ours = solve_p(T, s[tissue]["th230_u234"][0], s[tissue]["u234_u238"][0])
                assert ours == pytest.approx(pub[other][0], abs=pub[other][1])


def test_au_esr_studies():
    """Ages of the teeth with cementum: nothing has to be supplied for the sediment beta."""
    rows = [r for r in AU_ROWS if not r.get("excluded")]
    au = {r["sample"]: _dev(r) for r in rows if r["model"].upper() in AU_MODELS and r["ours"]}
    us = {r["sample"]: _dev(r) for r in rows if r["model"] == "US"}
    assert (len(au), len(us), len(rows)) == (6, 9, 16)
    assert -6.5 < min(au.values()) and max(au.values()) < 0
    assert -4.5 < sum(au.values()) / 6 < -2.5
    assert min(us, key=us.get) == "SN1002" and us.pop("SN1002") > -11
    assert -4.5 < min(us.values()) and max(us.values()) < 1.5
    assert [r["sample"] for r in rows if not r["ours"]] == ["ARA0107"]


def test_age_within_the_errors_when_the_ratios_have_no_solution():
    """ARA0107: 230Th/234U = 1.19 ± 0.30 cannot be reached with 234U/238U = 0.791,
    but it can within their errors, and the Monte Carlo gives the published age."""
    st = AU_STUDIES["falgueres2015_arago"]
    s = next(x for x in st["samples"] if x["sample"] == "ARA0107")
    us = build(st, s).us
    res = us.age(model="US-AU")
    assert res.status == "no_solution" and "age_mc" in res.summary()
    ratios = {t: UseriesData(tuple(s[k]["th230_u234"]), tuple(s[k]["u234_u238"]))
              for t, k in (("enamel", "enamel"), ("dentine", "dentine"), ("cementum", "dentine2_or_cementum"))}
    mc = replace(us, tooth=replace(us.tooth, De=(286, 15), gamma=(0.436, 0.052)), **ratios).age_mc(
        300, seed=1, model="US-AU")
    assert mc.marginal and "nominal inputs have none" in mc.summary()
    assert abs(mc.mean - 396) < 57
