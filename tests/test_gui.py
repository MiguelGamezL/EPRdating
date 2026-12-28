"""The interface, driven from code with synthetic files."""

import json

import numpy as np
import pytest

pytest.importorskip("ipywidgets")
import matplotlib

matplotlib.use("Agg")

from eprdating.gui import app
from eprdating.gui.de import dose_from_name
from eprdating.gui.gamma import guess_role
from eprdating.spectra import field_for_g

FREQ = 9.43
DE_TRUE = 40.0


def write_dat(path, amp, rng, nscans=4, shift_mT=0.0, n=512, sweep_G=500.0):
    """A .dat/.par pair in the UNAL format (field in G, by default 512 points over 50 mT)."""
    BG = np.linspace(3355.0 - sweep_G / 2, 3355.0 + sweep_G / 2, n)
    B = BG / 10
    c = field_for_g(2.0006, FREQ) + shift_mT
    x = (B - c) / (0.5 * np.sqrt(3) / 2)
    shape = -2 * x / (1 + x**2) ** 2
    shape /= np.ptp(shape)
    lines, k = [], 0
    for _ in range(nscans):
        y = 3.6 + amp * shape + 0.05 * rng.standard_normal(B.size)
        for i, (b, v) in enumerate(zip(BG, y, strict=True)):
            lines.append(f"{k} {i} {b:.6f} {v * 1e-6:.6E} 1")
            k += 1
    path.write_text("\n".join(lines))
    path.with_suffix(".par").write_text(
        f"N : {n}\nCF : 3355.0\nCF_ : 3355.0\nSW : {sweep_G}\nNscans : {nscans}\nFreq : {FREQ}\nRG : 30\n")
    return path


@pytest.fixture
def series(tmp_path):
    rng = np.random.default_rng(3)
    paths = []
    for d in (0, 50, 100, 150, 200, 250):
        amp = 0.004 * (d + DE_TRUE)
        paths.append(write_dat(tmp_path / f"S_{d}Gy_19mW.dat", amp, rng, shift_mT=rng.normal(0, 0.05)))
    paths.append(write_dat(tmp_path / "S_100Gy_19mW_repeat.dat", 0.004 * (100 + DE_TRUE), rng, nscans=1))
    return tmp_path, paths


def test_names():
    assert dose_from_name("S_200Gy_19mW.dat") == "200"
    assert dose_from_name("tooth_12,5 Gy.DSC") == "12.5"
    assert dose_from_name("S_3_19mW_4SCAN.dat") == ""
    assert dose_from_name("KGa_50kGy.DSC") == "50000"
    assert dose_from_name("KGa_50kGy.DSC", "kGy") == "50"
    assert dose_from_name("S_200Gy.dat", "kGy") == "0.2"
    assert guess_role("fondo_24h.txt") == "background"
    assert guess_role("RGU1_24h.Spe") == "U"
    assert guess_role("RGTh1.Spe") == "Th"
    assert guess_role("K_24h.txt") == "K"
    assert guess_role("corte0_24h.txt") is None


def test_de_tab_from_files_to_age_tab(series):
    folder, _paths = series
    a = app()
    de = a.de
    de.folder.value = str(folder)
    de.load_folder.click()  # .par companions are skipped
    assert len(de.spectra) == 7 and "S_0Gy_19mW.dat" in de.rows
    de.group_by_dose()  # the 100 Gy repeat joins its aliquot
    res = de.compute()
    assert len(res) == 6
    rep = next(r for r in res if r["dose_Gy"] == 100)
    assert rep["n_repeats"] == 2 and rep["chi2_red"] is not None
    assert all(r["p_noise"] is not None for r in res)
    d = de.drc
    assert d.model == "LIN" and abs(d.De - DE_TRUE) < 3 * d.De_sigma
    assert a.age.De.value_widget.value == pytest.approx(d.De, rel=1e-3)  # flowed into the Age tab
    assert "Equivalent dose De" in de.fit_text.value and "data:image/png" in de.fit_out.value

    de.set_point("150 Gy", False)
    de.fit()
    assert de.drc.dose.size == 5
    de.model.value = "SSE"
    de.fit_btn.click()
    assert de.drc.model == "SSE"
    de.weights.value = "1/I^2"
    de.fit()
    assert "scatter" in de.fit_text.value and de.settings()["fit"]["weights"] == "1/I^2"
    assert np.allclose(de.drc.sigma, np.abs(de.drc.intensity))
    de.weights.value = "none"
    de.fit()
    assert de.drc.sigma is None and "equal weights" in de.fit_text.value
    de.weights.value = "errors"

    s = de.settings()
    json.dumps(s)
    assert s["window"] == {"width": 10.0, "unit": "mT", "center": 2.0023, "center_as": "g"}
    de.unit.value = "G"  # the same width in the other unit
    assert de.width.value == 100.0 and de.window().width_mT == pytest.approx(10.0)
    # the centre can be given as a field, in G or mT, and keeps its place when the unit changes
    de.center_mode.value = "G"
    assert de.center_g.value == pytest.approx(3364.9, abs=0.1)
    assert de.window().center(FREQ) == pytest.approx(336.49, abs=0.01)
    de.center_mode.value = "mT"
    assert de.center_g.value == pytest.approx(336.49, abs=0.01)
    de.center_g.value = 336.0
    de.center_mode.value = "g"
    assert de.center_g.value == pytest.approx(2.0052, abs=1e-4)
    de.center_mode.value = "G"
    de.center_g.value = 3360.0
    assert de.window().bounds(None) == pytest.approx((331.0, 341.0))
    de.compute_btn.click()
    assert "331.00-341.00 mT" in de.status.value
    assert s["fit"]["points"]["150 Gy"] is False
    assert de.results_csv().startswith("aliquot,dose_Gy")
    de.export_btn.click()
    assert "download=" in de.export_html.value


def test_compare_methods(series):
    _folder, paths = series
    de = app().de
    de.load(paths)
    de.group_by_dose()
    de.compute()
    de.set_point("250 Gy", False)
    de.compare_btn.click()
    rows = {r["method"]: r for r in de.comparison}
    assert set(rows) == {"template", "peak_to_peak", "t1_b2", "double_integral"}
    for r in rows.values():
        assert r["points"] == 5 and not r["problem"]
        assert abs(r["De_Gy"] - DE_TRUE) < 3 * r["sigma_Gy"] + 10, r
    assert "joint error" in de.compare_html.value
    de.export_btn.click()
    assert "eprdating_De_methods.csv" in de.export_html.value
    assert de.comparison_csv().startswith("method,De_Gy")
    de.compute()  # new intensities: the comparison is cleared
    assert de.comparison == [] and de.compare_html.value == ""


def test_de_tab_reports_problems_in_the_panel(series):
    _folder, paths = series
    de = app().de
    de.load(paths)
    de.set_file("S_0Gy_19mW.dat", aliquot="x")
    de.rows["S_0Gy_19mW.dat"]["dose"].value = ""
    de.compute_btn.click()  # no traceback: the message is shown
    assert "no dose" in de.status.value
    de.rows["S_0Gy_19mW.dat"]["dose"].value = "0"
    for name in de.rows:
        de.set_file(name, use=name == "S_0Gy_19mW.dat")
    de.compute_btn.click()
    assert "at least two aliquots" in de.status.value
    de.fit_btn.click()
    assert "Compute the intensities first" in de.status.value


def test_gamma_tab_to_age_tab(tmp_path):
    from test_gamma import _write, synth

    from eprdating.gamma import Calibration

    cal = Calibration((2.2, 0.35175), (0.33, 0.0004))
    specs = {
        "RGU1_24h.txt": synth({"Ra226": 4.0, "U238": 4.0}, seed=1, cal=cal),
        "RGTh1_24h.txt": synth({"Th232": 8.0}, seed=2, cal=cal),
        "RGK1_24h.txt": synth({"K": 0.448}, seed=3, cal=cal),
        "fondo_24h.txt": synth({}, seed=4, cal=cal, continuum=0.5),
        "soil_24h.txt": synth({"Ra226": 0.024, "U238": 0.024, "Th232": 0.096, "K": 0.036}, seed=5, cal=cal,
                              live=86400 * 4),
    }
    paths = []
    for name, sp in specs.items():
        p = _write(tmp_path, sp, cal)
        paths.append(p.rename(tmp_path / name))
    a = app()
    g = a.gamma
    g.load(paths)
    assert (g.sample.value, g.background.value) == ("soil_24h.txt", "fondo_24h.txt")
    assert (g.ref["U"].value, g.ref["Th"].value, g.ref["K"].value) == ("RGU1_24h.txt", "RGTh1_24h.txt",
                                                                      "RGK1_24h.txt")
    g.sample_mass.value = 600.0
    g.water.value_widget.value = 0.12
    g.analyse_btn.click()
    assert g.result is not None, g.status.value
    for el, true in (("U", 2.0), ("Th", 8.0), ("K", 3.0)):
        got = getattr(g.result, el)
        assert abs(got.value - true) < 3 * got.sigma + 0.05 * true
    assert a.age.sed_U.value_widget.value == pytest.approx(g.result.U.value, rel=1e-3)
    assert a.age.sed_water.value_widget.value == pytest.approx(0.12)
    json.dumps(g.settings())


def test_age_tab():
    a = app()
    age = a.age
    age.set_De(60.0, 6.0)
    age.n_mc.value = 50
    age.run.click()
    assert age.result is not None, age.status.value
    assert 10 < age.result.age < 200 and age.mc.samples.size > 40
    age.up_e.value = "US (give p)"
    age.p_e.value = 1.5
    age.cosmic_mode.value = "given"
    age.gamma_mode.value = "measured in situ"
    age.gamma.value_widget.value = 0.6
    age.alpha_escape.value = True
    age.compute()
    assert "dentine alpha" in age.result.components
    assert age.settings()["alpha_escape"] is True
    json.dumps(age.settings())
    age.export_btn.click()
    assert "download=" in age.export_html.value
    age.set_De(0.0, 0.0)
    age.run.click()
    assert "positive De" in age.status.value


def test_upload_values_of_ipywidgets_7_and_8(series):
    from types import SimpleNamespace

    from eprdating.gui._common import uploaded

    v8 = SimpleNamespace(value=({"name": "a.dat", "content": memoryview(b"xy")},))
    v7 = SimpleNamespace(value={"a.dat": {"metadata": {}, "content": b"xy"}})
    assert uploaded(v8) == uploaded(v7) == [("a.dat", b"xy")]
    # an upload goes through the pool, so a .dat finds its .par
    _folder, paths = series
    de = app().de
    for p in paths:
        de.pool.add_bytes(p.name, p.read_bytes())
        de.pool.add_bytes(p.with_suffix(".par").name, p.with_suffix(".par").read_bytes())
    de.load(list(de.pool.paths.values()))
    assert len(de.spectra) == 7 and all(s.freq_GHz == 9.43 for s in de.spectra.values())


def test_wide_sweep_natural_is_bridged(tmp_path):
    rng = np.random.default_rng(8)
    paths = [write_dat(tmp_path / f"S_{d}Gy.dat", 0.004 * (d + DE_TRUE), rng) for d in (50, 100, 150, 200, 250)]
    wide = {"n": 4096, "sweep_G": 5000.0}
    paths.append(write_dat(tmp_path / "S_0Gy_wide.dat", 0.004 * DE_TRUE * 1.3, rng, nscans=8, **wide))
    paths.append(write_dat(tmp_path / "S_250Gy_wide.dat", 0.004 * (250 + DE_TRUE) * 1.3, rng, nscans=8, **wide))
    de = app().de
    de.load(paths)
    de.group_by_dose()
    res = {r["aliquot"]: r for r in de.compute()}
    assert res["0 Gy"]["scale"].startswith("×")  # the wide-sweep natural is rescaled
    assert "factor" in de.status.value
    assert res["250 Gy"]["n_repeats"] == 1  # the bridge aliquot keeps its main-sweep measurement
    assert abs(de.drc.De - DE_TRUE) < 3 * de.drc.De_sigma


def _visible(widget):
    return widget.layout.display != "none"


def test_only_the_steps_of_the_goal_are_shown():
    a = app()
    assert _visible(a.home) and not _visible(a.work)
    a.choose("dose")
    assert _visible(a.de.widget) and not _visible(a.gamma.widget) and not _visible(a.age.widget)
    assert not _visible(a._step_btns["gamma"])  # a single step
    a.next.click()  # its De can be used for an age
    assert a.goal == "age" and _visible(a.age.widget)
    a.choose("all")
    a.next.click()
    assert a.step == "gamma"
    a.next.click()
    assert a.step == "age" and not _visible(a.next)
    a.choose("rate")
    assert not _visible(a.age._cards["De"]) and _visible(a.age.time)
    a.back.click()
    assert a.goal is None and _visible(a.home)
    with pytest.raises(ValueError, match="goal"):
        a.choose("other")


def test_dose_rate_alone_and_known_dose_rate():
    a = app()
    a.choose("rate")
    age = a.age
    age.n_mc.value = 30
    age.run.click()
    assert age.result.De > 0 and age.mc.samples.size == 30, age.status.value
    assert "Mean dose rate" in age.summary.value and "±" in age.summary.value
    assert "Burial time" in age.report()
    a.choose("age")
    assert age.result is None and age.summary.value == ""  # another calculation
    age.source.value = "known"
    assert not _visible(age._cards["tooth"]) and _visible(age._cards["known"])
    age.set_De(60, 3)
    age.run.click()
    assert "positive dose rate" in age.status.value
    age.known_rate.value_widget.value, age.known_rate.sigma_widget.value = 1.2, 0.1
    age.run.click()
    assert age.result.age == pytest.approx(50) and "50.0 ±" in age.summary.value
    assert "obtained elsewhere" in age.report()


def test_sediment_in_activities():
    age = app().age
    before = age._sediment()
    age.sed_unit.value = "activity"
    assert age.sed_U.value_widget.value == pytest.approx(24.7) and "Bq/kg" in age.sed_U.unit_widget.value
    after = age._sediment()
    assert after.U[0] == pytest.approx(before.U[0]) and after.K[1] == pytest.approx(before.K[1])
    # a NORM study with 226Ra only: the chain in equilibrium with it
    age.sed_U.value_widget.value = 0.0
    age.sed_Ura.value_widget.value = 24.7
    s = age._sediment()
    assert s.U[0] == pytest.approx(2.0) and s.U_ra226 is None
    age.set_sediment(before)  # written in the unit chosen
    assert age.sed_Th.value_widget.value == pytest.approx(24.34, abs=0.01)


def test_us_esr_from_the_form():
    age = app().age
    age.set_De(60, 3)
    age.n_mc.value = 5
    age.uptake_mode.value = "US"
    assert _visible(age.th_e) and not _visible(age._up_e)
    age.run.click()
    assert "²³⁰Th/²³⁴U" in age.status.value
    for box, x in ((age.th_e, 0.15), (age.th_d, 0.20)):
        box.value_widget.value, box.sigma_widget.value = x, 0.01
    age.run.click()
    assert age.result.status == "ok" and age.result.p_dentine is not None, age.status.value
    assert "US-ESR" in age.report() and "p (dentine)" in age.summary.value


def test_tooth_without_solution_at_the_values_given():
    """ARA0107 (Falguères et al. 2015): there is an age only within the errors of the ratios."""
    a = app("es")
    age = a.age
    age.set_De(286, 15)
    age.uptake_mode.value = "US-AU"
    age.n_mc.value = 60
    for box, x, s in ((age.enamel_U, 0.19, 0), (age.dentine_U, 12.67, 0), (age.th_e, 1.19, 0.30), (age.r_e, 0.791, 0.18),
                      (age.th_d, 0.964, 0.05), (age.r_d, 1.119, 0.04)):
        box.value_widget.value, box.sigma_widget.value = x, s
    age.run.click()
    assert age.result.status == "no_solution", age.status.value
    text = age.summary.value
    assert "No hay edad con los valores dados" in text and "Edad dentro de los errores" in text
    assert "de las muestras tiene solución" in text and age.out.value
    assert "No hay edad con los valores dados" in age.report()
    age.n_mc.value = 0
    age.run.click()
    assert "Edad dentro de los errores" not in age.summary.value


def test_opening_a_sample_says_what_the_form_does_not_have(tmp_path):
    from dataclasses import replace

    from eprdating import (
        ClaySample,
        Sediment,
        ToothLayers,
        ToothSample,
        UseriesData,
        USESRSample,
        write_report,
    )

    a = app("es").age
    tooth = ToothSample(De=(300, 10), enamel_U=1.0, dentine_U=(30, 2), beta=ToothLayers(enamel_um=1000),
                        sediment=Sediment(U=2, Th=6, K=1, water=0.1), cosmic=0.15, gamma=0.5)
    us = USESRSample(tooth, enamel=UseriesData(0.9, 1.3), dentine=UseriesData(1.2, 1.4))
    f = write_report(tmp_path / "r.html", us, model="US-AU", n=0, budget=False)
    a.open_file(f)
    assert a.uptake_mode.value == "US-AU" and "Muestra cargada" in a.status.value  # the model of the report
    assert a.sample().age("US-AU").age == pytest.approx(us.age("US-AU").age, rel=1e-9)

    cement = replace(tooth, cementum_U=10.0, beta=ToothLayers(enamel_um=1000, cementum_um=500))
    names = a.fill(replace(us, tooth=cement, cementum=UseriesData(0.5, 1.3)))
    assert names == ["²³⁰Th/²³⁴U del cemento"] and names[0] in a.status.value and "warn" in a.status.value
    assert "Densidad del esmalte" in a.fill(replace(tooth, beta=ToothLayers(enamel_um=1000, enamel_density=2.8)))
    assert a.fill(replace(tooth, u234_u238_is="initial", u234_u238_dentine=1.3)) == ["algunas opciones del cálculo"]
    assert a.fill(tooth) == []

    a.fill(replace(tooth, De=None))  # the De of the sample before does not stay
    assert a.De.value_widget.value == 0

    c = app().clay
    clay = ClaySample(De=(2e5, 1e4), sediment=Sediment(U=3, Th=10, K=0.5, water=0.1), quartz=0.2, quartz_radius_um=30)
    assert c.fill(clay) == [] and c.sample().age().age == pytest.approx(clay.age().age, rel=1e-9)
    assert c.fill(replace(clay, alpha_range_um=25.0)) == ["some options of the calculation"]


def test_language_changes_everything_shown(series):
    _folder, paths = series
    a = app("es")
    a.de.load(paths)
    a.de.group_by_dose()
    a.de.compute()
    assert a.de.compute_btn.description == "Calcular intensidades"
    assert "alícuotas" in a.de.status.value and "Dosis equivalente De" in a.de.fit_text.value
    De = a.de.drc.De
    a.de.model.value = "SSE"
    a.set_language("en")
    assert a.de.compute_btn.description == "Compute intensities"
    assert "Equivalent dose De" in a.de.fit_text.value and a.de.drc.De == De  # shown again, not fitted again
    assert a.de.model.value == "SSE" and a.age.gamma_mode.value == "from the sediment"
    from eprdating import get_language

    assert get_language() == "en"  # the language of the app is its own


def test_report_has_the_spectra_behind_the_age_and_opens_again(series, tmp_path):
    _folder, paths = series
    a = app("es")
    a.de.load(paths)
    a.de.group_by_dose()
    a.de.set_file("S_50Gy_19mW.dat", mass_mg=100)
    a.de.compute_btn.click()  # intensities per mg cannot be mixed with raw ones
    assert "masa de todas" in a.de.status.value
    for name in a.de.rows:
        a.de.set_file(name, mass_mg=100)
    a.de.compute()
    assert "Reporte de datación ESR" in a.de.report()
    a.age.n_mc.value = 20
    a.age.enamel_U.value_widget.value = 0.7
    a.age.compute()
    a.meta.name.value = "Diente 1/2"
    text = a.age.report()
    assert "Diente 1/2" in text and "Intensidades" in text and "9.43" in text
    a.age.export_btn.click()
    assert 'download="Diente_1_2_report.html"' in a.age.export_html.value
    a.age.set_De(80, 4)  # typed by hand: the spectra are not behind it
    a.age.compute()
    assert "Intensidades" not in a.age.report()

    p = tmp_path / "r.html"
    p.write_text(text, encoding="utf-8")
    b = app().age
    b.open_file(p)
    assert b.enamel_U.value_widget.value == 0.7
    b.n_mc.value = 0
    b.compute()
    assert b.result.De == pytest.approx(a.de.drc.De, rel=1e-3)


def test_opening_a_sample_the_form_cannot_hold(tmp_path):
    from eprdating import History, Sediment, ToothLayers, ToothSample, save_record

    s = ToothSample(De=(60, 3), enamel_U=0.5, dentine_U=10, sediment=Sediment(U=2, water=History([0.1, 0.3, 0.1], [20, 40])),
                    beta=ToothLayers(enamel_um=1000), cosmic=0.2)
    age = app().age
    age._guard(lambda: age.open_file(save_record(s, tmp_path / "s.json")), "open")
    assert "compute it from code" in age.status.value


def test_jeol_files_without_extension(tmp_path):
    from test_jeol import write_jeol

    for i, d in enumerate((0, 100, 200)):
        write_jeol(tmp_path / f"tooth_{d}Gy", [1.0 + i])
    (tmp_path / "notes").write_text("not a spectrum")
    de = app().de
    de.folder.value = str(tmp_path)
    de.load_folder.click()
    assert len(de.spectra) == 3 and "3 spectra" in de.status.value


# ------------------------------------------------ clays, tables of samples and plans


def test_age_of_a_clay(tmp_path):
    a = app()
    a.choose("clay")
    c = a.clay
    c.run.click()
    assert "positive De" in c.status.value
    c.set_De(334e3, 47e3)
    c.n_mc.value = 100
    c.quartz.value_widget.value, c.radius.value_widget.value = 0.1, 0.0
    c.run.click()
    assert "radius" in c.status.value
    c.radius.value_widget.value = 80.0
    c.run.click()
    assert c.result is not None, c.status.value
    assert " Ma" in c.summary.value
    assert "334 ± 47 kGy" in c.summary.value
    assert c.sample().De == (334e3, 47e3)
    age = c.result.age
    c.sed_unit.value = "activity"  # the same rock in Bq/kg
    assert c.compute().age == pytest.approx(age, rel=1e-4)
    path = tmp_path / "k.html"
    path.write_text(c.report(), encoding="utf-8")
    other = app("es").clay
    other.open_file(path)
    other.n_mc.value = 0
    assert other.compute().age == pytest.approx(age, rel=1e-4)
    assert "Ma" in other.summary.value
    assert json.loads(json.dumps(c.settings()))["age_Ma"] == pytest.approx(age / 1e3)


def test_a_clay_is_not_a_tooth(tmp_path):
    from eprdating import ClaySample, Sediment, save_record

    p = tmp_path / "k.json"
    save_record(ClaySample(De=1e5, sediment=Sediment(U=1, Th=1, K=1), quartz=0.3, quartz_radius_um=50, clay=0.6), p)
    a = app()
    with pytest.raises(ValueError, match="does not hold a tooth"):
        a.age.open_file(p)
    a.clay.open_file(p)
    assert a.clay.other.value_widget.value == pytest.approx(0.1)
    assert a.clay.sample().age().age == pytest.approx(
        ClaySample(De=1e5, sediment=Sediment(U=1, Th=1, K=1), quartz=0.3, quartz_radius_um=50, clay=0.6).age().age)


def test_doses_in_kGy_go_to_the_clay(tmp_path):
    rng = np.random.default_rng(3)
    paths = [write_dat(tmp_path / f"K_{d}kGy.dat", 0.004 * (d + DE_TRUE), rng) for d in (0, 50, 100, 150, 200, 250)]
    a = app()
    a.choose("dose")
    a.de.load(paths)
    assert a.de.dose_unit.value == "kGy"
    assert a.de.rows["K_50kGy.dat"]["dose"].value == "50"
    a.de.compute()
    assert "kGy" in a.de.fit_text.value
    assert "clay" in a.next.description
    assert a.clay.De.value_widget.value == pytest.approx(DE_TRUE, rel=0.1)
    assert a.age.De.value_widget.value == pytest.approx(1e3 * a.clay.De.value_widget.value)
    De = a.de.drc.De
    a.de.dose_unit.value = "Gy"
    assert a.de.rows["K_50kGy.dat"]["dose"].value == "50000"
    assert a.de.drc.De == pytest.approx(1e3 * De, rel=1e-3)
    a.de.dose_unit.value = "kGy"
    a.next.click()
    assert a.goal == "clay"
    a.clay.n_mc.value = 0
    a.clay.compute()
    report = a.clay.report()
    assert "Dose (kGy)" in report  # the curve measured goes in the report
    assert "K_50kGy" in report


def test_linear_part_is_tested(series):
    _, paths = series
    d = app().de
    d.load(paths)
    d.model.value = "SSE"
    d.compute()
    assert "F-test" in d.fit_text.value


def test_table_of_samples(tmp_path):
    from eprdating.batch import template

    p = tmp_path / "t.csv"
    lines = template("tooth").splitlines()
    second = lines[1].replace("T1", "T2", 1).replace(",60,", ",66,", 1)
    wrong = lines[1].replace("T1", "T3", 1).replace(",60,", ",x,", 1)
    p.write_text("\n".join([lines[0], lines[1], second, wrong]), encoding="utf-8")
    a = app()
    a.choose("table")
    b = a.batch
    b.run.click()
    assert "Upload a table first" in b.status.value
    b.load(p)
    assert "2 / 3" in b.summary.value
    assert "T3" in b.summary.value
    assert "Joint age, A" in b.joint_html.value
    sigma = b.joints["A"].sigma
    b.calibration.value = 5.0
    b.run.click()
    assert b.joints["A"].sigma > sigma
    a.set_language("es")
    assert "Edad conjunta, A" in b.joint_html.value
    assert "Dosis equivalente" in b.summary.value
    b.export_btn.click()
    assert "ages_report.html" in b.export_html.value
    b.with_joint.value = False
    b.run.click()
    assert b.joints == {}


def test_table_from_a_workbook(tmp_path):
    openpyxl = pytest.importorskip("openpyxl")
    book = openpyxl.Workbook()
    for r in (["sample", "De", "De_err", "dose_rate"], ["A", 60, 3.5, 1.2], ["B", 70.5, None, 1.2], [None] * 4):
        book.active.append(r)
    book.save(tmp_path / "t.xlsx")
    b = app().batch
    b.load(tmp_path / "t.xlsx")
    assert [r.age for r in b.result] == pytest.approx([50, 58.75])
    assert b.result[0].De.sigma == 3.5


def test_plan_of_a_series(series):
    _, paths = series
    a = app()
    a.choose("plan")
    p = a.plan
    assert p.from_fit.layout.display == "none"  # nothing measured yet
    p.compute()
    assert "Expected error" in p.summary.value
    assert p.doses_csv().splitlines()[0] == "aliquot,dose_Gy"
    assert len(p.doses_csv().splitlines()) == 11
    error = p.plan.relative
    p.mine.value = "0, 25, 50, 75, 100, 125 150 175; 200 225"
    p.compare.click()
    assert p.other.relative > error
    assert "With your doses" in p.mine_html.value
    p.mine.value = "0, a"
    p.compare.click()
    assert "only numbers" in p.status.value
    p.unit.value = "kGy"
    assert p.De.value_widget.value == pytest.approx(0.1)
    assert p.compute().relative == pytest.approx(error, rel=0.05)
    a.de.load(paths)
    a.de.compute()
    a.choose("plan")
    assert p.from_fit.layout.display is None
    p.from_fit.click()
    assert (p.model.value, p.unit.value) == ("LIN", "Gy")
    assert p.De.value_widget.value == pytest.approx(a.de.drc.De, rel=1e-3)
    assert p.compute() is p.plan


def test_water_that_was_different_and_composition(tmp_path):
    from eprdating import History, Sediment, ToothLayers, ToothSample, save_record

    s = ToothSample(De=(60, 3), enamel_U=(0.5, 0.05), dentine_U=(10, 1), cosmic=0.2,
                    sediment=Sediment(U=2, Th=6, K=1, water=History([(0.1, 0.02), (0.3, 0.05)], [(20, 3)], gradual=True)),
                    beta=ToothLayers(enamel_um=1000, radius_mm=(5, 1), dentine_mineral=(0.65, 0.05),
                                     sediment_calcite=(0.3, 0.1)))
    age = app().age
    age.open_file(save_record(s, tmp_path / "s.json"))
    back = age.sample()
    assert back.sediment.water == s.sediment.water
    assert back.beta.radius_mm == (5, 1)
    assert back.beta.dentine_mineral == (0.65, 0.05) and back.beta.sediment_calcite == (0.3, 0.1)
    assert age.settings()["past_water"]["date_ka"] == [20.0, 3.0]
    age.past.date.value_widget.value = 0.0
    assert not isinstance(age.sample().sediment.water, History)


def test_clay_with_uranium_that_entered_steadily(tmp_path):
    from eprdating import ClaySample, History, LinearUptake, Sediment, save_record
    from eprdating.gui.clay import ClayPanel

    c = ClaySample(De=(334e3, 47e3), sediment=Sediment(U=11.5, Th=25.3, K=0.02, water=History([0.1, 0.3], [(2000, 500)])),
                   uptake=LinearUptake())
    panel = ClayPanel()
    panel.open_file(save_record(c, tmp_path / "c.json"))
    back = panel.sample()
    assert back.uptake == c.uptake and back.sediment.water == c.sediment.water
    assert back.age().age == pytest.approx(c.age().age)
    assert panel.compute().age == pytest.approx(c.age().age)
