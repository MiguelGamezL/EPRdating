"""Ages of the samples of a table."""

import os
import subprocess
import sys

import pytest

from eprdating import (
    ClaySample,
    Sediment,
    ToothSample,
    USESRSample,
    joint_age,
    language,
    run_batch,
    write_batch_report,
    write_template,
)
from eprdating.batch import COLUMNS, main, read_table, sample_from_row, template
from eprdating.record import load_records
from eprdating.report import render_batch_report, write_report

TOOTH = {"sample": "T1", "De": "60", "De_err": "3", "enamel_U": "0.5", "enamel_U_err": "0.05", "dentine_U": "20",
         "dentine_U_err": "2", "enamel_um": "1000", "enamel_um_err": "100", "cosmic": "0.2", "cosmic_err": "0.02",
         "sed_U": "2", "sed_U_err": "0.1", "sed_Th": "6", "sed_Th_err": "0.3", "sed_K": "1", "sed_K_err": "0.05",
         "sed_water": "0.1", "sed_water_err": "0.05"}
CLAY = {"sample": "K1", "material": "clay", "De": "334000", "De_err": "47000", "sed_U": "11.5", "sed_U_err": "0.6",
        "sed_Th": "25.3", "sed_Th_err": "1.3", "sed_K": "0.02", "sed_water": "0.05", "sed_water_err": "0.02",
        "quartz": "0.1", "quartz_radius_um": "80"}


def test_template_is_a_valid_table(tmp_path):
    for sep in (",", ";"):
        b = run_batch(write_template(tmp_path / "t.csv", sep=sep))
        assert not b.problems
        assert [r.unit for r in b] == ["ka", "Ma"]
        assert [type(r.sample) for r in b] == [ToothSample, ClaySample]
    ages = {sep: [r.age for r in run_batch(template("both", sep))] for sep in ",;"}
    assert ages[","] == pytest.approx(ages[";"])
    with language("es"):
        assert "dosis equivalente" in template()
    assert len(run_batch(template("clay"))) == 1


US = {"model": "US", "u234_u238_enamel": "1.3", "u234_u238_enamel_err": "0.02", "th230_u234_enamel": "0.3",
      "th230_u234_enamel_err": "0.01", "u234_u238_dentine": "1.3", "u234_u238_dentine_err": "0.02",
      "th230_u234_dentine": "0.3", "th230_u234_dentine_err": "0.01"}
SITE = {"depth_m": "1.5", "overburden_density": "1.9", "latitude": "4.6", "longitude": "-74.1", "altitude_m": "2600"}
ACTIVITY = {"sed_U238_Bq": "24.7", "sed_Ra226_Bq": "24.7", "sed_Th232_Bq": "24.3", "sed_K40_Bq": "316"}
CEMENTUM = {"cementum_um": "200", "cementum_U": "15", "cementum_water": "0.1", "u234_u238_cementum": "1.3",
            "th230_u234_cementum": "0.3"}


@pytest.mark.parametrize("name", [c for c in COLUMNS if c not in ("sample", "level", "material", "dose_rate")])
def test_every_column_is_used(name):
    """A column that is announced and then ignored would be a silent error."""
    def without(row, *stems):
        return {k: v for k, v in row.items() if not k.startswith(stems)}

    row = dict(TOOTH)
    if name in ("quartz", "quartz_radius_um", "clay", "U_in_clay", "Th_in_clay", "radon", "thoron", "rock_uptake"):
        row = dict(CLAY)
    elif name.startswith("past_water"):
        row |= {"past_water": "0.4", "past_water_date": "20"}
    elif name in SITE:
        row = {**without(row, "cosmic"), **SITE}
    elif name in ACTIVITY:
        row = {**without(row, "sed_U", "sed_Th", "sed_K"), **ACTIVITY}
    elif name in US or name in CEMENTUM or name.startswith("radon_loss"):
        row |= US | (CEMENTUM if "cementum" in name else {})
    other = {"model": "CSUS", "uptake_enamel": "LU", "uptake_dentine": "0.5", "uptake_cementum": "LU",
             "factors": "adamiec_aitken_1998", "clay": "0.8", "quartz": "0.15", "longitude": "100",
             "beta_transport": "geant4", "rock_uptake": "LU", "past_water_gradual": "yes",
             "tooth_radius_mm": "5"}.get(name)
    if name == "uptake_cementum":
        row |= CEMENTUM
        row = without(row, "u234_u238", "th230_u234")
    if other is None:
        other = str(0.8 * float(row[name])) if name in row else "0.3"
    if name == "model":
        a, b = run_batch([row, {**row, name: other}])
        assert (a.model, b.model) == ("US", "CSUS")
        assert a.age != b.age
    else:
        assert sample_from_row(row) != sample_from_row({**row, name: other})


def test_same_age_as_by_hand():
    by_hand = sample_from_row(TOOTH)
    r = run_batch([TOOTH])[0]
    assert r.age == pytest.approx(by_hand.age().age)
    assert r.sigma == pytest.approx(by_hand.error_budget().sigma)
    assert r.low == pytest.approx(r.age - r.sigma)
    mc = run_batch([TOOTH], n=400, seed=3)[0]
    assert mc.sigma == pytest.approx(r.sigma, rel=0.15)
    assert run_batch({"x": by_hand})["x"].age == pytest.approx(r.age)


def test_known_dose_rate_and_error_in_the_cell():
    r = run_batch("sample,De,dose_rate\nA,60 ± 3,1.2 ± 0.1\n")["A"]
    assert r.age == pytest.approx(50)
    assert r.sigma == pytest.approx(50 * (0.05**2 + (0.1 / 1.2) ** 2) ** 0.5, rel=0.05)


def test_u_series_rows():
    b = run_batch([{**TOOTH, **US}])
    assert not b.problems, b.summary()
    assert isinstance(b[0].sample, USESRSample)
    assert 20 < b[0].age < 120


@pytest.mark.parametrize(("change", "message"), [
    ({"enamel_um": ""}, "enamel_um"),
    ({"sed_U": "two"}, "not a number"),
    ({"material": "wood"}, "tooth or clay"),
    ({"quartz": "0.2"}, "not for this material"),
    ({"uptake_enamel": "XU"}, "EU, LU"),
    ({"past_water": "0.4"}, "past_water_date"),
    ({"past_water": "0.4", "past_water_date": "20", "past_water_gradual": "maybe"}, "yes or no"),
    ({"th230_u234_enamel": "0.3"}, "US, US-AU, AU or CSUS in model"),
])
def test_a_wrong_row_does_not_stop_the_others(change, message):
    b = run_batch([TOOTH, {**TOOTH, "sample": "bad", **change}, {**TOOTH, "sample": "T3"}])
    assert [r.name for r in b.dated] == ["T1", "T3"]
    assert message in b["bad"].problem
    assert message in b.summary()


def test_wrong_tables():
    with pytest.raises(ValueError, match="did you mean sed_U"):
        run_batch("sample,sedU\nA,2\n")
    with pytest.raises(ValueError, match="column called sample"):
        run_batch("De,dose_rate\n60,1\n")
    with pytest.raises(ValueError, match="empty"):
        run_batch("sample,De\n")


def test_tables_of_other_programs(tmp_path):
    text = "sample;De;De_err;dose_rate\nniña;60,5;3,2;1,2\n;;;\n"
    p = tmp_path / "excel.csv"
    p.write_bytes(text.encode("cp1252"))
    r = run_batch(p)[0]
    assert r.name == "niña"
    assert r.De.value == 60.5
    p.write_text("\ufeff" + text, encoding="utf-8")
    assert run_batch(p)[0].age == pytest.approx(r.age)
    assert read_table(p)[0]["De_err"].startswith("3")


def test_levels_and_joint_age(tmp_path):
    rows = [{**TOOTH, "level": "A"}, {**TOOTH, "sample": "T2", "level": "A", "De": "64"},
            {**TOOTH, "sample": "T3", "level": "B", "De": "90"}]
    b = run_batch(rows)
    joint = b.joint()
    assert list(joint) == ["A"]  # a level with one tooth has no joint age
    same = joint_age({r.name: r.sample for r in b if r.level == "A"})
    assert joint["A"].age == pytest.approx(same.age)
    html = render_batch_report(b)
    assert "Joint age, A" in html
    path = write_batch_report(tmp_path / "all.html", b, lang="es", site="Cueva")
    assert "Edad conjunta, A" in path.read_text(encoding="utf-8")
    back = load_records(path)
    assert list(back) == ["T1", "T2", "T3"]
    assert back["T3"].age().age == pytest.approx(b["T3"].age)


def test_report_shows_the_rows_with_problems():
    b = run_batch([TOOTH, CLAY, {**TOOTH, "sample": "bad", "sed_U": "x"}])
    html = render_batch_report(b)
    assert "is not a number" in html
    assert "2 / 3" in html
    assert "Age (Ma)" in html or "Ma" in html


def test_report_of_a_clay(tmp_path):
    clay = sample_from_row(CLAY)
    text = write_report(tmp_path / "k.html", clay, n=100, name="K1").read_text(encoding="utf-8")
    for x in ("6.19", "Ma", "334", "kGy", "Quartz grain radius", "alpha, uranium"):
        assert x in text, x
    assert isinstance(load_records(tmp_path / "k.html")["sample"], ClaySample)
    text = write_report(tmp_path / "k.html", clay, n=100, lang="es").read_text(encoding="utf-8")
    for x in ("Radio de los granos de cuarzo", "alfa, uranio"):
        assert x in text, x


def test_command_line(tmp_path, capsys):
    p = tmp_path / "t.csv"
    assert main([str(p), "--template", "both"]) == 0
    assert main([str(p), "-o", str(tmp_path / "ages.csv")]) == 0
    out = (tmp_path / "ages.csv").read_text(encoding="utf-8")
    assert "main_error_source" in out
    assert "T1" in capsys.readouterr().out


def test_module_runs(tmp_path):
    write_template(tmp_path / "t.csv")
    r = subprocess.run([sys.executable, "-m", "eprdating", str(tmp_path / "t.csv")], capture_output=True, text=True,
                       encoding="utf-8", env={**os.environ, "PYTHONIOENCODING": "utf-8"}, check=False)
    assert r.returncode == 0, r.stderr
    assert "2 of 2 samples dated" in r.stdout
    assert "Warning" not in r.stderr


def test_sediment_by_activity():
    row = {k: v for k, v in TOOTH.items() if not k.startswith(("sed_U", "sed_Th", "sed_K"))}
    s = sample_from_row({**row, **ACTIVITY}).sediment
    assert isinstance(s, Sediment)
    assert (s.U.value, s.Th.value, s.K.value) == pytest.approx((2, 6, 1), rel=0.02)


def test_tables_in_excel(tmp_path):
    pytest.importorskip("openpyxl")
    from eprdating.batch import main

    ages = {}
    for name in ("t.csv", "t.xlsx"):
        for sep in (",", ";"):
            f = write_template(tmp_path / name, "both", sep)
            r = run_batch(f)
            assert len(r.dated) == 2 and not r.problems
            ages[name, sep] = [x.age for x in r.dated]
            r.to_csv(tmp_path / f"out-{name}", sep)
    assert len({tuple(x) for x in ages.values()}) == 1
    from openpyxl import load_workbook

    rows = list(load_workbook(tmp_path / "out-t.xlsx").active.iter_rows(values_only=True))
    assert len(rows) == 3 and any(isinstance(x, float) for x in rows[1])
    (tmp_path / "bad.xlsx").write_text("sample,De")
    for table in ("bad.xlsx", "missing.csv"):
        with pytest.raises(SystemExit) as e:
            main([str(tmp_path / table)])
        assert e.value.code == 2
