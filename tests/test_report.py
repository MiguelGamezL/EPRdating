"""Records and reports of a calculation."""

import json
from dataclasses import replace

import numpy as np
import pytest

pytest.importorskip("matplotlib").use("Agg")

from eprdating import (
    History,
    LinearUptake,
    Sediment,
    ToothLayers,
    ToothSample,
    UseriesData,
    USESRSample,
    fit_dose_response,
    load_record,
    save_record,
    sediment_material,
    write_report,
)
from eprdating.report import Aliquot, checklist, render_report
from eprdating.spectra import Intensity, Spectrum


@pytest.fixture
def tooth():
    return ToothSample(
        De=(60, 3), enamel_U=(0.5, 0.05), dentine_U=(20, 2),
        sediment=Sediment(U=(2, 0.1), Th=6, K=(1, 0.05), water=History([(0.1, 0.05), (0.3, 0.1)], [20])),
        beta=ToothLayers(enamel_um=(1000, 100), strip_outer_um=50, sediment=sediment_material(0.5, 0.5)),
        cosmic=0.2, uptake_dentine=LinearUptake())


@pytest.fixture
def epr():
    D = np.array([0, 50, 100, 200, 400.0])
    I = 0.01 * (D + 60)
    drc = fit_dose_response(D, I * [1.01, 1, 0.99, 1, 1], "LIN", sigma=np.full(5, 0.01))
    B = np.linspace(330, 341, 50)
    s = Spectrum(B=B, scans=np.zeros((4, 50)), name="s", freq_GHz=9.43, power_mW=2.0)
    aliquots = [Aliquot(d, Intensity(i, 0.01, "template", (331.0, 341.0), p_noise=0.001), [s], mass_mg=50.0)
                for d, i in zip(D, I, strict=True)]
    return drc, aliquots


def test_record_round_trip(tooth, tmp_path):
    back = load_record(save_record(tooth, tmp_path / "s.json"))
    assert back.age().age == tooth.age().age
    assert back.sediment.water == tooth.sediment.water
    us = USESRSample(tooth=tooth, enamel=UseriesData((0.3, 0.01), (1.2, 0.02)))
    assert load_record(save_record(us, tmp_path / "u.json")).age().age == us.age().age
    text = (tmp_path / "s.json").read_text(encoding="utf-8")
    assert json.loads(text)["sample"]["partition"] is None  # the package's table is not copied
    with pytest.raises(TypeError):
        save_record(3, tmp_path / "x.json")
    (tmp_path / "bad.json").write_text('{"sample": {"class": "Popen"}}')
    with pytest.raises(ValueError, match="unknown class"):
        load_record(tmp_path / "bad.json")
    (tmp_path / "new.json").write_text(json.dumps({"record": 99, "sample": {}}))
    with pytest.raises(ValueError, match="newer"):
        load_record(tmp_path / "new.json")


def test_report_holds_the_sample(tooth, epr, tmp_path):
    drc, aliquots = epr
    p = write_report(tmp_path / "r.html", tooth, dose_response=drc, aliquots=aliquots, n=30,
                     name="S1 </script> & co", notes="a\nb", lang="es")
    text = p.read_text(encoding="utf-8")
    assert '<html lang="es">' in text and "Dosis equivalente" in text and "Agua del sedimento, valor 2 de su historia" in text
    assert "S1 &lt;/script&gt;" in text
    assert text.count("<script") == text.count("</script>") == 1
    assert "http" not in text.split("<main>")[0]  # nothing is loaded from outside
    assert load_record(p).age().age == tooth.age().age


def test_report_of_one_part(tooth, epr):
    drc, aliquots = epr
    only_de = render_report(dose_response=drc, aliquots=aliquots)
    assert "Equivalent dose" in only_de and "Dose rates" not in only_de and "Age" not in only_de.split("<main>")[1]
    only_sed = render_report(tooth.sediment)
    assert "Bq/kg" in only_sed and "Equivalent dose" not in only_sed
    rate = render_report(replace(tooth, De=None), time=(50, 5), n=20)
    assert "Mean dose rate" in rate and "Burial time" in rate
    known = render_report(De=(60, 3), dose_rate={"beta": (0.4, 0.02), "gamma": (0.8, 0.05)})
    assert "50.0 ±" in known and "obtained elsewhere" in known
    with pytest.raises(ValueError, match="time"):
        render_report(replace(tooth, De=None))
    with pytest.raises(ValueError, match="nothing to report"):
        render_report()


def test_report_without_solution(tooth):
    us = USESRSample(tooth=replace(tooth, De=(5, 0.5)), dentine=UseriesData((0.9, 0.01), (1.2, 0.02)))
    assert "no solution" in render_report(us, n=5)


def test_checklist(tooth, epr):
    _, aliquots = epr
    got = dict(checklist(tooth, aliquots=aliquots))
    assert got["Equivalent dose De"] == "given"
    assert got["Sediment U, Th and K"] == "no sigma"  # Th without uncertainty
    assert got["Thickness removed from each side"] == "no sigma"
    assert got["Mass of each aliquot"] == "given"
    assert got["Microwave frequency and power of each spectrum"] == "given"
    aliquots[0].mass_mg = None
    assert dict(checklist(tooth, aliquots=aliquots))["Mass of each aliquot"] == "missing"
    assert "missing" in dict(checklist(tooth)).values()  # no EPR data
