"""Bruker and JEOL readers on EasySpin's collection of real files.

Not copied into this repository::

    git clone --depth 1 https://github.com/StollLab/EasySpin
    EPRDATING_EASYSPIN_FILES=EasySpin/tests/eprfiles pytest -m validation

The same measurements stored in two formats must give the same spectrum.
"""

import os
from pathlib import Path

import numpy as np
import pytest

from eprdating.spectra import g_for_field, read_epr, read_jeol_series

pytestmark = pytest.mark.validation
D = os.environ.get("EPRDATING_EASYSPIN_FILES")

PAIRS = [
    ("strong1.dsc", "strong1esp.par"),  # BES3T vs ESP (int32, other scale)
    ("esp.par", "win.par"),  # ESP vs WinEPR
    ("be3tintlit.dsc", "bes3tint.dsc"),  # little vs big endian
]


def _p(name):
    if not D:
        pytest.skip("set EPRDATING_EASYSPIN_FILES to EasySpin's tests/eprfiles")
    return Path(D) / name


@pytest.mark.parametrize("a,b", PAIRS)
def test_same_measurement_in_two_formats(a, b):
    x, y = read_epr(_p(a)), read_epr(_p(b))
    np.testing.assert_allclose(x.B, y.B)
    assert np.corrcoef(x.y, y.y)[0, 1] > 0.9999


@pytest.mark.parametrize("name,freq", [("E580_Xepr26b6_cwX_WillMyers.DSC", 9.487074), ("EMX_field1d.par", 9.702),
                                       ("99090211.dsc", 9.80963), ("frem_gly.par", 9.766096)])
def test_parameters(name, freq):
    s = read_epr(_p(name))
    assert s.freq_GHz == pytest.approx(freq)
    assert np.isfinite(s.y).all() and np.ptp(s.y) > 0
    assert 300 < s.B.mean() < 400  # X-band field sweeps, in mT


def test_jeol_parameters():
    # the file name repeats what the operator set: 1 mW, TC 1E-2 s, MA 2.5E-2 mT, gain 5E2
    s = read_epr(_p("jeol/C60"))
    assert s.freq_GHz == pytest.approx(9.450247) and s.power_mW == pytest.approx(1.0, rel=0.01)
    assert (s.time_constant_ms, s.mod_amp_mT, s.gain) == pytest.approx((10.0, 0.025, 500.0))
    assert s.B[0] == pytest.approx(335.709, abs=1e-3) and s.B[-1] == pytest.approx(338.709, abs=1e-3)
    i, j = np.argmax(s.y), np.argmin(s.y)
    assert float(g_for_field((s.B[i] + s.B[j]) / 2, s.freq_GHz)) == pytest.approx(2.0024, abs=2e-4)


def test_jeol_series():
    power = read_jeol_series(_p("jeol/t0_power.1.2d"))
    assert [s.power_mW for s in power[:3]] == [191.0, 181.0, 171.0] and len(power) == 20
    warm = read_jeol_series(_p("jeol/jeol-CuSO4_HItemp.0.2d"))
    assert [s.params["series_value"] for s in warm[:3]] == [50.0, 60.0, 70.0] and warm[0].params["series_unit"] == "C"
