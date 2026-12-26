"""JEOL JES-FA files, written here in the instrument's layout."""

import struct

import numpy as np
import pytest

from eprdating.spectra import field_for_g, read_epr, read_jeol, read_jeol_series
from eprdating.spectra.jeol import _FIELDS, _GENERATOR, _SPECTROMETER, is_jeol

F = 9.414
HEADER = 9500  # bytes before the data of a field-swept spectrum


def shape(B, amp):
    x = (B - field_for_g(2.0006, F)) / 0.3
    return amp * -2 * x / (1 + x**2) ** 2


def write_jeol(path, amps, n=2048, series=None, unit="mT", kind="complex"):
    """One spectrum per amplitude; ``series`` = (values, unit) for a .2d file."""
    head = bytearray(b"\xcd" * HEADER)

    def text(offset, s, size):
        raw = s.encode() + b"\0"
        head[offset:offset + len(raw)] = raw
        assert len(raw) <= size

    text(0, "cAcqu", 16)
    text(16, path.name[:60], 64)
    struct.pack_into("<3i", head, 84, 0 if series is None else 1, len(amps), n)
    text(96, kind, 15)
    struct.pack_into("<2f", head, 112, 331.0, 10.0)
    text(120, unit, 16)
    text(164, series[1] if series else "", 16)
    values = {"sType": "tyFA200", "modWidFin": "md2.0", "modWidCor": "md-1", "amp1_Fin": "am6.00", "amp1_Cor": "am+2",
              "amp1_timeConstant": "tc0.03", "amp2_Fin": "am1.00", "amp2_Cor": "am+0", "amp2_timeConstant": "tc0.03",
              "uFreq": "uF9414.000", "uFreqUnit": "UFMHz", "uPower": "uP2.000000 ", "uPowerUnit": "UPmW"}
    for k, (o, size) in _FIELDS.items():
        text(_SPECTROMETER + o, values.get(k, ""), size)
    struct.pack_into("<i", head, _GENERATOR + 32, 5)
    B = 331.0 + np.linspace(0, 10.0, n)
    data = b""
    for i, a in enumerate(amps):
        if series:
            data += struct.pack("<f", series[0][i]) + b"\0" * 8
        data += np.asarray(shape(B, a), "<f4").tobytes()
        if kind == "complex":
            data += np.full(n, 7.0, "<f4").tobytes()
    path.write_bytes(bytes(head) + data)
    return path, B


def test_one_spectrum(tmp_path):
    p, B = write_jeol(tmp_path / "S_50Gy", [100.0])  # JEOL files often have no extension
    assert is_jeol(p)
    s = read_epr(p)
    assert s.freq_GHz == pytest.approx(F) and s.power_mW == 2.0
    assert s.mod_amp_mT == pytest.approx(0.2) and s.gain == pytest.approx(600.0) and s.time_constant_ms == 30.0
    assert s.params["accumulations"] == 5 and s.params["instrument"] == "JEOL FA200"
    np.testing.assert_allclose(s.B, B, atol=1e-4)
    np.testing.assert_allclose(s.y, shape(B, 100.0), atol=1e-3)
    assert np.all(read_jeol(p, channel=2).y == 7.0)
    real, _ = write_jeol(tmp_path / "real.0", [3.0], kind="real")
    assert np.ptp(read_epr(real).y) == pytest.approx(np.ptp(shape(B, 3.0)), rel=1e-3)
    with pytest.raises(ValueError, match="channel 2"):
        read_jeol(real, channel=2)


def test_series_file(tmp_path):
    p, B = write_jeol(tmp_path / "power.1.2d", [1.0, 2.0, 3.0], series=([1.0, 4.0, 9.0], "mW"))
    items = read_jeol_series(p)
    assert [s.power_mW for s in items] == [1.0, 4.0, 9.0]
    assert [round(np.ptp(s.y) / np.ptp(shape(B, 1.0)), 3) for s in items] == [1.0, 2.0, 3.0]
    with pytest.raises(ValueError, match="holds 3 spectra"):
        read_epr(p)
    assert read_jeol(p, trace=2).params["series_value"] == 9.0


def test_what_is_not_a_field_sweep(tmp_path):
    p, _ = write_jeol(tmp_path / "endor", [1.0], unit="MHz")
    with pytest.raises(ValueError, match="not a field sweep"):
        read_epr(p)
    text = tmp_path / "columns.txt"
    text.write_text("\n".join(f"{3300 + i} {i}" for i in range(4000)))
    assert not is_jeol(text) and not is_jeol(tmp_path) and read_epr(text).B.size == 4000
    with pytest.raises(ValueError, match="not a JEOL"):
        read_jeol(text)
