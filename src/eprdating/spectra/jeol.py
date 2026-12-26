"""JEOL JES-FA / JES-X3 spectra.

One binary file per measurement, often without an extension (``.0``, ``.1.2d``
or nothing), little-endian: a header (sizes, field axis), general and
spectrometer parameters as fixed-length strings, accumulation, processing
parameters and the data as 32-bit floats. The layout follows EasySpin's
``eprload_jeol`` (S. Stoll, MIT licence), written from JEOL's description.

Each spectrum holds the two lock-in channels. Channel 1 (first harmonic) is
the first-derivative spectrum and the one read by default. A number and its
power of ten are stored apart: a modulation ``md2.0`` ``md-1`` is 0.2 mT, an
amplitude ``am6.00`` ``am+3`` a gain of 6000.

Files with several spectra (``.2d``: a power or temperature series) are read
with :func:`read_jeol_series`; :func:`read_jeol` takes one of them with
``trace``. The field axis is the one of the file; when a Mn2+ marker was used
to calibrate it, correct the axis before giving the window a g-value.

Checked on the JES-FA200 files of EasySpin's collection
(``tests/validation/test_epr_files_easyspin.py``).
"""

from __future__ import annotations

import struct
from pathlib import Path

import numpy as np

from .io import Spectrum

_SPECTROMETER = 0x18AC  # start of the spectrometer block
_GENERATOR = 0x205C  # start of the generator block (accumulations)
#: offsets inside the spectrometer block: name -> (offset, length)
_FIELDS = {
    "sType": (0, 12), "centerField": (80, 16), "sweepWidFin": (96, 16), "sweepWidCor": (112, 16),
    "sweepFTime": (160, 16), "modFreq": (432, 16), "modWidFin": (448, 16), "modWidCor": (464, 16),
    "amp1_receiver": (496, 16), "amp1_Fin": (528, 16), "amp1_Cor": (544, 16), "amp1_timeConstant": (560, 16),
    "amp2_receiver": (592, 16), "amp2_Fin": (624, 16), "amp2_Cor": (640, 16), "amp2_timeConstant": (656, 16),
    "uFreq": (840, 16), "uFreqUnit": (856, 8), "uPower": (864, 16), "uPowerUnit": (880, 8),
}
_GHZ = {"GHz": 1.0, "MHz": 1e-3, "kHz": 1e-6}
_MW = {"W": 1e3, "mW": 1.0, "uW": 1e-3, "nW": 1e-6}
_MT = {"mT": 1.0, "G": 0.1, "T": 1e3}


def _text(b: bytes) -> str:
    return b.split(b"\0", 1)[0].decode("latin-1").strip()


def _header(b: bytes) -> dict | None:
    """Sizes and axis, or None if ``b`` does not look like a JEOL file."""
    if len(b) < _GENERATOR + 80:
        return None
    kind = _text(b[96:111])
    aux, n_sets, length = struct.unpack_from("<3i", b, 84)
    if kind not in ("real", "complex", "imagi") or n_sets < 1 or length < 2:
        return None
    channels = 2 if kind == "complex" else 1
    lead = {1: 3, 12: 36}.get(aux, 0) if n_sets > 1 else 0  # floats before each spectrum of a series
    size = 4 * n_sets * (lead + channels * length)
    if size > len(b) - _GENERATOR:
        return None
    x0, dx = struct.unpack_from("<2f", b, 112)
    return {"process": _text(b[:16]), "name": _text(b[16:80]), "sets": n_sets, "length": length, "channels": channels,
            "lead": lead, "data_offset": len(b) - size, "x0": x0, "dx": dx, "x_unit": _text(b[120:136]),
            "z_unit": _text(b[164:180])}


def is_jeol(path: str | Path) -> bool:
    """Whether ``path`` is a JEOL JES-FA / JES-X3 file (from its header)."""
    path = Path(path)
    if not path.is_file():
        return False
    size = path.stat().st_size
    if size < _GENERATOR + 80 or size > 2**30:
        return False
    with path.open("rb") as fh:
        head = fh.read(180)
    kind = _text(head[96:111])
    n_sets, length = struct.unpack_from("<2i", head, 88)
    return (kind in ("real", "complex", "imagi") and n_sets > 0 and length > 1
            and 4 * n_sets * length < size and _text(head[120:136]) != "")


def _number(text: str) -> float | None:
    """The number of a field such as ``md2.0``, ``uF9414.075`` or ``am+3``."""
    s = text.strip().lstrip("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ")
    try:
        return float(s)
    except ValueError:
        return None


def _parameters(b: bytes) -> dict:
    return {k: _text(b[_SPECTROMETER + o:_SPECTROMETER + o + n]) for k, (o, n) in _FIELDS.items()}


def _scaled(p: dict, key: str) -> float | None:
    """``Fin`` × 10^``Cor`` (value and power of ten are stored apart)."""
    v, e = _number(p[f"{key}Fin"]), _number(p[f"{key}Cor"])
    return None if v is None else v * 10.0 ** (e or 0.0)


def _unit(text: str, table: dict[str, float]) -> float | None:
    return next((k for u, k in sorted(table.items(), key=lambda kv: -len(kv[0])) if text.endswith(u)), None)


def read_jeol_series(path: str | Path, channel: int = 1) -> list[Spectrum]:
    """Every spectrum of a JEOL file (one, or a ``.2d`` series in which the
    microwave power or the temperature changes: ``params["series_value"]``,
    in ``params["series_unit"]``). ``channel``: lock-in channel, 1 or 2."""
    path = Path(path)
    b = path.read_bytes()
    h = _header(b)
    if h is None:
        raise ValueError(f"{path}: not a JEOL JES-FA/JES-X3 file")
    if h["x_unit"] not in _MT:
        raise ValueError(f"{path}: the axis is in {h['x_unit'] or 'unknown units'}, not a field sweep (e.g. ENDOR)")
    if channel not in (1, 2) or channel > h["channels"]:
        raise ValueError(f"{path}: channel {channel} is not in the file")
    p = _parameters(b)
    n, lead, nch = h["length"], h["lead"], h["channels"]
    a = np.frombuffer(b, "<f4", count=h["sets"] * (lead + nch * n), offset=h["data_offset"]).reshape(h["sets"], -1)
    B = (h["x0"] + np.linspace(0.0, h["dx"], n)) * _MT[h["x_unit"]]
    acc = struct.unpack_from("<i", b, _GENERATOR + 32)[0]
    freq, fu = _number(p["uFreq"]), _unit(p["uFreqUnit"], _GHZ)
    power, pu = _number(p["uPower"]), _unit(p["uPowerUnit"], _MW)
    power_mW = power * pu if power is not None and pu else None
    tc = _number(p[f"amp{channel}_timeConstant"])
    order = np.argsort(B, kind="stable")
    out = []
    for i, row in enumerate(a):
        params: dict[str, object] = {"instrument": "JEOL " + p["sType"].removeprefix("ty"), "process": h["process"],
                                     "accumulations": acc, **p}
        mw = power_mW
        if lead:
            value = float(row[0])
            params["series_value"], params["series_unit"] = value, h["z_unit"]
            if h["z_unit"] in _MW:
                mw = value * _MW[h["z_unit"]]
        y = np.asarray(row[lead + (channel - 1) * n:lead + channel * n], float)
        out.append(Spectrum(
            B=B[order], scans=y[order][None, :], name=path.name + (f"#{i}" if h["sets"] > 1 else ""), params=params,
            freq_GHz=freq * fu if freq is not None and fu else None, power_mW=mw,
            gain=_scaled(p, f"amp{channel}_"), mod_amp_mT=_scaled(p, "modWid"),
            time_constant_ms=None if tc is None else 1e3 * tc))
    return out


def read_jeol(path: str | Path, trace: int | None = None, channel: int = 1) -> Spectrum:
    """Read one spectrum of a JEOL JES-FA / JES-X3 file.

    trace   : which spectrum of a series file (from 0); not needed when the
              file holds one spectrum.
    channel : lock-in channel; 1 is the first-derivative spectrum.
    """
    spectra = read_jeol_series(path, channel)
    if trace is None:
        if len(spectra) > 1:
            raise ValueError(f"{path}: holds {len(spectra)} spectra; choose one with trace=0…{len(spectra) - 1} "
                             "or read them all with read_jeol_series")
        trace = 0
    return spectra[trace]


__all__ = ["is_jeol", "read_jeol", "read_jeol_series"]
