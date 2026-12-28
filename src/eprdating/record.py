"""Records: every input of a calculation in a file that can be read back.

    from eprdating import load_record, save_record

    save_record(tooth, "S1.json")          # or a USESRSample, a Sediment…
    load_record("S1.json").age()           # the same sample, the same age

The reports of :mod:`eprdating.report` carry the same record, so
``load_record("report.html")`` also gives the sample back. All fields are
written, defaults included: a record keeps its meaning if a default changes
in a later version. Records hold data only; reading one runs no code.
"""

from __future__ import annotations

import dataclasses
import json
import re
from pathlib import Path

from ._types import Value
from .age import ToothSample
from .beta import BetaGeometry
from .clay import ClaySample
from .dose_rate import Sediment
from .history import History
from .onegroup import Material, ToothLayers
from .series import load_partition
from .uptake import AUModel, DelayedUptake, USModel
from .usesr import UseriesData, USESRSample

FORMAT = 1
_CLASSES = {c.__name__: c for c in (AUModel, BetaGeometry, ClaySample, DelayedUptake, History, Material, Sediment, ToothLayers, ToothSample,
                                    USESRSample, USModel, UseriesData)}


def _encode(x):
    if isinstance(x, Value):
        return {"value": x.value, "sigma": x.sigma}
    if isinstance(x, tuple) and len(x) == 2 and all(isinstance(v, (int, float)) for v in x):
        return {"value": float(x[0]), "sigma": float(x[1])}
    if type(x).__name__ in _CLASSES and dataclasses.is_dataclass(x):
        out = {"class": type(x).__name__}
        for f in dataclasses.fields(x):
            if f.name.startswith("_"):
                continue
            v = getattr(x, f.name)
            if f.name == "partition" and v is not None and v == load_partition():
                v = None  # the package's own table, loaded on first use
            if isinstance(x, History) and isinstance(v, tuple):
                v = list(v)  # two dates are not a value with its error
            out[f.name] = _encode(v)
        return out
    if isinstance(x, dict):
        return {str(k): _encode(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_encode(v) for v in x]
    if x is None or isinstance(x, (bool, int, str)):
        return x
    return float(x)


def _decode(x):
    if isinstance(x, list):
        return [_decode(v) for v in x]
    if not isinstance(x, dict):
        return x
    if set(x) == {"value", "sigma"}:
        return Value(x["value"], x["sigma"])
    if "class" not in x:
        return {k: _decode(v) for k, v in x.items()}
    cls = _CLASSES.get(x["class"])
    if cls is None:
        raise ValueError(f"unknown class {x['class']!r} in the record")
    known = {f.name for f in dataclasses.fields(cls)}
    kw = {k: _decode(v) for k, v in x.items() if k != "class" and k in known}
    if cls is History and isinstance(kw.get("breaks"), Value):  # written by 0.3 or 0.4: two dates
        kw["breaks"] = [kw["breaks"].value, kw["breaks"].sigma]
    return cls(**kw)


def to_record(sample, **extra) -> dict:
    """``sample`` as plain data (JSON types); ``extra`` entries are added."""
    from . import __version__

    if type(sample).__name__ not in _CLASSES:
        raise TypeError(f"cannot record a {type(sample).__name__}")
    return {"record": FORMAT, "eprdating": __version__, "sample": _encode(sample), **extra}


def from_record(record: dict):
    """The object stored by :func:`to_record`."""
    if not isinstance(record, dict) or "sample" not in record:
        raise ValueError("not an EPRdating record")
    if record.get("record", 0) > FORMAT:
        raise ValueError("the record was written by a newer EPRdating; update the package to read it")
    return _decode(record["sample"])


def save_record(sample, path: str | Path, **extra) -> Path:
    """Write the record of ``sample`` as JSON."""
    path = Path(path)
    path.write_text(json.dumps(to_record(sample, **extra), indent=2, ensure_ascii=False), encoding="utf-8")
    return path


_IN_REPORT = re.compile(r'<script type="application/json" id="eprdating-record">(.*?)</script>', re.DOTALL)


def _read(path: str | Path) -> dict:
    text = Path(path).read_text(encoding="utf-8")
    if text.lstrip().startswith("<"):
        m = _IN_REPORT.search(text)
        if m is None:
            raise ValueError(f"{path}: this report holds no sample record")
        text = m.group(1)
    return json.loads(text)


def load_record(path: str | Path):
    """Read a sample back from a record (``.json``) or a report (``.html``)."""
    return from_record(_read(path))


def record_model(path: str | Path) -> str | None:
    """Uptake model of the US-ESR age of a report, if the file says it."""
    return _read(path).get("model")


def load_records(path: str | Path) -> dict[str, object]:
    """All the samples of a report made with
    :func:`~eprdating.report.write_batch_report`, by name."""
    record = _read(path)
    if "samples" not in record:
        return {"sample": from_record(record)}
    return {k: from_record({**record, "sample": s}) for k, s in record["samples"].items()}


__all__ = ["from_record", "load_record", "load_records", "save_record", "to_record"]
