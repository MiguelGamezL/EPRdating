"""Many samples at once, from a table.

    from eprdating import run_batch, write_template

    write_template("samples.csv")            # a table to fill in, with one example
    r = run_batch("samples.csv")
    print(r.summary())
    r.to_csv("ages.csv")

or from a terminal::

    python -m eprdating samples.csv -o ages.csv

The table is a CSV file with one sample per row and the column names of
:data:`COLUMNS`; the error of a quantity goes in a column with ``_err`` after
its name. Commas, semicolons or tabs separate the columns, and decimal commas
are understood when the columns are not separated by commas, as spreadsheets in
Spanish save them. Rows that start with ``#`` are comments. An empty cell takes
the default value of :class:`~eprdating.ToothSample` or
:class:`~eprdating.ClaySample`.

A row with a problem does not stop the others: it is reported in the result.
Samples with the same ``level`` can be combined with
:meth:`BatchResult.joint`.
"""

from __future__ import annotations

import csv
import difflib
import io
import math
import warnings
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from zipfile import BadZipFile

import numpy as np

from ._types import Value, format_value
from .age import ToothSample, age_from_dose_rate
from .budget import error_budget, label_of
from .clay import ClaySample
from .dose_rate import Sediment, cosmic_dose_rate
from .history import History
from .i18n import tr
from .joint import JointAge, joint_age
from .onegroup import ToothLayers
from .uptake import USModel
from .usesr import UseriesData, USESRSample

#: column -> (description, unit, example for a tooth, example for a clay)
COLUMNS: dict[str, tuple[str, str, str, str]] = {
    "sample": ("name of the sample", "", "T1", "K1"),
    "level": ("samples of the same level have the same text", "", "A", ""),
    "material": ("tooth (default) or clay", "", "tooth", "clay"),
    "De": ("equivalent dose", "Gy", "60", "334000"),
    "dose_rate": ("total dose rate, if it is already known", "Gy/ka", "", ""),
    "sed_U": ("U of the sediment", "µg/g", "2.0", "11.5"),
    "sed_Th": ("Th of the sediment", "µg/g", "6.0", "25.3"),
    "sed_K": ("K of the sediment", "%", "1.0", "0.02"),
    "sed_U_ra226": ("U from 226Ra, if measured apart", "µg/g", "", ""),
    "sed_U238_Bq": ("238U of the sediment, instead of sed_U", "Bq/kg", "", ""),
    "sed_Ra226_Bq": ("226Ra of the sediment", "Bq/kg", "", ""),
    "sed_Th232_Bq": ("232Th of the sediment, instead of sed_Th", "Bq/kg", "", ""),
    "sed_K40_Bq": ("40K of the sediment, instead of sed_K", "Bq/kg", "", ""),
    "sed_water": ("water of the sediment, mass of water / dry mass", "", "0.10", "0.05"),
    "past_water": ("water of the sediment before past_water_date, if it was different", "", "", ""),
    "past_water_date": ("when the water changed, before present", "ka", "", ""),
    "past_water_gradual": ("yes if the water changed little by little from that date to today", "", "", ""),
    "gamma": ("gamma dose rate measured in situ", "Gy/ka", "", ""),
    "cosmic": ("cosmic dose rate, instead of the depth and the site", "Gy/ka", "", ""),
    "depth_m": ("depth", "m", "1.5", ""),
    "overburden_density": ("density of the overburden", "g/cm³", "1.9", ""),
    "latitude": ("latitude", "°", "4.6", ""),
    "longitude": ("longitude", "°", "-74.1", ""),
    "altitude_m": ("altitude", "m", "2600", ""),
    "k_alpha": ("alpha efficiency", "", "", ""),
    "enamel_U": ("U of the enamel", "µg/g", "0.5", ""),
    "dentine_U": ("U of the dentine", "µg/g", "20", ""),
    "cementum_U": ("U of the cementum", "µg/g", "", ""),
    "enamel_um": ("initial enamel thickness", "µm", "1000", ""),
    "dentine_um": ("dentine thickness", "µm", "", ""),
    "cementum_um": ("cementum thickness", "µm", "", ""),
    "removed_outer_um": ("enamel removed from the outer side", "µm", "50", ""),
    "removed_inner_um": ("enamel removed from the inner side", "µm", "50", ""),
    "enamel_water": ("water of the enamel", "", "", ""),
    "dentine_water": ("water of the dentine", "", "0.05", ""),
    "cementum_water": ("water of the cementum", "", "", ""),
    "uptake_enamel": ("EU, LU or the value of p", "", "LU", ""),
    "uptake_dentine": ("EU, LU or the value of p", "", "LU", ""),
    "uptake_cementum": ("EU, LU or the value of p", "", "", ""),
    "tooth_radius_mm": ("radius of curvature of the outer enamel surface; empty for plane layers", "mm", "", ""),
    "dentine_mineral": ("mass fraction of mineral in the dentine (0.7 by default)", "", "", ""),
    "sediment_calcite": ("mass fraction of calcite in the dry sediment", "", "", ""),
    "beta_transport": ("beta attenuation: one-group (default) or geant4", "", "", ""),
    "model": ("US, US-AU, AU or CSUS to obtain the uptake from the U-series ratios", "", "", ""),
    "u234_u238_enamel": ("234U/238U of the enamel", "", "", ""),
    "u234_u238_dentine": ("234U/238U of the dentine", "", "", ""),
    "u234_u238_cementum": ("234U/238U of the cementum", "", "", ""),
    "th230_u234_enamel": ("230Th/234U of the enamel", "", "", ""),
    "th230_u234_dentine": ("230Th/234U of the dentine", "", "", ""),
    "th230_u234_cementum": ("230Th/234U of the cementum", "", "", ""),
    "radon_loss_enamel": ("radon loss of the enamel, 0 to 1", "", "", ""),
    "radon_loss_dentine": ("radon loss of the dentine, 0 to 1", "", "", ""),
    "radon_loss_cementum": ("radon loss of the cementum, 0 to 1", "", "", ""),
    "quartz": ("clays: mass fraction of quartz", "", "", "0.10"),
    "quartz_radius_um": ("clays: mean radius of the quartz grains", "µm", "", "80"),
    "clay": ("clays: mass fraction of clay", "", "", ""),
    "U_in_clay": ("clays: fraction of the U whose alphas reach the clay", "", "", ""),
    "Th_in_clay": ("clays: fraction of the Th whose alphas reach the clay", "", "", ""),
    "radon": ("clays: 222Rn activity over its parent's", "", "", ""),
    "thoron": ("clays: 220Rn activity over its parent's", "", "", ""),
    "rock_uptake": ("clays: how the U entered: EU (there since the start, default), LU (steadily) or p", "", "", ""),
    "factors": ("set of conversion factors", "", "", ""),
}
#: columns that are not a measured quantity: no error
_TEXT = {"sample", "level", "material", "uptake_enamel", "uptake_dentine", "uptake_cementum", "model", "factors",
         "beta_transport", "past_water_gradual", "rock_uptake"}
_NO_ERROR = _TEXT | {"depth_m", "overburden_density", "latitude", "longitude", "altitude_m"}
_ERRORS = {"De": ("3", "47000"), "sed_U": ("0.1", "0.6"), "sed_Th": ("0.3", "1.3"), "sed_K": ("0.05", ""),
           "sed_water": ("0.05", "0.02"), "enamel_U": ("0.05", ""), "dentine_U": ("2", ""), "enamel_um": ("100", ""),
           "removed_outer_um": ("20", ""), "removed_inner_um": ("20", "")}
_TOOTH_ONLY = ("enamel", "dentine", "cementum", "removed", "uptake", "model", "beta_transport",
               "u234", "th230", "radon_loss",
               "sediment_calcite", "tooth_radius")
_CLAY_ONLY = ("quartz", "clay", "U_in", "Th_in", "radon", "thoron", "rock_uptake")


def _only(name: str, kind: str) -> bool:
    """Whether a column is of the other material."""
    tooth = name.startswith(_TOOTH_ONLY)
    clay = name.startswith(_CLAY_ONLY) and not name.startswith("radon_loss")
    return (kind == "clay" and tooth) or (kind == "tooth" and clay)


# ----------------------------------------------------------------- reading


def _number(text: str, decimal_comma: bool) -> float:
    t = text.strip().replace("\u2212", "-")
    if decimal_comma and "," in t:
        t = t.replace(".", "").replace(",", ".")
    x = float(t)
    if not math.isfinite(x):
        raise ValueError(text)
    return x


class _Row:
    """One row of the table: cells by column, with their errors."""

    def __init__(self, cells: dict[str, str], decimal_comma: bool) -> None:
        self.cells = {k: v.strip() for k, v in cells.items() if v is not None and v.strip()}
        self.decimal_comma = decimal_comma

    def text(self, name: str, default: str = "") -> str:
        return self.cells.get(name, default)

    def has(self, *names: str) -> bool:
        return any(n in self.cells for n in names)

    def number(self, name: str) -> float:
        try:
            return _number(self.cells[name], self.decimal_comma)
        except ValueError:
            raise ValueError(tr("{column}: {text} is not a number", column=name, text=self.cells[name])) from None

    def value(self, name: str) -> Value | None:
        """Quantity with its error, or None for an empty cell."""
        if name not in self.cells:
            return None
        cell = self.cells[name]
        if "±" in cell:
            a, _, b = cell.partition("±")
            try:
                return Value(_number(a, self.decimal_comma), _number(b, self.decimal_comma))
            except ValueError:
                raise ValueError(tr("{column}: {text} is not a number", column=name, text=cell)) from None
        sigma = self.number(f"{name}_err") if f"{name}_err" in self.cells else 0.0
        return Value(self.number(name), sigma)

    def given(self, **names: str) -> dict[str, Value]:
        """``{argument: value}`` of the columns that are not empty."""
        return {arg: self.value(col) for arg, col in names.items() if col in self.cells}


def read_table(source: str | Path) -> list[dict[str, str]]:
    """Rows of a CSV file (or of its text, if it has line breaks), as text."""
    rows, _ = _read(source)
    return [r.cells for r in rows]


def _from_workbook(path: str | Path) -> str:
    """The first sheet of an .xlsx file as text with tabs."""
    try:
        from openpyxl import load_workbook
    except ImportError:
        raise ValueError(tr("reading Excel files needs openpyxl (pip install openpyxl); or save the table as CSV")) \
            from None
    try:
        book = load_workbook(path, read_only=True, data_only=True)
    except (BadZipFile, KeyError):
        raise ValueError(tr("{name} is not an Excel workbook (.xlsx)", name=Path(path).name)) from None
    out = io.StringIO()
    wr = csv.writer(out, delimiter="\t", lineterminator="\n")
    for cells in book.worksheets[0].iter_rows(values_only=True):
        wr.writerow(["" if c is None else repr(c) if isinstance(c, float) else str(c) for c in cells])
    book.close()
    return out.getvalue()


def _write_table(path: str | Path, text: str, sep: str) -> Path:
    """Write CSV text to a file, or as the sheet of a workbook if its name ends in .xlsx."""
    path = Path(path)
    if path.suffix.lower() != ".xlsx":
        path.write_text(text, encoding="utf-8-sig")
        return path
    try:
        from openpyxl import Workbook
    except ImportError:
        raise ValueError(tr("writing Excel files needs openpyxl (pip install openpyxl); or give a name ending in .csv")) \
            from None

    def cell(x: str) -> str | float | None:
        try:
            return float(x.replace(",", ".") if sep == ";" else x)
        except ValueError:
            return x or None

    book = Workbook()
    for cells in csv.reader(io.StringIO(text), delimiter=sep):
        book.active.append([cell(x) for x in cells])
    book.save(path)
    return path


def _read(source: str | Path) -> tuple[list[_Row], list[str]]:
    if isinstance(source, str) and "\n" in source:
        text = source
    elif str(source).lower().endswith(".xlsx"):
        text = _from_workbook(source)
    else:
        raw = Path(source).read_bytes()
        try:
            text = raw.decode("utf-8-sig")
        except UnicodeDecodeError:  # saved by a spreadsheet in Windows
            text = raw.decode("cp1252")
    lines = [ln for ln in text.splitlines() if ln.strip(" \t;,\"") and not ln.lstrip(' "').startswith("#")]
    if not lines:
        raise ValueError(tr("The table is empty"))
    sep = max(";\t,", key=lambda c: lines[0].count(c))
    table = list(csv.reader(io.StringIO("\n".join(lines)), delimiter=sep))
    head = [h.strip() for h in table[0]]
    known = {*COLUMNS, *(f"{c}_err" for c in COLUMNS if c not in _NO_ERROR)}
    lower = {k.lower(): k for k in known}
    names, unknown = [], []
    for h in head:
        k = lower.get(h.lower())
        if k is None and h:
            near = difflib.get_close_matches(h.lower(), lower, n=1, cutoff=0.7)
            unknown.append(f"{h} ({tr('did you mean {name}?', name=lower[near[0]])})" if near else h)
        names.append(k)
    if unknown:
        raise ValueError(tr("Unknown columns: {names}", names=", ".join(unknown)))
    if "sample" not in names:
        raise ValueError(tr("The table needs a column called sample"))
    if len(set(filter(None, names))) < len([n for n in names if n]):
        raise ValueError(tr("There are repeated columns in the table"))
    rows = []
    for cells in table[1:]:
        if len(cells) > len(names) and any(c.strip() for c in cells[len(names):]):
            raise ValueError(tr("The row of {name} has more cells than columns", name=cells[0]))
        rows.append(_Row({k: v for k, v in zip(names, cells, strict=False) if k}, sep != ","))
    if not rows:
        raise ValueError(tr("The table is empty"))
    return rows, [n for n in names if n]


def _uptake(text: str, column: str, decimal_comma: bool) -> USModel:
    t = text.strip().upper()
    if t in ("EU", "LU"):
        return USModel(-1.0 if t == "EU" else 0.0)
    try:
        return USModel(_number(text, decimal_comma))
    except ValueError:
        raise ValueError(tr("{column}: write EU, LU or the value of p, not {text}", column=column, text=text)) from None


def _sediment(row: _Row) -> Sediment:
    for a, b in (("sed_U", "sed_U238_Bq"), ("sed_Th", "sed_Th232_Bq"), ("sed_K", "sed_K40_Bq"),
                 ("sed_U_ra226", "sed_Ra226_Bq")):
        if row.has(a) and row.has(b):
            raise ValueError(tr("give {a} or {b}, not both", a=a, b=b))
    bq = Sediment.from_activity(**row.given(U238="sed_U238_Bq", Ra226="sed_Ra226_Bq", Th232="sed_Th232_Bq",
                                            K40="sed_K40_Bq"))
    U, ra = row.value("sed_U"), row.value("sed_U_ra226")
    if row.has("sed_Ra226_Bq") and U is not None:  # content of U, activity of 226Ra
        ra = Sediment.from_activity(Ra226=row.value("sed_Ra226_Bq")).U
    if U is None:
        U, ra = bq.U, (bq.U_ra226 if ra is None else ra)
        if ra is not None and U.value == 0:
            U, ra = ra, None
    return Sediment(U=U, Th=row.value("sed_Th") or bq.Th, K=row.value("sed_K") or bq.K,
                    water=_water(row), U_ra226=ra)


def _water(row: _Row) -> Value | History:
    """Water of the sediment, with its change in the past if there is one."""
    today = row.value("sed_water") or Value(0.0)
    if not row.has("past_water", "past_water_date", "past_water_gradual"):
        return today
    _need(row, "past_water", "past_water_date")
    word = row.text("past_water_gradual").lower()
    if word not in ("", "no", "yes", "si", "sí"):
        raise ValueError(tr("{column}: write yes or no, not {text}", column="past_water_gradual", text=word))
    return History([today, row.value("past_water")], [row.value("past_water_date")], gradual=word not in ("", "no"))


def _cosmic(row: _Row) -> Value | None:
    if row.has("cosmic"):
        return row.value("cosmic")
    if not row.has("depth_m"):
        return None
    missing = [c for c in ("latitude", "longitude", "altitude_m") if not row.has(c)]
    if missing:
        raise ValueError(tr("with depth_m also give {names}", names=", ".join(missing)))
    return cosmic_dose_rate(row.number("depth_m"), row.number("overburden_density") if row.has("overburden_density")
                            else 1.9, row.number("latitude"), row.number("longitude"), row.number("altitude_m"))


def _need(row: _Row, *names: str) -> None:
    missing = [n for n in names if not row.has(n)]
    if missing:
        raise ValueError(tr("missing: {names}", names=", ".join(missing)))


def sample_from_row(row: Mapping[str, str] | _Row):
    """Sample described by a row: a :class:`~eprdating.ToothSample`,
    :class:`~eprdating.USESRSample` or :class:`~eprdating.ClaySample`, or
    ``(De, dose_rate)`` when the total dose rate is given."""
    row = row if isinstance(row, _Row) else _Row(dict(row), False)
    kind = {"": "tooth", "tooth": "tooth", "diente": "tooth", "clay": "clay", "arcilla": "clay"}.get(
        row.text("material").lower())
    if kind is None:
        raise ValueError(tr("material: write tooth or clay, not {text}", text=row.text("material")))
    _need(row, "De")
    De = row.value("De")
    if row.has("dose_rate"):
        return De, row.value("dose_rate")
    wrong = [c for c in row.cells if _only(c, kind)]
    if wrong:
        raise ValueError(tr("not for this material: {names}", names=", ".join(wrong)))
    sed, cosmic = _sediment(row), _cosmic(row)
    common = row.given(k_alpha="k_alpha", gamma="gamma")
    if row.has("factors"):
        common["factors"] = row.text("factors")
    if kind == "clay":
        return ClaySample(De=De, sediment=sed, cosmic=cosmic if cosmic is not None else 0.0, **common, **row.given(
            quartz="quartz", quartz_radius_um="quartz_radius_um", clay="clay", U_in_clay="U_in_clay",
            Th_in_clay="Th_in_clay", radon="radon", thoron="thoron"),
            uptake=_uptake(row.text("rock_uptake"), "rock_uptake", row.decimal_comma) if row.has("rock_uptake") else None)
    _need(row, "enamel_U", "enamel_um")
    if cosmic is None:
        raise ValueError(tr("give cosmic, or depth_m with the site"))
    if row.has("beta_transport") and row.text("beta_transport").lower() not in ("one-group", "geant4"):
        raise ValueError(tr("beta_transport: write one-group or geant4, not {text}", text=row.text("beta_transport")))
    layers = ToothLayers(transport=row.text("beta_transport", "one-group").lower(), **row.given(
        enamel_um="enamel_um", dentine_um="dentine_um", cementum_um="cementum_um", strip_outer_um="removed_outer_um",
        strip_inner_um="removed_inner_um", radius_mm="tooth_radius_mm", dentine_mineral="dentine_mineral", sediment_calcite="sediment_calcite"))
    tissues = ("enamel", "dentine", "cementum")
    kw = {f"uptake_{t}": _uptake(row.text(f"uptake_{t}"), f"uptake_{t}", row.decimal_comma) for t in tissues
          if row.has(f"uptake_{t}")}
    names = [f"{t}_{x}" for t in tissues for x in ("U", "water")] + \
        [f"{x}_{t}" for t in tissues for x in ("u234_u238", "radon_loss")]
    values = {"dentine_U": 0.0, **row.given(**{n: n for n in names})}
    tooth = ToothSample(De=De, sediment=sed, beta=layers, cosmic=cosmic, **values, **kw, **common)
    model = row.text("model").upper()
    ratios = [f"th230_u234_{t}" for t in tissues if row.has(f"th230_u234_{t}")]
    if not model:
        if ratios:
            raise ValueError(tr("write US, US-AU, AU or CSUS in model to use {names}", names=", ".join(ratios)))
        return tooth
    if model not in ("US", "US-AU", "AU", "CSUS"):
        raise ValueError(tr("model: write US, US-AU, AU or CSUS, not {text}", text=row.text("model")))
    data = {t: UseriesData(row.value(f"th230_u234_{t}"), row.value(f"u234_u238_{t}") or Value(1.0))
            for t in tissues if row.has(f"th230_u234_{t}")}
    if not data:
        raise ValueError(tr("missing: {names}", names="th230_u234_enamel / th230_u234_dentine"))
    return USESRSample(tooth=tooth, **data)


# --------------------------------------------------------------- calculation


@dataclass
class BatchRow:
    """Result of one sample. Ages in ka."""

    name: str
    level: str = ""
    sample: object = None  # what sample_from_row gave
    model: str = "US"
    De: Value | None = None
    age: float = math.nan
    sigma: float = math.nan
    low: float = math.nan  # 68 % interval
    high: float = math.nan
    dose_rate: float = math.nan  # mean, Gy/ka
    main_key: str = ""  # input that contributes most to the error
    main_share: float = math.nan
    unit: str = "ka"
    problem: str = ""

    @property
    def ok(self) -> bool:
        return not self.problem

    @property
    def main_source(self) -> str:
        """Name of the input that contributes most to the error."""
        return label_of(self.main_key)[0] if self.main_key else ""


@dataclass
class BatchResult:
    """Result of :func:`run_batch`; iterate over it to get the rows."""

    rows: list[BatchRow] = field(default_factory=list)
    method: str = "budget"

    def __iter__(self):
        return iter(self.rows)

    def __len__(self) -> int:
        return len(self.rows)

    def __getitem__(self, key: int | str) -> BatchRow:
        return self.rows[key] if isinstance(key, int) else next(r for r in self.rows if r.name == key)

    @property
    def dated(self) -> list[BatchRow]:
        return [r for r in self.rows if r.ok]

    @property
    def problems(self) -> list[BatchRow]:
        return [r for r in self.rows if not r.ok]

    def table(self) -> list[dict]:
        """Rows as plain data; ages in ka for every material."""
        g = lambda x, n=5: "" if not math.isfinite(x) else float(f"{x:.{n}g}")
        return [{"sample": r.name, "level": r.level, "age_ka": g(r.age), "age_err_ka": g(r.sigma, 3),
                 "age_68_low_ka": g(r.low), "age_68_high_ka": g(r.high),
                 "De_Gy": "" if r.De is None else g(r.De.value), "De_err_Gy": "" if r.De is None else g(r.De.sigma, 3),
                 "mean_dose_rate_Gy_ka": g(r.dose_rate), "main_error_source": r.main_source,
                 "main_error_share": g(r.main_share, 3), "problem": r.problem} for r in self.rows]

    def to_csv(self, path: str | Path | None = None, sep: str = ",") -> str:
        """The table as CSV text, also written to ``path`` (CSV or .xlsx). ``sep=";"`` uses
        decimal commas, for spreadsheets in Spanish."""
        buf = io.StringIO()
        rows = self.table()
        if sep == ";":
            rows = [{k: str(v).replace(".", ",") if isinstance(v, float) else v for k, v in r.items()} for r in rows]
        w = csv.DictWriter(buf, fieldnames=list(rows[0]) if rows else ["sample"], delimiter=sep, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
        if path is not None:
            _write_table(path, buf.getvalue(), sep)
        return buf.getvalue()

    def joint(self, **kw) -> dict[str, JointAge]:
        """Joint age of every level with two or more dated samples
        (:func:`~eprdating.joint_age`, to which ``kw`` go)."""
        levels: dict[str, list[BatchRow]] = {}
        for r in self.dated:
            if r.level and not isinstance(r.sample, tuple):
                levels.setdefault(r.level, []).append(r)
        return {k: joint_age([r.sample for r in rs], names=[r.name for r in rs],
                             model=[r.model for r in rs], **kw)
                for k, rs in levels.items() if len(rs) > 1}

    def summary(self) -> str:
        lines = [f"{len(self.dated)} of {len(self.rows)} samples dated"]
        for r in self.rows:
            k = 1e-3 if r.unit == "Ma" else 1.0
            lines.append(f"  {r.name:18s} " + (
                f"{format_value(k * r.age, k * r.sigma)} {r.unit}" + (f"   mostly from: {r.main_source} "
                                                                       f"({100 * r.main_share:.0f} %)" if r.main_source
                                                                       else "") if r.ok else f"-- {r.problem}"))
        return "\n".join(lines)


def _date(row: BatchRow, n: int, seed: int) -> None:
    s = row.sample
    if isinstance(s, tuple):  # De and total dose rate
        mc = age_from_dose_rate(*s, n=max(n, 5000), seed=seed)
        row.De, row.age, row.sigma, row.dose_rate = s[0], mc.nominal.age, mc.std, s[1].value
        row.low, row.high = mc.interval()
        return
    kw = {"model": row.model} if isinstance(s, USESRSample) else {}
    row.De = (s.tooth if isinstance(s, USESRSample) else s).De
    r = s.age(**kw)
    detail = getattr(r, "detail", r)
    if detail is None:
        raise ValueError(r.reason())
    row.age, row.dose_rate, row.unit = r.age, detail.mean_dose_rate, detail.unit
    b = error_budget(s, **kw)
    if b.rows:
        row.main_key, row.main_share = b.rows[0].key, b.rows[0].share
    if n > 0:
        mc = s.age_mc(n=n, seed=seed, **kw)
        x = np.asarray(getattr(mc, "samples", getattr(mc, "ages", None)))
        row.sigma = float(np.std(x, ddof=1))
        row.low, row.high = (float(q) for q in np.quantile(x, [0.16, 0.84]))
    else:
        row.sigma = b.sigma
        row.low, row.high = r.age - b.sigma, r.age + b.sigma


def run_batch(source: str | Path | Mapping[str, object] | Sequence[Mapping[str, str]], *, n: int = 0, seed: int = 1,
              progress: Callable[[int, int, str], None] | None = None) -> BatchResult:
    """Age of every sample of a table.

    source : CSV file (or its text), rows as dictionaries, or ``{name: sample}``.
    n : Monte Carlo draws for the errors. The default, 0, takes the error from
        the error budget (first order), which takes a tenth of a second per tooth
        and agrees with the Monte Carlo when the errors are not large.
    progress : called as ``progress(done, total, name)`` before every sample.
    """
    rows: list[BatchRow] = []
    if isinstance(source, Mapping):
        rows = [BatchRow(k, sample=s) for k, s in source.items()]
    else:
        table = _read(source)[0] if isinstance(source, (str, Path)) else [_Row(dict(r), False) for r in source]
        for i, r in enumerate(table, 1):
            b = BatchRow(r.text("sample", f"row {i}"), r.text("level"), model=r.text("model", "US").upper())
            try:
                b.sample = sample_from_row(r)
            except (ValueError, KeyError, TypeError) as e:
                b.problem = str(e).strip("'\"")
            rows.append(b)
    for i, b in enumerate(rows):
        if progress is not None:
            progress(i, len(rows), b.name)
        if b.problem:
            continue
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                _date(b, n, seed)
        except (ValueError, RuntimeError, KeyError) as e:
            b.problem = str(e).strip("'\"")
    return BatchResult(rows, "budget" if n <= 0 else "monte carlo")


def template(kind: str = "both", sep: str = ",") -> str:
    """Text of a table to fill in: the usual columns with one example of a
    ``"tooth"``, of a ``"clay"`` or of ``"both"``, and their meaning in
    comments. ``sep=";"`` uses decimal commas."""
    kinds = {"tooth": ("tooth",), "clay": ("clay",), "both": ("tooth", "clay")}[kind]
    idx = {"tooth": 0, "clay": 1}
    heads, examples = [], {k: [] for k in kinds}
    for name, (_, _, *ex) in COLUMNS.items():
        if not any(ex[idx[k]] for k in kinds) and name not in ("sample", "level"):
            continue
        heads.append(name)
        for k in kinds:
            examples[k].append(ex[idx[k]])
        if name in _ERRORS:
            heads.append(f"{name}_err")
            for k in kinds:
                examples[k].append(_ERRORS[name][idx[k]])
    num = (lambda t: t.replace(".", ",")) if sep == ";" else (lambda t: t)
    notes = [tr("Columns. The error of a quantity goes in a column with _err after its name.")]
    for name, (text, unit, *_) in COLUMNS.items():
        if not all(_only(name, k) for k in kinds):
            notes.append(f"{name}: {tr(text)}" + (f" ({unit})" if unit else ""))
    # quoted, so that a spreadsheet keeps every comment in one cell
    return "\n".join([sep.join(heads), *[sep.join(num(c) for c in examples[k]) for k in kinds], "#",
                      *[f'"# {x}"' for x in notes]]) + "\n"


def write_template(path: str | Path, kind: str = "both", sep: str = ",") -> Path:
    """Write :func:`template` to a CSV or Excel (.xlsx) file."""
    return _write_table(path, template(kind, sep), sep)


def main(argv: Sequence[str] | None = None) -> int:
    """``python -m eprdating``."""
    import argparse

    p = argparse.ArgumentParser(prog="python -m eprdating", description="Ages of the samples of a table (CSV or Excel).")
    p.add_argument("table", help="CSV or .xlsx file with the samples (or the file to write, with --template)")
    p.add_argument("-o", "--output", help="CSV or .xlsx file for the results")
    p.add_argument("-n", type=int, default=0, help="Monte Carlo draws (default 0: first-order errors)")
    p.add_argument("--template", choices=["tooth", "clay", "both"], help="write a table to fill in and stop")
    p.add_argument("--semicolon", action="store_true", help="semicolons and decimal commas in what is written")
    p.add_argument("--joint", action="store_true", help="joint age of every level")
    a = p.parse_args(argv)
    sep = ";" if a.semicolon else ","
    try:
        if a.template:
            print(write_template(a.table, a.template, sep))
            return 0
        r = run_batch(a.table, n=a.n)
        print(r.summary())
        if a.joint:
            for level, j in r.joint().items():
                print(f"\n{level}: {j.summary()}")
        if a.output:
            r.to_csv(a.output, sep)
    except (OSError, ValueError) as e:
        p.exit(2, f"{p.prog}: {e}\n")
    return 1 if r.problems else 0


__all__ = ["COLUMNS", "BatchResult", "BatchRow", "read_table", "run_batch", "sample_from_row", "template",
           "write_template"]
