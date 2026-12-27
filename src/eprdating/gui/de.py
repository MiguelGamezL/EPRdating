"""Equivalent-dose panel: spectra → intensities → dose response → De."""

from __future__ import annotations

import csv
import dataclasses
import io
import json
import math
import re
import warnings
from collections.abc import Callable

import ipywidgets as w
import numpy as np

from .. import __version__
from .._types import format_value
from ..doseresponse import f_test, fit_dose_response
from ..i18n import language, tr
from ..report import render_report
from ..spectra import (
    IntensityWindow,
    combined_intensity,
    empirical_template,
    field_for_g,
    g_for_field,
    read_epr,
)
from ..spectra.jeol import is_jeol
from ..spectra.measure import METHODS
from ._common import (
    FULL,
    Aliquot,
    FilePool,
    More,
    Panel,
    PanelError,
    ReportMeta,
    Texts,
    add_class,
    big,
    button,
    card,
    checkbox,
    clear_upload,
    colab_hint,
    download_link,
    field,
    figure_html,
    grid,
    hint,
    in_language,
    links,
    message,
    number,
    row,
    scale_of,
    slug,
    table_html,
    uploaded,
)

#: files read as spectra; companions (.par of a .dat, .DTA of a .DSC) are found by the readers
MAIN_SUFFIXES = (".dat", ".dsc", ".spc", ".xml", ".txt", ".csv")
COMPANIONS = (".par", ".dta")
ALL_SUFFIXES = (*MAIN_SUFFIXES, *COMPANIONS)
MODELS = ("LIN", "SSE", "EXPLIN", "DSE")
_DOSE_RE = re.compile(r"(\d+(?:[.,]\d+)?)\s*(k?)gy", re.IGNORECASE)


def dose_from_name(name: str, unit: str = "Gy") -> str:
    """Added dose written in a file name ("…_200Gy…", "…_50kGy…"), in
    ``unit``, or "" if there is none."""
    m = _DOSE_RE.search(name)
    if m is None:
        return ""
    written = "kGy" if m.group(2) else "Gy"
    x = m.group(1).replace(",", ".")
    return x if written == unit else f"{float(x) * (1e3 if written == 'kGy' else 1e-3):.6g}"


def _is_jeol(p) -> bool:
    try:
        return is_jeol(p)
    except OSError:
        return False


def _cells(cells, widths) -> w.HBox:
    return w.HBox([w.Box([c], layout=w.Layout(width=wd, min_width=wd)) for c, wd in zip(cells, widths, strict=True)])


def _heads(texts, widths) -> w.HBox:
    return _cells([w.HTML(f'<span class="epd-th">{t}</span>') for t in texts], widths)


class DePanel(Panel):
    """Interactive equivalent-dose analysis (one step of :func:`eprdating.gui.app`).

    Every step is also a method, so the panel can be driven from code:
    :meth:`load`, :meth:`compute`, :meth:`fit`, :meth:`report`, :meth:`settings`.
    """

    def __init__(self, on_de: Callable[[float, float], None] | None = None, T: Texts | None = None,
                 meta: ReportMeta | None = None) -> None:
        super().__init__(T, meta)
        self.on_de = on_de
        self.pool = FilePool()
        self.spectra: dict = {}
        self.rows: dict[str, dict] = {}
        self.points: list[dict] = []
        self.template = None
        self.drc = None
        self.comparison: list[dict] = []
        self._ref_power = None
        self._build()

    # ---- widgets ---------------------------------------------------------
    def _build(self) -> None:
        T = self.T
        # no filter by extension: JEOL files often have none
        self.upload = T(w.FileUpload(accept="", multiple=True, button_style="primary",
                                     layout=w.Layout(width="auto")), "Upload spectra")
        self.upload.observe(self._on_upload, names="value")
        self.folder = T(w.Text(layout=w.Layout(width="360px")), "or the path of a folder", attr="placeholder")
        self.load_folder = button(T, "Load folder", "folder-open")
        self._on(self.load_folder, self._load_folder, "files")
        self.files_box = w.VBox()
        self.group_btn = button(T, "Group repeats by dose", "object-group")
        T(self.group_btn, "Give the same aliquot label to files with the same dose", attr="tooltip")
        self._on(self.group_btn, self.group_by_dose, "files")
        self.group_btn.layout.display = "none"

        self.width = number(10.0)
        self.unit = w.Dropdown(options=["mT", "G"], value="mT", layout=w.Layout(width="76px"))
        self.unit.observe(self._convert_width, names="value")
        self.center_mode = w.Dropdown(options=["g", "mT", "G"], value="g", layout=w.Layout(width="76px"))
        self.center_mode.observe(self._convert_center, names="value")
        self.center_g = number(2.0023)
        self.dose_unit = w.ToggleButtons(options=["Gy", "kGy"], value="Gy")
        self.dose_unit.style.button_width = "auto"
        self.dose_unit.observe(self._convert_doses, names="value")
        self._max_unit = w.HTML('<span class="epd-unit">Gy</span>')
        self.method = T.options(w.Dropdown(options=list(METHODS), value="template", **FULL),
                                lambda: [(tr(METHOD_LABELS[m]), m) for m in METHODS])
        self.n_strong = w.BoundedIntText(value=3, min=1, max=50, **FULL)
        self.ref_power = number(0.0)
        self.max_shift = number(0.6)
        self.keep_mT = number(30.0)
        self.freq = number(0.0)
        self.method.observe(lambda ch: setattr(self.n_strong, "disabled", ch["new"] != "template"), names="value")
        self.compute_btn = button(T, "Compute intensities", "play", primary=True)
        self._on(self.compute_btn, self.compute, "spectra")

        self.points_box = w.VBox()
        self.spectra_out = w.HTML()
        self.model = T.options(w.Dropdown(options=MODELS, value="LIN", **FULL),
                               lambda: [(f"{m} · {tr(MODEL_NAMES[m])}", m) for m in MODELS])
        self.max_dose = number(0.0)
        self.weights = T.options(
            w.Dropdown(options=["errors", "1/I^2", "none"], value="errors", **FULL),
            lambda: [(tr("measured errors"), "errors"), (tr("1/I² (same relative error)"), "1/I^2"),
                     (tr("equal"), "none")])
        self.negative = checkbox(T, "Allow De < 0 (shows where the data extrapolate)")
        self.fit_btn = button(T, "Fit", "line-chart", primary=True)
        self._on(self.fit_btn, self.fit, "fit")
        self.fit_out = w.HTML()
        self.fit_text = w.HTML()
        self.compare_btn = button(T, "Compare methods", "balance-scale")
        self._on(self.compare_btn, self.compare_methods, "compare")
        self.compare_html = w.HTML()
        self.compare_out = w.HTML()
        self.compare = More(T, "The same De with the four intensity methods",
                            hint(T, "Same files, window, ticked points and model."),
                            row(self.compare_btn), self._place("compare"), self.compare_html, self.compare_out)

        self.widget = w.VBox([
            card(T, "EPR spectra",
                 hint(T, "Bruker (.DSC + .DTA, .spc + .par), JEOL, Freiberg MS5000 (.xml), .dat + .par, text or CSV. "
                         "Give the added dose of each file; files of the same aliquot get the same label and are "
                         "averaged."),
                 row(self.upload, self.folder, self.load_folder), colab_hint(T),
                 row(T.html("Added doses in", '<span class="epd-label">{}</span>'), self.dose_unit), self._place("files"),
                 self.files_box, row(self.group_btn), n=1),
            card(T, "Intensities",
                 grid(self._pair("Window width", self.width, self.unit),
                      self._pair("Centre of the window", self.center_g, self.center_mode),
                      field(T, "Intensity", self.method)),
                 More(T, "Advanced options",
                      grid(field(T, "Spectra averaged for the template (the strongest)", self.n_strong),
                           field(T, "Shift search", self.max_shift, "mT"),
                           field(T, "Reference power (0: the first one)", self.ref_power, "mW"),
                           field(T, "Frequency for files without one", self.freq, "GHz"),
                           field(T, "Sweep kept on each side of the centre (0: all)", self.keep_mT, "mT"))).widget,
                 row(self.compute_btn), self._place("spectra"), self.spectra_out, n=2),
            card(T, "Dose-response curve",
                 self.points_box,
                 grid(field(T, "Model", self.model), field(T, "Weights of the points", self.weights),
                      field(T, "Maximum dose (0: all)",
                            add_class(w.HBox([self.max_dose, self._max_unit]), "epd-line"))),
                 self.negative, row(self.fit_btn), self._place("fit"), self.fit_text, self.fit_out,
                 self.compare.widget, n=3),
            self._report_card(4, self._export),
        ])
        T.bind(self._refresh)

    def _pair(self, label: str, value, unit) -> w.VBox:
        return field(self.T, label, w.HBox([value, unit], layout=w.Layout(width="100%")))

    def _refresh(self) -> None:
        """Everything shown so far, in the current language."""
        self._say("")
        if self.spectra:
            self._render_files()
        if self.points:
            self._render_points()
            self._plot_spectra()
        if self.drc is not None:
            self._show_fit()
        if self.comparison:
            self._show_comparison(self.comparison)

    # ---- loading ---------------------------------------------------------
    def _on_upload(self, change) -> None:
        files = uploaded(self.upload)
        if not files:
            return
        paths = [self.pool.add_bytes(n, c) for n, c in files]
        clear_upload(self.upload)
        self._guard(lambda: self.load(paths), "files")

    def _load_folder(self) -> None:
        paths = self.pool.add_folder(self.folder.value.strip(), ALL_SUFFIXES, also=_is_jeol)
        self.load(paths)

    @in_language
    def load(self, paths) -> list[str]:
        """Read the spectra among ``paths`` (companion files are skipped) and
        add a row for each. Returns the names read."""
        read, problems = [], []
        found = [m for p in paths if (m := _DOSE_RE.search(getattr(p, "name", str(p))))]
        if not self.rows and found and all(m.group(2) for m in found):
            self.dose_unit.value = "kGy"
        for p in paths:
            p = self.pool.add_path(p)
            if p.suffix.lower() in COMPANIONS:
                continue  # companion files are read with their main file
            try:
                s = read_epr(p)
            except Exception as e:  # noqa: BLE001 - reported in the panel
                problems.append(f"{p.name}: {e}")
                continue
            self.spectra[p.name] = s
            if p.name not in self.rows:
                self.rows[p.name] = {
                    "dose": w.Text(value=dose_from_name(p.name, self.dose_unit.value), **FULL),
                    "aliquot": w.Text(value=p.stem, **FULL),
                    "mass": w.FloatText(value=0.0, **FULL),
                    "use": w.Checkbox(value=True, indent=False, layout=w.Layout(width="30px")),
                }
            read.append(p.name)
        self._render_files()
        text = tr("{n} spectra loaded.", n=len(self.spectra))
        if problems:
            text += " " + tr("Not read: {files}", files="; ".join(problems))
        self._say(text, "warn" if problems else "ok")
        return read

    _FILE_COLS = ("30px", "250px", "100px", "190px", "100px", "230px")

    def _render_files(self) -> None:
        rows = [_heads(["", tr("File"), tr("Dose ({unit})", unit=self.dose_unit.value), tr("Aliquot"), tr("Mass (mg)"),
                        tr("points · scans · GHz · mW")], self._FILE_COLS)]
        for name, s in sorted(self.spectra.items(), key=lambda kv: (_dose_key(self.rows[kv[0]]["dose"].value), kv[0])):
            r = self.rows[name]
            info = f"{s.B.size} · {s.n_scans} · {_short(s.freq_GHz)} · {_short(s.power_mW)}"
            rows.append(_cells([r["use"], w.Label(name), r["dose"], r["aliquot"], r["mass"], w.Label(info)],
                               self._FILE_COLS))
        self.files_box.children = [add_class(w.VBox(rows), "epd-files")]
        self.group_btn.layout.display = None

    def set_file(self, name: str, dose: float | None = None, aliquot: str | None = None,
                 mass_mg: float | None = None, use: bool | None = None) -> None:
        """Fill a file's row from code."""
        r = self.rows[name]
        if dose is not None:
            r["dose"].value = f"{dose:g}"
        if aliquot is not None:
            r["aliquot"].value = aliquot
        if mass_mg is not None:
            r["mass"].value = float(mass_mg)
        if use is not None:
            r["use"].value = bool(use)

    def group_by_dose(self) -> None:
        for r in self.rows.values():
            if r["dose"].value.strip():
                r["aliquot"].value = f"{float(r['dose'].value.replace(',', '.')):g} {self.dose_unit.value}"

    # ---- intensities -----------------------------------------------------
    def window(self) -> IntensityWindow:
        mode, x = self.center_mode.value, float(self.center_g.value)
        if mode == "g":
            return IntensityWindow(float(self.width.value), self.unit.value, center_g=x)
        return IntensityWindow(float(self.width.value), self.unit.value, center_mT=x / 10 if mode == "G" else x)

    def _frequency(self) -> float | None:
        f = next((s.freq_GHz for s in self.spectra.values() if s.freq_GHz), None)
        return f or (float(self.freq.value) or None)

    def _convert_width(self, change) -> None:
        """Keep the same width when its unit changes."""
        x = float(self.width.value) * (10 if change["new"] == "G" else 0.1)
        self.width.value = float(f"{x:.6g}")

    def _convert_center(self, change) -> None:
        """Keep the same centre when its unit changes (needs a frequency for g ↔ field)."""
        old, new, x = change["old"], change["new"], float(self.center_g.value)
        mT = {"G": lambda v: v / 10, "mT": lambda v: v}
        f = self._frequency()
        if old == "g":
            if f is None:
                return
            field = field_for_g(x, f)
        else:
            field = mT[old](x)
        if new == "g":
            if f is None:
                return
            value = round(float(g_for_field(field, f)), 5)
        else:
            value = round(field * 10 if new == "G" else field, 3)
        self.center_g.value = value

    @property
    def _gray(self) -> float:
        """The unit of the doses in Gy: the other steps and the files take Gy."""
        return 1e3 if self.dose_unit.value == "kGy" else 1.0

    def _convert_doses(self, change) -> None:
        """Same doses in the other unit: those typed, the points and the fit."""
        f = 1e-3 if change["new"] == "kGy" else 1e3
        for r in self.rows.values():
            try:
                r["dose"].value = f"{float(r['dose'].value.replace(',', '.')) * f:.6g}"
            except ValueError:  # empty, or still to be corrected
                pass
        self.max_dose.value = float(f"{self.max_dose.value * f:.6g}")
        self._max_unit.value = f'<span class="epd-unit">{change["new"]}</span>'
        for p in self.points:
            p["dose"] = float(f"{p['dose'] * f:.6g}")
        with language(self.T.lang), warnings.catch_warnings():
            warnings.simplefilter("ignore")
            if self.spectra:
                self._render_files()
            if self.points:
                self._render_points()
                self._plot_spectra()
            if self.comparison:
                self.comparison = []
                self.compare_html.value = self.compare_out.value = ""
            if self.drc is not None:
                self.fit()

    def _groups(self) -> dict[str, dict]:
        groups: dict[str, dict] = {}
        for name, s in self.spectra.items():
            r = self.rows[name]
            if not r["use"].value:
                continue
            txt = r["dose"].value.strip().replace(",", ".")
            if not txt:
                raise PanelError(tr("{name}: no dose given", name=name))
            try:
                dose = float(txt)
            except ValueError:
                raise PanelError(tr("{name}: the dose {x!r} is not a number", name=name, x=txt)) from None
            g = groups.setdefault(r["aliquot"].value.strip() or name,
                                  {"dose": dose, "files": [], "spectra": [], "mass": 0.0})
            if not math.isclose(g["dose"], dose):
                raise PanelError(tr("Aliquot {name} has files with different doses", name=r["aliquot"].value))
            if s.freq_GHz is None:
                if not self.freq.value > 0:
                    raise PanelError(tr("{name} has no microwave frequency: give it in the advanced options",
                                        name=name))
                s = dataclasses.replace(s, freq_GHz=float(self.freq.value))
            half = float(self.keep_mT.value)
            if half > 0:  # a wide survey sweep is cut to the region of the dating signal
                c = self.window().center(s.freq_GHz)
                if s.B.min() < c - half or s.B.max() > c + half:
                    s = s.window(c - half, c + half)
            g["files"].append(name)
            g["spectra"].append(s)
            g["mass"] = g["mass"] or float(r["mass"].value)
        if len(groups) < 2:
            raise PanelError(tr("Load at least two aliquots with their doses"))
        without = [k for k, g in groups.items() if not g["mass"] > 0]
        if without and len(without) < len(groups):  # intensities per mg and raw ones do not mix
            raise PanelError(tr("Give the mass of every aliquot or of none; missing: {names}",
                                names=", ".join(without)))
        return groups

    def _check_window(self, groups: dict, window: IntensityWindow) -> str:
        """A text when the sweep beside the window is too short to give the
        noise (it must be at least as wide as the window), else ""."""
        width, best = window.width_mT, math.inf
        for sp in (sp for g in groups.values() for sp in g["spectra"]):
            c = window.center(sp.freq_GHz)
            best = min(best, max(c - sp.B.min(), sp.B.max() - c) / 1.5)  # widest window that leaves its own width
        if width <= best * 1.005:
            return ""
        return tr("The sweep beside the {w} mT window is too short to measure the noise, which gives the errors: use a "
                  "window of {x} mT or less.", w=f"{width:g}", x=f"{math.floor(best * 10) / 10:g}")

    def _sweep(self, s) -> tuple[float, float, float]:
        """Sweep of a spectrum (first and last field, step), the same for
        sweeps that differ by a few points (instruments that sample in time)."""
        lo, hi, step = float(s.B[0]), float(s.B[-1]), float(np.median(np.diff(s.B)))
        for k in self._sweeps:
            tol = 0.02 * (k[1] - k[0])
            if abs(lo - k[0]) <= tol and abs(hi - k[1]) <= tol and abs(step / k[2] - 1) < 0.02:
                return k
        key = (round(lo, 3), round(hi, 3), round(step, 5))
        self._sweeps.append(key)
        return key

    def _measure(self, groups: dict, window: IntensityWindow, method: str) -> tuple:
        """Intensity of every aliquot with ``method``.

        Spectra recorded with another sweep than most (e.g. a wide survey
        sweep of the natural) are measured on their own. An aliquot measured
        both ways bridges the two: the ratio of its intensities puts the
        other-sweep aliquots on the scale of the main sweep.

        Returns ``(points, notes, kind, template, ref_power)``.
        """
        used = [s for g in groups.values() for s in g["spectra"]]
        self._sweeps: list[tuple[float, float, float]] = []
        ref = float(self.ref_power.value) or next((s.power_mW for s in used if s.power_mW), None)
        sweeps = [self._sweep(s) for s in used]
        main = max(set(sweeps), key=sweeps.count)
        main_spectra = [s for s in used if self._sweep(s) == main]
        template = empirical_template(main_spectra, window, int(self.n_strong.value), float(self.max_shift.value)) \
            if method == "template" else None
        shift = float(self.max_shift.value)

        def measure(spectra, mass):
            kw = {"mass_mg": mass} if mass > 0 else {}
            return combined_intensity(spectra, method, template, window, ref_power_mW=ref, max_shift=shift, **kw)

        points, bridges = [], {}
        for label, g in sorted(groups.items(), key=lambda kv: kv[1]["dose"]):
            by_sweep: dict = {}
            for name, sp in zip(g["files"], g["spectra"], strict=True):
                by_sweep.setdefault(self._sweep(sp), []).append((name, sp))
            if len(by_sweep) > 2 or (len(by_sweep) == 2 and main not in by_sweep):
                raise PanelError(tr("Aliquot {name} mixes sweeps that cannot be related", name=label))
            key = main if main in by_sweep else next(iter(by_sweep))
            files = [n for n, _ in by_sweep[key]]
            spectra = [sp for _, sp in by_sweep[key]]
            r = measure(spectra, g["mass"])
            for other, items in by_sweep.items():
                if other != key:  # measured both ways: a bridge between the sweeps
                    ro = measure([sp for _, sp in items], g["mass"])
                    k = r.value / ro.value
                    sk = abs(k) * float(np.hypot(r.sigma / r.value, ro.sigma / ro.value))
                    bridges.setdefault(other, []).append((k, sk, label))
            points.append({"aliquot": label, "dose": g["dose"], "files": files, "spectra": spectra,
                           "sweep": key, "result": r, "note": ""})
        notes, kind = [], "ok"
        for p in points:
            if p["sweep"] == main:
                continue
            if p["sweep"] not in bridges:
                notes.append(tr("{name} was measured with another sweep and no aliquot links the two; its "
                                "intensity may be on another scale.", name=p["aliquot"]))
                kind = "warn"
                continue
            ks = np.array([b[0] for b in bridges[p["sweep"]]])
            sks = np.array([b[1] for b in bridges[p["sweep"]]])
            wts = 1 / sks**2
            k, sk = float(np.sum(wts * ks) / wts.sum()), float(1 / np.sqrt(wts.sum()))
            r = p["result"]
            value = r.value * k
            sigma = float(np.hypot(r.sigma * k, r.value * sk))
            p["result"] = dataclasses.replace(r, value=value, sigma=sigma)
            p["note"] = f"×{k:.3f}±{sk:.3f}"
            notes.append(tr("{name} put on the main sweep with the factor {k} from {others}.", name=p["aliquot"],
                            k=f"{k:.3f} ± {sk:.3f}", others=", ".join(b[2] for b in bridges[p["sweep"]])))
            if not (k > 0 and sk < 0.5 * k):
                notes.append(tr("With this intensity method that factor is poorly determined, so {name} carries "
                                "little weight.", name=p["aliquot"]))
                kind = "warn"
        return points, notes, kind, template, ref

    @in_language
    def compute(self) -> list[dict]:
        """Intensity of every aliquot (repeats averaged; see :meth:`_measure`
        for spectra recorded with different sweeps), then a fit."""
        groups = self._groups()
        window = self.window()
        narrow = self._check_window(groups, window)
        if narrow and self.method.value != "template":
            raise PanelError(narrow)
        points, notes, kind, template, ref = self._measure(groups, window, self.method.value)
        if narrow:
            notes, kind = [*notes, narrow], "warn"
        old = {p["aliquot"]: p["fit"].value for p in self.points}
        for p in points:
            p["fit"] = w.Checkbox(value=old.get(p["aliquot"], True), indent=False, layout=w.Layout(width="30px"))
            p["mass"] = groups[p["aliquot"]]["mass"]
        self.template = template
        self.points = points
        self.comparison = []  # from other intensities
        self.compare_html.value = self.compare_out.value = ""
        self._shown_window, self._ref_power = window, ref
        self._render_points()
        self._plot_spectra()
        freq = next(s.freq_GHz for g in groups.values() for s in g["spectra"])
        note = tr("{n} aliquots, window {window}.", n=len(points), window=window.describe(freq))
        self._say(" ".join([note, *notes]), kind)
        if len(points) >= 3:
            self.fit()
        return self.results()

    def results(self) -> list[dict]:
        out = []
        for p in self.points:
            r = p["result"]
            out.append({"aliquot": p["aliquot"], f"dose_{self.dose_unit.value}": p["dose"], "files": " + ".join(p["files"]),
                        "scale": p["note"],
                        "intensity": r.value, "sigma": r.sigma, "p_noise": r.p_noise, "n_repeats": r.n_repeats,
                        "chi2_red": r.chi2_red, "shift_mT": r.shift_mT, "in_fit": bool(p["fit"].value)})
        return out

    def set_point(self, aliquot: str, in_fit: bool) -> None:
        next(p for p in self.points if p["aliquot"] == aliquot)["fit"].value = bool(in_fit)

    _POINT_COLS = ("30px", "190px", "90px", "170px", "90px", "240px")

    def _render_points(self) -> None:
        f, unit = scale_of([p["result"].value for p in self.points])
        rows = [_heads(["", tr("Aliquot"), tr("Dose ({unit})", unit=self.dose_unit.value), tr("Intensity") + unit, "p_noise", tr("Repeats")],
                       self._POINT_COLS)]
        for p in self.points:
            r = p["result"]
            flag = " ⚠" if r.p_noise is not None and r.p_noise >= 0.01 else ""
            rep = f"{r.n_repeats}, χ²ν {r.chi2_red:.2f}" if r.n_repeats > 1 else "1"
            if p["note"]:
                rep += f"  {p['note']}"
            rows.append(_cells([p["fit"], w.Label(p["aliquot"]), w.Label(f"{p['dose']:g}"),
                                w.Label(format_value(r.value * f, r.sigma * f)),
                                w.Label("—" if r.p_noise is None else f"{r.p_noise:.3f}{flag}"), w.Label(rep)],
                               self._POINT_COLS))
        note = tr("Untick a point to leave it out of the fit. ⚠ p_noise ≥ 0.01: the signal is not clearly above the "
                  "noise; leaving such points out biases De upwards, so keep them unless the measurement failed.")
        self.points_box.children = [add_class(w.VBox(rows), "epd-files"),
                                    w.HTML(f'<div class="epd-hint">{note}</div>')]

    def _plot_spectra(self) -> None:
        from .. import plot
        from ..spectra import combine_spectra

        window = self._shown_window
        spectra, fits, labels = [], [], []
        for p in self.points:
            c = combine_spectra(p["spectra"], window, ref_power_mW=self._ref_power).spectrum
            m = window.mask(c.B, c.freq_GHz)
            spectra.append((c.B[m], c.y[m]))
            r = p["result"]
            fits.append((c.B[m], r.fit.fitted) if r.fit is not None else None)
            labels.append(f"{p['dose']:g} {self.dose_unit.value}")
        fits = fits if all(f is not None for f in fits) else None
        ax = plot.plot_spectra(spectra, labels, fits=fits, title=tr("Spectra in the intensity window"))
        self.spectra_out.value = figure_html(ax.figure, width=600)

    # ---- fit ---------------------------------------------------------------
    @in_language
    def fit(self):
        """Dose-response fit of the ticked points."""
        if not self.points:
            raise PanelError(tr("Compute the intensities first"))
        self.drc = self._fit([p for p in self.points if p["fit"].value])
        self._shown_weights = self.weights.value
        self._shown_excluded = [(p["dose"], p["result"].value, p["result"].sigma) for p in self.points
                                if not p["fit"].value]
        self._show_fit()
        d = self.drc
        if self.on_de is not None and np.isfinite(d.De):
            self.on_de(self._gray * float(d.De), self._gray * float(d.De_sigma))
        return self.drc

    def _show_fit(self) -> None:
        from .. import plot

        d = self.drc
        unit = self.dose_unit.value
        ax = plot.plot_dose_response(d, excluded=self._shown_excluded or None, dose_unit=unit)
        self.fit_out.value = figure_html(ax.figure, width=640)
        self.fit_text.value = big([(tr("Equivalent dose") + " De", f"{format_value(d.De, d.De_sigma)} {unit}"),
                                   (tr("Model"), f"{d.model}, {tr('{n} points', n=d.dose.size)}"),
                                   self._fit_quality(d)]) + self._linear_part(d)

    def _linear_part(self, d) -> str:
        """Whether a linear term is needed besides the exponential (F-test)."""
        if d.model not in ("SSE", "EXPLIN") or d.dose.size < 6 or np.unique(d.dose).size < 5:
            return ""
        other = "EXPLIN" if d.model == "SSE" else "SSE"
        try:
            e = fit_dose_response(d.dose, d.intensity, other, sigma=d.sigma, De_min=d.De_min)
            p = f_test(*((d, e) if d.model == "SSE" else (e, d)))
        except (RuntimeError, ValueError):
            return ""
        if p < 0.1:
            text = tr("The linear part improves the fit (F-test, p = {p}): EXPLIN is justified.", p=f"{p:.2g}")
            return message(text, "ok" if d.model == "EXPLIN" else "warn")
        text = tr("The linear part does not improve the fit (F-test, p = {p}): SSE is enough.", p=f"{p:.2g}")
        return message(text, "ok" if d.model == "SSE" else "warn")

    def _fit_quality(self, d) -> tuple[str, str]:
        """χ²ν with measured errors; with 1/I² the relative scatter about the
        curve (√χ²ν, since the errors are |I|); R² for equal weights."""
        if self._shown_weights == "1/I^2" or (self._shown_weights == "errors" and d.sigma is not None
                                              and np.allclose(d.sigma, np.abs(d.intensity))):
            return tr("Relative scatter about the curve"), f"{100 * np.sqrt(d.chi2_red):.2g} %"
        if self._shown_weights == "none" or d.sigma is None:
            return "R² " + tr("(equal weights)"), f"{d.r2:.4f}"
        return "χ²ν", f"{d.chi2_red:.2f}"

    def _fit(self, use: list[dict]):
        if len(use) < 3:
            raise PanelError(tr("At least three points are needed for the fit"))
        D = np.array([p["dose"] for p in use])
        I = np.array([p["result"].value for p in use])
        S = np.array([p["result"].sigma for p in use])
        md = float(self.max_dose.value) or None
        kw = {"max_dose": md, "De_min": -np.inf if self.negative.value else 0.0}
        if self.weights.value == "errors" and np.all(np.isfinite(S) & (S > 0)):
            return fit_dose_response(D, I, self.model.value, sigma=S, **kw)
        # 1/I² (relative errors, scaled by the scatter) or equal weights; also
        # the fallback when some measured errors are missing
        weighting = "1/I^2" if self.weights.value == "1/I^2" else "none"
        return fit_dose_response(D, I, self.model.value, weighting=weighting, **kw)

    # ---- comparison of methods ---------------------------------------------
    @in_language
    def compare_methods(self) -> list[dict]:
        """De with every intensity method, with the same files, window, ticked
        points and model. The methods agree within their errors when the
        signal is strong and alone in the window; a systematic difference
        points to noise bias (peak-to-peak, T1-B2), baseline problems
        (double integral) or other signals in the window."""
        groups = self._groups()
        window = self.window()
        ticked = {p["aliquot"]: bool(p["fit"].value) for p in self.points}
        rows = []
        for method in METHODS:
            try:
                points, _notes, _kind, _t, _ref = self._measure(groups, window, method)
                use = [p for p in points if ticked.get(p["aliquot"], True)]
                d = self._fit(use)
                rows.append({"method": method, "De_Gy": self._gray * float(d.De), "sigma_Gy": self._gray * float(d.De_sigma),
                             "chi2_red": float(d.chi2_red), "points": len(use), "problem": ""})
            except Exception as e:  # noqa: BLE001 - one method failing does not stop the others
                rows.append({"method": method, "De_Gy": float("nan"), "sigma_Gy": float("nan"),
                             "chi2_red": float("nan"), "points": 0, "problem": f"{type(e).__name__}: {e}"})
        self.comparison = rows
        self._show_comparison(rows)
        return rows

    def _show_comparison(self, rows: list[dict]) -> None:
        import matplotlib.pyplot as plt

        from .. import plot

        unit, k = self.dose_unit.value, 1 / self._gray
        name = lambda r: tr(METHOD_LABELS[r["method"]])
        ok = [r for r in rows if np.isfinite(r["De_Gy"])]
        shown = [{"method": name(r) + (" ◀" if r["method"] == self.method.value else ""),
                  "De": format_value(k * r["De_Gy"], k * r["sigma_Gy"]),
                  "chi2": "—" if not np.isfinite(r["chi2_red"]) else f"{r['chi2_red']:.2f}",
                  "n": r["points"] or "—", "problem": r["problem"]} for r in rows]
        text = ""
        if len(ok) > 1:
            pairs = [(abs(a["De_Gy"] - b["De_Gy"]), math.hypot(a["sigma_Gy"], b["sigma_Gy"]), name(a), name(b))
                     for i, a in enumerate(ok) for b in ok[:i]]
            diff, err, one, other = max(pairs, key=lambda q: q[0] / q[1] if q[1] > 0 else 0.0)
            values = {"a": one, "b": other, "d": f"{k * diff:.3g}", "e": f"{k * err:.2g}", "unit": unit}
            # 2.5: in simulated series chance alone goes beyond it in about one of twenty
            text = message(tr("The methods agree within the errors. Largest difference: {a} and {b}, {d} {unit}, with "
                              "a joint error of {e} {unit}.", **values), "ok") if diff <= 2.5 * err else message(
                tr("{a} and {b} differ by {d} {unit}, more than their joint error of {e} {unit} explains: look for "
                   "noise bias, baseline problems or other signals in the window.", **values), "warn")
        self.compare_html.value = table_html(shown, [("method", tr("Intensity")), ("De", f"De ({unit})"), ("chi2", "χ²ν"),
                                                     ("n", tr("Points")), ("problem", "")]) + text
        if not ok:
            self.compare_out.value = ""
            return
        fig, ax = plt.subplots(figsize=(6, 0.7 + 0.45 * len(ok)))
        plot._axes(ax)
        y = np.arange(len(ok))[::-1]
        ax.errorbar([k * r["De_Gy"] for r in ok], y, xerr=[k * r["sigma_Gy"] for r in ok], fmt="o", ms=6,
                    color=plot.CATEGORICAL[0], ecolor=plot.INK_2, elinewidth=1.2, capsize=0)
        ax.set_yticks(y, [name(r) for r in ok])
        ax.set_xlabel(f"De ({unit})")
        ax.set_ylim(-0.6, len(ok) - 0.4)
        self.compare_out.value = figure_html(fig, width=560)

    def comparison_csv(self) -> str:
        if not self.comparison:
            return ""
        buf = io.StringIO()
        wr = csv.DictWriter(buf, fieldnames=list(self.comparison[0]))
        wr.writeheader()
        wr.writerows(self.comparison)
        return buf.getvalue()

    # ---- export ------------------------------------------------------------
    def settings(self) -> dict:
        """Everything needed to repeat the analysis."""
        unit = self.dose_unit.value
        return {
            "eprdating": __version__, "dose_unit": self.dose_unit.value,
            "files": {n: {f"dose_{unit}": r["dose"].value, "aliquot": r["aliquot"].value,
                          "mass_mg": r["mass"].value, "use": r["use"].value} for n, r in self.rows.items()},
            "window": {"width": self.width.value, "unit": self.unit.value,
                       "center": self.center_g.value, "center_as": self.center_mode.value},
            "method": self.method.value, "template_strongest": self.n_strong.value,
            "ref_power_mW": self.ref_power.value, "max_shift_mT": self.max_shift.value,
            "frequency_fallback_GHz": self.freq.value, "sweep_kept_mT": self.keep_mT.value,
            "fit": {"model": self.model.value, f"max_dose_{unit}": self.max_dose.value, "weights": self.weights.value,
                    "De_may_be_negative": self.negative.value,
                    "points": {p["aliquot"]: bool(p["fit"].value) for p in self.points}},
            "De_Gy": None if self.drc is None else [self._gray * self.drc.De, self._gray * self.drc.De_sigma],
        }

    def results_csv(self) -> str:
        buf = io.StringIO()
        rows = self.results()
        if not rows:
            return ""
        wr = csv.DictWriter(buf, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
        return buf.getvalue()

    def aliquots(self) -> list[Aliquot]:
        """The points of the curve, for a report."""
        return [Aliquot(p["dose"], p["result"], p["spectra"], name=p["aliquot"], mass_mg=p["mass"] or None,
                        in_fit=bool(p["fit"].value), note=p["note"]) for p in self.points]

    @in_language
    def report(self) -> str:
        """HTML report of the equivalent dose alone."""
        if self.drc is None:
            raise PanelError(tr("Compute the intensities first"))
        return render_report(dose_response=self.drc, aliquots=self.aliquots(), dose_unit=self.dose_unit.value,
                             **self.meta.values())

    def _export(self) -> str:
        name = slug(self.meta.name.value)
        out = [download_link(f"{name}_De.html", self.report(), tr("Report")),
               download_link(f"{name}_intensities.csv", self.results_csv(), tr("Intensities (CSV)")),
               download_link(f"{name}_De_settings.json", json.dumps(self.settings(), indent=2),
                             tr("Settings (JSON)"))]
        if self.comparison:
            out.append(download_link("eprdating_De_methods.csv", self.comparison_csv(), tr("Methods (CSV)")))
        return links(*out)


def _dose_key(text: str) -> float:
    """Dose for sorting the files; those without one go last."""
    try:
        return float(text.replace(",", "."))
    except ValueError:
        return math.inf


def _short(x: float | None) -> str:
    return "?" if not x else f"{x:.6g}"


METHOD_LABELS = {"template": "Template (average shape)", "peak_to_peak": "Peak to peak",
                 "t1_b2": "T1-B2", "double_integral": "Double integral"}
MODEL_NAMES = {"LIN": "linear", "SSE": "saturating exponential", "EXPLIN": "exponential plus linear",
               "DSE": "double saturating exponential"}

__all__ = ["DePanel", "dose_from_name"]
