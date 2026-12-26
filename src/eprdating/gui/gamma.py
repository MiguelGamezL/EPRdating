"""Sediment panel: HPGe spectra → U, Th, K → infinite-matrix dose rates."""

from __future__ import annotations

import json
import re
from collections.abc import Callable

import ipywidgets as w

from .. import __version__
from .._types import as_value, format_value
from ..dose_rate import Sediment, matrix_dose_rates, water_correction
from ..gamma import NATURAL_LINES, Reference, analyse, auto_calibrate, read_gamma
from ..i18n import tr
from ..report import render_report
from ._common import (
    FULL,
    FilePool,
    More,
    Panel,
    PanelError,
    ReportMeta,
    Texts,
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
    number,
    read_value,
    row,
    slug,
    table_html,
    uploaded,
    value_field,
)

SUFFIXES = (".spe", ".chn", ".n42", ".xml", ".cnf", ".spc", ".iec", ".txt", ".csv")
NONE = "(none)"
REFERENCES = {"U": "IAEA-RGU-1", "Th": "IAEA-RGTh-1", "K": "IAEA-RGK-1"}
REFERENCE_LABELS = {"U": "Uranium reference (RGU-1)", "Th": "Thorium reference (RGTh-1)",
                    "K": "Potassium reference (RGK-1)"}
#: words in a file name that suggest its role
_ROLE_HINTS = {
    "background": r"fondo|background|bkg|blank|empty|vac",
    "U": r"rgu|(^|[_\-\s])u([_\-\s.]|$)",
    "Th": r"rgth|(^|[_\-\s])th([_\-\s.]|$)",
    "K": r"rgk|(^|[_\-\s])k([_\-\s.]|$)",
}


def guess_role(name: str) -> str | None:
    """"background", "U", "Th", "K" or None, from a file name."""
    low = name.lower()
    for role, pat in _ROLE_HINTS.items():
        if re.search(pat, low):
            return role
    return None


class GammaPanel(Panel):
    """Sediment U, Th and K by the comparative method (one step of
    :func:`eprdating.gui.app`). Drive it from code with :meth:`load`,
    :meth:`set_roles` and :meth:`analyse`."""

    def __init__(self, on_sediment: Callable[[Sediment], None] | None = None, T: Texts | None = None,
                 meta: ReportMeta | None = None) -> None:
        super().__init__(T, meta)
        self.on_sediment = on_sediment
        self.pool = FilePool()
        self.result = None
        self.sediment = None
        self._sample_spectrum = None
        self._build()

    def _build(self) -> None:
        T = self.T
        self.upload = T(w.FileUpload(accept=",".join(SUFFIXES), multiple=True, button_style="primary",
                                     layout=w.Layout(width="auto")), "Upload spectra")
        self.upload.observe(self._on_upload, names="value")
        self.folder = T(w.Text(layout=w.Layout(width="360px")), "or the path of a folder", attr="placeholder")
        self.load_folder = button(T, "Load folder", "folder-open")
        self._on(self.load_folder, self._load_folder, "files")
        self.live_time = number(0.0)

        def files() -> w.Dropdown:
            return w.Dropdown(options=[NONE], **FULL)

        self.sample, self.background = files(), files()
        self.ref = {el: files() for el in REFERENCES}
        T.bind(self._label_files)
        self.sample_mass, self.ref_mass = number(500.0), number(500.0)
        self.ref_content = {"U": value_field(T, "U of the RGU-1", 400.0, 8.0, "µg/g"),
                            "Th": value_field(T, "Th of the RGTh-1", 800.0, 16.0, "µg/g"),
                            "K": value_field(T, "K of the RGK-1", 44.8, 0.3, "%")}
        self.water = value_field(T, "Water (water mass / dry mass)", 0.0, 0.0)
        self.equilibrium = checkbox(T, "Uranium chain in equilibrium (U from the daughters of ²²⁶Ra)")
        self.analyse_btn = button(T, "Analyse", "play", primary=True)
        self._on(self.analyse_btn, self.analyse, "result")
        self.summary = w.HTML()
        self.out = w.HTML()

        self.widget = w.VBox([
            card(T, "Gamma spectra of the sediment",
                 hint(T, "ORTEC (.Spe, .Chn), N42 and text with a header; Canberra .cnf, ORTEC .spc and IEC need the "
                         "optional package becquerel. Every spectrum is calibrated on its own natural lines."),
                 row(self.upload, self.folder, self.load_folder), colab_hint(T), self._place("files"),
                 More(T, "Advanced options",
                      grid(field(T, "Live time of files that do not give it", self.live_time, "s"))).widget, n=1),
            card(T, "What each file is",
                 hint(T, "The contents come from comparing the sample with three reference materials measured in the "
                         "same geometry (IAEA RGU-1, RGTh-1 and RGK-1)."),
                 grid(field(T, "Sample", self.sample), field(T, "Dry mass of the sample", self.sample_mass, "g"),
                      self.water, field(T, "Background", self.background)),
                 grid(*[field(T, label, self.ref[el]) for el, label in REFERENCE_LABELS.items()],
                      field(T, "Mass of each reference", self.ref_mass, "g")),
                 self.equilibrium,
                 More(T, "Certified contents of the references", grid(*self.ref_content.values())).widget,
                 row(self.analyse_btn), n=2),
            card(T, "Contents and dose rates", self._place("result"), self.summary, self.out, n=3),
            self._report_card(4, self._export),
        ])
        T.bind(self._refresh)

    def _label_files(self) -> None:
        for d in (self.sample, self.background, *self.ref.values()):
            old = d.value
            d.options = [(tr("(none)"), NONE), *[(n, n) for n in self.pool.names()]]
            d.value = old if old in (NONE, *self.pool.names()) else NONE

    def _refresh(self) -> None:
        self._say("")
        if self.result is not None:
            self._show()

    # ---- files -------------------------------------------------------------
    def _on_upload(self, change) -> None:
        files = uploaded(self.upload)
        if not files:
            return
        paths = [self.pool.add_bytes(n, c) for n, c in files]
        clear_upload(self.upload)
        self._guard(lambda: self.load(paths), "files")

    def _load_folder(self) -> None:
        self.load(self.pool.add_folder(self.folder.value.strip(), SUFFIXES))

    @in_language
    def load(self, paths) -> list[str]:
        """Add files and guess their roles from their names."""
        for p in paths:
            self.pool.add_path(p)
        names = self.pool.names()
        self._label_files()
        for n in names:
            role = guess_role(n)
            if role == "background" and self.background.value == NONE:
                self.background.value = n
            elif role in self.ref and self.ref[role].value == NONE:
                self.ref[role].value = n
        taken = {self.background.value, *(d.value for d in self.ref.values())}
        if self.sample.value == NONE:
            rest = [n for n in names if n not in taken]
            if rest:
                self.sample.value = rest[0]
        self._say(tr("{n} files loaded; check below what each one is.", n=len(names)), "ok")
        return names

    def set_roles(self, sample: str, U: str, Th: str, K: str, background: str | None = None) -> None:
        self.sample.value, self.ref["U"].value, self.ref["Th"].value, self.ref["K"].value = sample, U, Th, K
        self.background.value = background or NONE

    # ---- analysis ----------------------------------------------------------
    def _read(self, name: str):
        kw = {"live_time": float(self.live_time.value)} if self.live_time.value > 0 else {}
        sp = read_gamma(self.pool.paths[name], **kw)
        auto_calibrate(sp, NATURAL_LINES)
        return sp

    @in_language
    def analyse(self):
        if self.sample.value == NONE:
            raise PanelError(tr("Choose the spectrum of the sample"))
        refs = {}
        for el, d in self.ref.items():
            if d.value == NONE:
                continue
            v, s = read_value(self.ref_content[el])
            refs[el] = (self._read(d.value), Reference(REFERENCES[el], {el: (v, s)}, float(self.ref_mass.value)))
        if not refs:
            raise PanelError(tr("Choose at least one reference spectrum"))
        bg = None if self.background.value == NONE else self._read(self.background.value)
        sample = self._sample_spectrum = self._read(self.sample.value)
        self.result = analyse(sample, float(self.sample_mass.value), refs, background=bg)
        water = read_value(self.water)
        self.sediment = self.result.sediment(water=water, equilibrium=bool(self.equilibrium.value))
        self._show()
        if self.on_sediment is not None:
            self.on_sediment(self.sediment)
        self._say("")
        return self.result

    def _show(self) -> None:
        import matplotlib.pyplot as plt

        from .. import plot

        sed = self.sediment
        q = lambda x, unit: f"{format_value(as_value(x).value, as_value(x).sigma)} {unit}"
        act = sed.activities()
        contents = [{"what": "U (²³⁸U)", "c": q(sed.U, "µg/g"), "a": q(act["U238"], "Bq/kg")}]
        if sed.U_ra226 is not None:
            contents.append({"what": tr("U from ²²⁶Ra"), "c": q(sed.U_ra226, "µg/g"), "a": q(act["Ra226"], "Bq/kg")})
        contents += [{"what": "Th (²³²Th)", "c": q(sed.Th, "µg/g"), "a": q(act["Th232"], "Bq/kg")},
                     {"what": "K (⁴⁰K)", "c": q(sed.K, "%"), "a": q(act["K40"], "Bq/kg")}]
        ura = None if sed.U_ra226 is None else as_value(sed.U_ra226).value
        dry = matrix_dose_rates(as_value(sed.U).value, as_value(sed.Th).value, as_value(sed.K).value, U_ra226=ura)
        wet = as_value(sed.water).value
        rates = [{"radiation": tr(rad), "dry": f"{dry[rad]:.3f}", "wet": f"{water_correction(dry[rad], wet, rad):.3f}"}
                 for rad in ("alpha", "beta", "gamma")]
        ratio = self.result.activity_ratio_ra226_u238
        self.summary.value = (
            big([("U", q(sed.U, "µg/g")), ("Th", q(sed.Th, "µg/g")), ("K", q(sed.K, "%"))])
            + table_html(contents, [("what", ""), ("c", tr("Content (dry mass)")), ("a", tr("Activity (dry mass)"))])
            + ("" if ratio is None else f'<div class="epd-hint">²²⁶Ra/²³⁸U = {q(ratio, "")}</div>')
            + f'<div class="epd-label" style="margin-top:10px">{tr("Infinite-matrix dose rates (Gy/ka)")}</div>'
            + table_html(rates, [("radiation", ""), ("dry", tr("Dry")),
                                 ("wet", tr("With {w} water", w=f"{100 * wet:.3g} %"))], num=("dry", "wet")))
        fig, ax = plt.subplots(figsize=(10, 3.6))
        plot.plot_gamma_spectrum(self._sample_spectrum, ax=ax)
        self.out.value = figure_html(fig, plot.plot_gamma_lines(self.result)[0].figure, width=940)

    def settings(self) -> dict:
        return {
            "eprdating": __version__,
            "sample": self.sample.value, "background": self.background.value,
            "references": {el: d.value for el, d in self.ref.items()},
            "reference_contents": {el: read_value(b) for el, b in self.ref_content.items()},
            "sample_mass_g": self.sample_mass.value, "reference_mass_g": self.ref_mass.value,
            "water": read_value(self.water), "equilibrium": self.equilibrium.value,
            "live_time_s": self.live_time.value,
        }

    @in_language
    def report(self) -> str:
        """HTML report of the sediment alone."""
        if self.result is None:
            raise PanelError(tr("Analyse the spectra first"))
        return render_report(self.sediment, gamma=self.result, **self.meta.values())

    def _export(self) -> str:
        name = slug(self.meta.name.value)
        return links(download_link(f"{name}_sediment.html", self.report(), tr("Report")),
                     download_link(f"{name}_sediment.txt", self.result.summary(), tr("Lines (text)")),
                     download_link(f"{name}_sediment_settings.json", json.dumps(self.settings(), indent=2),
                                   tr("Settings (JSON)")))


__all__ = ["GammaPanel", "guess_role"]
