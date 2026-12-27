"""Interactive interface for Jupyter and Google Colab.

    from eprdating.gui import app
    app()              # app("es") opens it in Spanish

It starts by asking what is to be computed: only the equivalent dose, only
the sediment, only the dose rate, the age from data already at hand,
everything from the spectra, the age of a clay, many samples from a table, or
the doses of a series still to be measured. Only the steps of that choice are
shown, and what one step gives goes into the next. The language can be changed
at any moment. Needs ``ipywidgets`` and ``matplotlib``
(``pip install "eprdating[gui]"``; both come with Google Colab).

Each step is also available alone (:class:`DePanel`, :class:`GammaPanel`,
:class:`AgePanel`, :class:`ClayPanel`, :class:`BatchPanel`, :class:`PlanPanel`) and can be driven from code, which is how it is tested.
"""

from __future__ import annotations

import math
from typing import ClassVar

try:
    import ipywidgets as _w
except ImportError as e:  # pragma: no cover
    raise ImportError('the interface needs ipywidgets: pip install "eprdating[gui]"') from e

from ..i18n import LANGUAGES, get_language, language, tr
from ._common import ReportMeta, Texts, add_class, logo, row, show, style_widget
from .age import AgePanel
from .batch import BatchPanel
from .clay import ClayPanel
from .de import DePanel
from .gamma import GammaPanel
from .plan import PlanPanel

_ICON = ('<svg width="34" height="34" viewBox="0 0 34 34" fill="none" stroke="#002060" stroke-width="2" '
         'stroke-linecap="round" stroke-linejoin="round">{}</svg>')
_ICONS = {
    "dose": _ICON.format('<path d="M3 30h28M3 30V4"/><path stroke="#00a2e8" stroke-width="2.6" d="M6 25C13 14 20 9 30 7"/>'
                         '<circle cx="9" cy="20.6" r="1.6" fill="#002060"/><circle cx="17" cy="12.6" r="1.6" fill="#002060"/>'
                         '<circle cx="27" cy="7.8" r="1.6" fill="#002060"/>'),
    "sediment": _ICON.format('<path d="M3 9c5-4 9 3 14 0s9-2 14 0v20H3z"/><path stroke="#00a2e8" d="M3 16c5-3 9 3 14 0s9-2 14 0"/>'
                             '<path d="M3 23c5-3 9 3 14 0s9-2 14 0"/>'),
    "rate": _ICON.format('<path d="M9 5c3-2 5 1 8 1s5-3 8-1c4 3 2 9 1 12-1 5-1 12-4 12s-2-8-5-8-2 8-5 8-3-7-4-12C7 14 5 8 9 5z"/>'
                         '<path stroke="#00a2e8" stroke-width="2.6" d="M2 27l5-4M32 27l-5-4M17 2v0"/>'),
    "age": _ICON.format('<path d="M8 3h18M8 31h18M10 3c0 8 14 9 14 14S10 23 10 31M24 3c0 8-14 9-14 14s14 6 14 14"/>'
                        '<path stroke="#00a2e8" stroke-width="2.6" d="M13 27h8"/>'),
    "all": _ICON.format('<path stroke="#00a2e8" stroke-width="2.6" d="M2 21h5l3-3 4-14 5 24 3-6 3 2h7"/>'),
    "clay": _ICON.format('<path d="M17 4l12 6-12 6-12-6z"/><path stroke="#00a2e8" d="M5 17l12 6 12-6"/>'
                         '<path d="M5 24l12 6 12-6"/>'),
    "table": _ICON.format('<path d="M3 5h28v24H3zM3 21h28M12 5v24"/><path stroke="#00a2e8" stroke-width="2.6" '
                          'd="M3 13h28"/>'),
    "plan": _ICON.format('<path d="M3 30h28M3 30V4"/><path stroke="#00a2e8" stroke-width="2.6" '
                         'stroke-dasharray="3 5" d="M6 25C13 14 20 9 30 7"/><path d="M9 27v6M17 27v6M27 27v6"/>'),
}


class App:
    """The interface. ``app.de``, ``app.gamma``, ``app.age``, ``app.clay``,
    ``app.batch`` and ``app.plan`` are the steps and ``app.choose(goal)`` does
    what the first screen does; the goals are the keys of ``GOALS``."""

    GOALS: ClassVar[dict[str, tuple[str, ...]]] = {
        "dose": ("de",), "sediment": ("gamma",), "rate": ("age",), "age": ("age",), "all": ("de", "gamma", "age"),
        "clay": ("clay",), "table": ("batch",), "plan": ("plan",)}

    def __init__(self, lang: str | None = None) -> None:
        self.T = T = Texts(lang or get_language())
        self.meta = ReportMeta(T)
        self.age = AgePanel(T=T, meta=self.meta, sources=self._sources)
        self.clay = ClayPanel(T=T, meta=self.meta, sources=self._clay_sources)
        self.de = DePanel(on_de=self._set_De, T=T, meta=self.meta)
        self.gamma = GammaPanel(on_sediment=self._set_sediment, T=T, meta=self.meta)
        self.batch = BatchPanel(T=T, meta=self.meta)
        self.plan = PlanPanel(T=T, meta=self.meta, pilot=lambda: (self.de.drc, self.de.dose_unit.value))
        self.panels = {"de": self.de, "gamma": self.gamma, "age": self.age, "clay": self.clay, "batch": self.batch,
                       "plan": self.plan}
        self.goal: str | None = None
        self.step: str | None = None
        self._build()

    # ---- layout ------------------------------------------------------------
    def _build(self) -> None:
        from .. import __version__

        T = self.T
        self.language = _w.ToggleButtons(options=[(name, k) for k, name in LANGUAGES.items()], value=T.lang)
        self.language.style.button_width = "auto"
        self.language.observe(lambda ch: T.set(ch["new"]), names="value")
        self.header = _w.HTML()

        def title():
            self.header.value = (
                f'<div class="epd-logo">{logo()}<div><b>EPRdating</b><small>{tr("ESR dating of tooth enamel and clays")} · '
                f'{__version__} · <a href="https://github.com/MiguelGamezL/EPRdating/blob/main/docs/guide.md" '
                f'target="_blank">{tr("documentation")}</a></small></div></div>')

        T.bind(title)

        self.home = _w.VBox([
            T.html("What do you need to compute?", "<h2>{}</h2>"),
            T.html("Choose one: only what it needs will be asked. You can change it later without losing what you "
                   "have typed.", '<p class="epd-lead">{}</p>'),
            add_class(_w.Box([self._pick(g) for g in self.GOALS]), "epd-goals"),
        ])

        self.back = T(_w.Button(icon="arrow-left", layout=_w.Layout(width="auto")), "Choose another calculation")
        self.back.on_click(lambda _: self.choose(None))
        self._step_btns = {}
        for k in ("de", "gamma", "age"):
            b = add_class(_w.Button(layout=_w.Layout(width="auto")), "epd-step")
            b.on_click(lambda _, k=k: self.go(k))
            self._step_btns[k] = b
        T.bind(self._name_steps)
        self.steps = add_class(row(self.back, *self._step_btns.values()), "epd-steps")
        self.next = _w.Button(button_style="primary", layout=_w.Layout(width="auto"))
        self.next.on_click(lambda _: self._advance())
        self.de.dose_unit.observe(lambda _: self._rename_next(), names="value")
        T.bind(self._name_next)
        self.widget = _w.VBox([p.widget for p in self.panels.values()])
        self.work = _w.VBox([self.steps, self.widget, row(self.next)])
        self.box = add_class(_w.VBox([style_widget(), add_class(_w.HBox([self.header, self.language]), "epd-head"),
                                      self.home, self.work]), "epd")
        self.choose(None)

    def _pick(self, goal: str) -> _w.Box:
        """A card of the first screen: the whole card is the button."""
        text, btn = _w.HTML(), _w.Button(layout=_w.Layout(width="100%"))

        def write():
            title, about = {
                "dose": (tr("Only the equivalent dose"), tr("From the EPR spectra of the dose series to De.")),
                "sediment": (tr("Only the sediment"), tr("U, Th and K from HPGe spectra, and their dose rates.")),
                "rate": (tr("Only the dose rate"), tr("Of a tooth in its sediment, without De.")),
                "age": (tr("The age, with data I already have"),
                        tr("Type De and the contents (µg/g or Bq/kg), or the total dose rate.")),
                "all": (tr("Everything, from the spectra"), tr("EPR and gamma spectra, dose rate and age.")),
                "clay": (tr("The age of a clay"), tr("Kaolinite and others: alpha dose of the rock, ages in Ma.")),
                "table": (tr("Several samples at once"),
                          tr("From a table filled in with a spreadsheet, with the joint age of each level.")),
                "plan": (tr("Plan a dose series"), tr("Which doses to give, and the error of De to expect.")),
            }[goal]
            text.value = f"{_ICONS[goal]}<b>{title}</b><span>{about}</span>"
            btn.description = title

        self.T.bind(write)
        btn.on_click(lambda _: self.choose(goal))
        return add_class(_w.Box([text, btn]), "epd-pick")

    def _name_steps(self) -> None:
        names = {"de": tr("Equivalent dose"), "gamma": tr("Sediment"), "age": tr("Age")}
        for i, (k, b) in enumerate(self._step_btns.items(), 1):
            b.description = f"{i} · {names[k]}"

    def _name_next(self) -> None:
        clay = self.de.dose_unit.value == "kGy"
        text = {("all", "de"): tr("Next: the sediment"), ("all", "gamma"): tr("Next: the age"),
                ("dose", "de"): tr("Use this De for the age of a clay") if clay else tr("Use this De for an age"),
                ("sediment", "gamma"): tr("Use this sediment for an age")}.get((self.goal, self.step))
        self.next.description = (text or "") + (" →" if text else "")
        show(self.next, text is not None)

    # ---- navigation ----------------------------------------------------------
    def choose(self, goal: str | None) -> None:
        """Show the steps of a goal; ``None`` goes back to the first screen."""
        if goal is not None and goal not in self.GOALS:
            raise ValueError(f"goal must be one of {tuple(self.GOALS)}")
        self.goal = goal
        show(self.home, goal is None)
        show(self.work, goal is not None)
        if goal is None:
            return
        self.age.set_goal("rate" if goal == "rate" else "age")
        several = len(self.GOALS[goal]) > 1
        for b in self._step_btns.values():
            show(b, several)
        self.go(self.GOALS[goal][0])

    def go(self, step: str) -> None:
        """Show one step: "de", "gamma" or "age"."""
        self.step = step
        for k, panel in self.panels.items():
            show(panel.widget, k == step)
        for k, b in self._step_btns.items():
            (b.add_class if k == step else b.remove_class)("epd-on")
        if step == "plan":
            self.plan._visibility()  # there may be a fit to start from
        self._rename_next()

    def _rename_next(self) -> None:
        with language(self.T.lang):
            self._name_next()

    def _advance(self) -> None:
        if self.goal == "all":
            order = self.GOALS["all"]
            self.go(order[order.index(self.step) + 1])
        else:
            self.choose("clay" if self.goal == "dose" and self.de.dose_unit.value == "kGy" else "age")

    def _set_De(self, value: float, sigma: float) -> None:
        self.age.set_De(value, sigma)
        self.clay.set_De(value, sigma)

    def _set_sediment(self, sed) -> None:
        self.age.set_sediment(sed)
        self.clay.set_sediment(sed)

    def set_language(self, lang: str) -> None:
        self.language.value = lang

    # ---- report ----------------------------------------------------------------
    def _sources(self) -> dict:
        """The EPR and gamma results behind the values of the Age step, when
        those values are the ones they gave."""
        return self._behind(self.age._used or {})

    def _clay_sources(self) -> dict:
        return self._behind(self.clay._used or {})

    def _behind(self, used: dict) -> dict:
        out: dict = {}
        sample = used.get("sample")
        tooth = getattr(sample, "tooth", sample)
        De = used.get("De") or getattr(tooth, "De", None)
        d = self.de.drc
        if d is not None and De is not None and math.isclose(De[0], self.de._gray * d.De, rel_tol=2e-3):
            out.update(dose_response=d, aliquots=self.de.aliquots(), dose_unit=self.de.dose_unit.value)
        g = self.gamma.sediment
        if g is not None and tooth is not None and math.isclose(tooth.sediment.U[0], float(g.U), rel_tol=2e-3) \
                and math.isclose(tooth.sediment.K[0], float(g.K), rel_tol=2e-3):
            out["gamma"] = self.gamma.result
        return out

    def _ipython_display_(self):
        from IPython.display import display

        display(self.box)


def app(lang: str | None = None) -> App:
    """Open the interface (in a notebook cell: ``app()``, or ``app("es")``)."""
    return App(lang)


__all__ = ["AgePanel", "App", "BatchPanel", "ClayPanel", "DePanel", "GammaPanel", "PlanPanel", "app"]
