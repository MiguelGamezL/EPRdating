"""The result of an age or a dose rate, shown in the same way for every material."""

from __future__ import annotations

import ipywidgets as w
import numpy as np

from .._types import as_value, format_value
from ..budget import label_of
from ..i18n import tr
from ..report import halving_text, render_report
from ..usesr import USESRSample
from ._common import (
    Panel,
    PanelError,
    ReportMeta,
    Texts,
    big,
    button,
    card,
    field,
    figure_html,
    grid,
    in_language,
    message,
    row,
    table_html,
)


class ResultPanel(Panel):
    """A form that ends in an age or a dose rate.

    ``compute`` of the subclass leaves the result in ``result``, its Monte
    Carlo in ``mc``, the error budget in ``budget`` and what went into the
    calculation in ``_used``, and calls ``_show``. ``goal`` is "age" or "rate".
    """

    def __init__(self, T: Texts | None = None, meta: ReportMeta | None = None) -> None:
        super().__init__(T, meta)
        self.goal = "age"
        self.result = None
        self.mc = None
        self.budget = None
        self._used = None

    def _result_card(self, *inputs) -> w.VBox:
        """Number of draws, button and results."""
        T = self.T
        self.n_mc = w.BoundedIntText(value=1000, min=0, max=100000, layout=w.Layout(width="100%"))
        self.run = button(T, "Compute", "play", primary=True)
        self._on(self.run, self.compute, "result")
        self.summary, self.out, self.budget_html = w.HTML(), w.HTML(), w.HTML()
        return card(T, "Result", grid(*inputs, field(T, "Monte Carlo draws (0: none)", self.n_mc)),
                    row(self.run), self._place("result"), self.summary, self.out, self.budget_html)

    def _sources(self) -> dict:
        """More for the report: the spectra behind the values."""
        return {}

    @in_language
    def report(self) -> str:
        """HTML report of the last result."""
        if self._used is None:
            raise PanelError(tr("Compute the result first"))
        return render_report(**self._used, mc=self.mc, budget=self.budget or False, n=0, **self._sources(),
                             **self.meta.values())

    def _clear(self) -> None:
        self.result = self.mc = self.budget = self._used = None
        self.summary.value = self.out.value = self.budget_html.value = self.export_html.value = ""

    def _refresh(self) -> None:
        self._say("")
        if self.result is not None:
            self._show()

    def _detail(self):
        """The :class:`~eprdating.AgeResult` behind the result, if there is one."""
        return getattr(self.result, "detail", self.result)

    def _show(self) -> None:
        import matplotlib.pyplot as plt

        from .. import plot

        d, mc = self._detail(), self.mc
        if d is None:
            self._show_without_solution(mc)
            return
        k, dose = (1e-3, "kGy") if d.unit == "Ma" else (1.0, "Gy")
        gy = lambda x, s=0.0: f"{format_value(k * x, k * s)} {dose}"
        x = None if mc is None else np.asarray(getattr(mc, "samples", getattr(mc, "ages", None)))
        err = 0.0 if mc is None or x.size < 2 else mc.std
        rate = f"{d.mean_dose_rate:.3g} Gy/ka"
        if self.goal == "rate":
            if self._used["time"][1] == 0:  # all the spread of the dose is that of the dose rate
                rate = f"{format_value(d.mean_dose_rate, err / d.age)} Gy/ka"
            head = [(tr("Mean dose rate"), rate), (tr("Dose in {t} ka", t=f"{d.age:g}"), gy(d.De, err))]
        else:
            head = [(tr("Age"), f"{format_value(k * d.age, k * err)} {d.unit}"),
                    (tr("Equivalent dose"), gy(*_used_De(self._used, d.De))),
                    (tr("Mean dose rate"), rate)]
        self.summary.value = big(head) + self._intervals(x, k, dose if self.goal == "rate" else d.unit) + self._notes()

        figs = []
        if len([r for r in d.accumulated.values() if r]) > 1:
            figs.append(plt.subplots(figsize=(5.8, 3.7))[0])
            plot.plot_dose_rate(d, ax=figs[-1].axes[0])
        if mc is not None and self.goal == "age" and x.size > 1:
            figs.append(plt.subplots(figsize=(5.8, 3.7))[0])
            plot.plot_age_distribution(mc, ax=figs[-1].axes[0])
        self.out.value = figure_html(*figs, width=500) if figs else ""
        self._show_budget()

    def _say_lost(self, names: list[str]) -> list[str]:
        if names:
            self._say(tr("Loaded in the form, but it does not have everything of this sample, and the result will not be "
                         "the same: {names}. Compute it from code.", names=", ".join(names)), "warn")
        return names

    def _show_without_solution(self, mc) -> None:
        """No age with the values given; there may be one within their errors."""
        import matplotlib.pyplot as plt

        from .. import plot

        text = message(self.result.reason(), "warn")
        if mc is not None and mc.ages.size > 1:
            text += big([(tr("Age within the errors"), f"{format_value(mc.mean, mc.std)} ka")])
            text += self._intervals(mc.ages, 1.0, "ka") + self._notes()
            fig = plt.subplots(figsize=(5.8, 3.7))[0]
            plot.plot_age_distribution(mc, ax=fig.axes[0])
            self.out.value = figure_html(fig, width=500)
        elif mc is not None:
            text += message(tr("Nor is there one within their errors."), "warn")
        self.summary.value = text

    def _intervals(self, x, k: float, unit: str) -> str:
        if x is None or x.size < 2:
            return ""
        q = k * np.quantile(x, [0.025, 0.16, 0.84, 0.975])
        rows = [{"k": "68 %", "v": f"{q[1]:.4g}–{q[2]:.4g} {unit}"}, {"k": "95 %", "v": f"{q[0]:.4g}–{q[3]:.4g} {unit}"}]
        return table_html(rows, [("k", tr("Interval")), ("v", tr("Monte Carlo"))])

    def _notes(self) -> str:
        """Messages under the result."""
        return ""

    def _show_budget(self) -> None:
        from .. import plot

        b = self.budget
        if b is None or not b.rows:
            self.budget_html.value = ""
            return
        text = message(halving_text(b))
        if b.without_sigma:
            text += message(tr("Given without uncertainty, so not in the age error: {names}.",
                               names=", ".join(label_of(k)[0] for k in b.without_sigma)), "warn")
        if b.uptake_range:
            text += message(b.uptake_note())
        self.budget_html.value = (f'<div class="epd-h" style="margin-top:14px">{tr("Where the uncertainty comes from")}'
                                  "</div>" + figure_html(plot.plot_error_budget(b).figure, width=600) + text)


#: what a form without these fields stands for
_DEFAULTS = {"geo_dentine_mineral": 0.7, "geo_sediment_calcite": 0.0, "geo_radius_mm": 0.0}


def not_in_form(sample, form, options: tuple[str, ...], skip: tuple[str, ...] = ()) -> list[str]:
    """Names of the inputs of ``sample`` that ``form``, the sample that its form
    gives back, does not have. ``options`` are attributes to compare too."""
    out = set()

    def compare(a: dict, b: dict, default: dict | None) -> None:
        for k in a.keys() | b.keys():
            tissue = k.rpartition("_")[2]
            if k == "De" or k in skip or (tissue in ("enamel", "dentine", "cementum") and values[f"{tissue}_U"] == 0):
                continue
            x, y = (d.get(k, 0.0 if default is None else default.get(k)) for d in (a, b))
            if (x is None) != (y is None) or (x is not None and abs(x - y) > 1e-6 * max(abs(x), abs(y))):
                out.add(label_of(k)[0])

    values = {"enamel_U": 1.0, "dentine_U": 1.0, "cementum_U": 1.0, **sample._nominal()}
    compare(sample._nominal(), form._nominal(), _DEFAULTS)
    compare(sample._sigmas(), form._sigmas(), None)
    if any(getattr(sample, k) != getattr(form, k) for k in options):
        out.add(tr("some options of the calculation"))
    return sorted(out)


def _used_De(used: dict, De: float) -> tuple[float, float]:
    """De ± sigma of the calculation shown (the form may have changed since)."""
    s = used.get("sample")
    x = used["De"] if s is None else (s.tooth if isinstance(s, USESRSample) else s).De
    q = as_value(De if x is None else x)
    return q.value, q.sigma


__all__ = ["ResultPanel"]
