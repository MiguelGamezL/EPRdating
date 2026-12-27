"""Plan panel: which doses to give, and the error of De to expect."""

from __future__ import annotations

import csv
import io
import re
from collections.abc import Callable

import ipywidgets as w

from .._types import format_value
from ..i18n import tr
from ..plan import plan_from_pilot, plan_series, with_doses
from ._common import (
    FULL,
    More,
    Panel,
    PanelError,
    ReportMeta,
    Texts,
    add_class,
    big,
    button,
    card,
    download_link,
    field,
    figure_html,
    grid,
    hint,
    in_language,
    links,
    message,
    number,
    read_value,
    row,
    set_value,
    show,
    slug,
    table_html,
    value_field,
)

MODELS = ("LIN", "SSE", "EXPLIN")


class PlanPanel(Panel):
    """Plan of a dose series (one step of :func:`eprdating.gui.app`).

    ``pilot`` returns the fit made in the step of the equivalent dose, if any,
    and its unit: :meth:`from_pilot` takes De, D0, noise and scatter from it.
    """

    def __init__(self, T: Texts | None = None, meta: ReportMeta | None = None,
                 pilot: Callable[[], tuple] | None = None) -> None:
        super().__init__(T, meta)
        self.pilot = pilot or (lambda: (None, "Gy"))
        self.plan = None
        self.other = None
        self._build()

    def _build(self) -> None:
        from .de import MODEL_NAMES

        T = self.T
        self.unit = w.ToggleButtons(options=["Gy", "kGy"], value="Gy")
        self.unit.style.button_width = "auto"
        self.unit.observe(self._convert, names="value")
        self.De = value_field(T, "Expected De", 100.0, 30.0, "Gy")
        self.model = T.options(w.Dropdown(options=MODELS, value="SSE", **FULL),
                               lambda: [(f"{m} · {tr(MODEL_NAMES[m])}", m) for m in MODELS])
        self.D0 = number(1000.0)
        self.top = number(0.0)
        self._gy = [w.HTML('<span class="epd-unit">Gy</span>') for _ in range(2)]
        self.linear = number(0.0)
        self.aliquots = w.BoundedIntText(value=10, min=3, max=200, **FULL)
        self.scatter, self.noise = number(3.0), number(5.0)
        self.scans = w.BoundedIntText(value=1, min=1, max=100000, **FULL)
        self.from_fit = button(T, "Take them from the fit already made", "arrow-down")
        self._on(self.from_fit, self.from_pilot, "result")
        self.run = button(T, "Plan the series", "play", primary=True)
        self._on(self.run, self.compute, "result")
        self.summary, self.out = w.HTML(), w.HTML()
        self.mine = w.Text(placeholder="0, 0, 50, 100, 200, 400", **FULL)
        self.compare = button(T, "Compare", "balance-scale")
        self._on(self.compare, self.compare_mine, "mine")
        self.mine_html = w.HTML()

        self._D0 = field(T, "Saturation dose D0", add_class(w.HBox([self.D0, self._gy[0]]), "epd-line"))
        self._linear = field(T, "Slope of the linear part over the initial one", self.linear)
        self.model.observe(lambda _: self._visibility(), names="value")
        self.widget = w.VBox([
            card(T, "What is known beforehand",
                 hint(T, "De does not have to be known: give a rough value and how far off it may be. D0 comes from "
                         "earlier series of the same material (in tooth enamel, some hundreds to a few thousand Gy)."),
                 self.unit, row(self.from_fit), grid(self.De, field(T, "Model", self.model), self._D0, self._linear)),
            card(T, "What you can measure",
                 grid(field(T, "Aliquots, the natural ones included", self.aliquots),
                      field(T, "Scatter between aliquots", self.scatter, "%"),
                      field(T, "Noise of the natural with one scan", self.noise, "%"),
                      field(T, "Scans per spectrum", self.scans)),
                 grid(field(T, "Maximum dose (0: no limit)",
                            add_class(w.HBox([self.top, self._gy[1]]), "epd-line"))),
                 hint(T, "The scatter comes from the mass, the filling of the tube and the dose given, and more scans do "
                         "not reduce it. The noise is that of the signal of the natural aliquot: 5 % is a "
                         "signal-to-noise ratio of 20.")),
            card(T, "Series", row(self.run), self._place("result"), self.summary, self.out,
                 More(T, "Compare with my own doses",
                      hint(T, "Added doses separated by commas or spaces, repeated as many times as aliquots; decimals "
                              "with a point."),
                      grid(self.mine), row(self.compare), self._place("mine"), self.mine_html).widget),
        ])
        self._visibility()
        T.bind(self._refresh)

    def _visibility(self) -> None:
        show(self._D0, self.model.value != "LIN")
        show(self._linear, self.model.value == "EXPLIN")
        show(self.from_fit, self.pilot()[0] is not None)

    def _convert(self, change) -> None:
        """Same doses in the other unit."""
        f = 1e-3 if change["new"] == "kGy" else 1e3
        for x in (self.De.value_widget, self.De.sigma_widget, self.D0, self.top):
            x.value = float(f"{x.value * f:.6g}")
        for u in (self.De.unit_widget, *self._gy):
            u.value = f'<span class="epd-unit">{change["new"]}</span>'

    def _refresh(self) -> None:
        self._say("")
        if self.plan is not None:
            self._show()

    # ---- calculation ---------------------------------------------------------
    def _options(self) -> dict:
        top = float(self.top.value)
        return {"aliquots": int(self.aliquots.value), "scans": int(self.scans.value),
                "max_dose": top if top > 0 else None, "unit": self.unit.value}

    @in_language
    def compute(self):
        """The best series (:class:`~eprdating.plan.SeriesPlan`)."""
        self.plan = self.other = None
        self.summary.value = self.out.value = self.mine_html.value = ""
        De, model = read_value(self.De), self.model.value
        if De[0] <= 0:
            raise PanelError(tr("Give a positive De"))
        if model != "LIN" and self.D0.value <= 0:
            raise PanelError(tr("Give the saturation dose D0"))
        if self.scatter.value <= 0 and self.noise.value <= 0:
            raise PanelError(tr("Give the scatter between aliquots or the noise"))
        if self.aliquots.value < {"LIN": 3, "SSE": 4, "EXPLIN": 5}[model]:
            raise PanelError(tr("More aliquots are needed for this model"))
        self.plan = plan_series(De, None if model == "LIN" else float(self.D0.value), model=model,
                                scatter=self.scatter.value / 100, noise=self.noise.value / 100,
                                linear=float(self.linear.value) if model == "EXPLIN" else 0.0, **self._options())
        self._show()
        return self.plan

    @in_language
    def from_pilot(self) -> None:
        """Fill the form from the fit of the equivalent-dose step."""
        fit, unit = self.pilot()
        if fit is None:
            raise PanelError(tr("There is no fit yet"))
        if fit.model not in MODELS:
            raise PanelError(tr("There is no plan for the model of that fit"))
        p = plan_from_pilot(fit, aliquots=max(int(self.aliquots.value), 5))
        self.unit.value = unit
        set_value(self.De, p.De, min(float(fit.De_sigma), 0.8 * p.De))
        self.model.value = p.model
        if p.D0:
            self.D0.value = float(f"{p.D0:.4g}")
        self.linear.value = float(f"{p.linear:.3g}")
        self.scatter.value, self.noise.value = (float(f"{100 * x:.3g}") for x in (p.scatter, p.noise))
        self._say(tr("De, D0, scatter and noise taken from the fit. The noise is that of the scans it was measured "
                     "with, so here one scan stands for all of them."), "ok")

    @in_language
    def compare_mine(self):
        """The error with the doses typed."""
        if self.plan is None:
            self.compute()
        try:
            doses = [float(x) for x in re.split(r"[,;\s]+", self.mine.value.strip()) if x]
        except ValueError:
            raise PanelError(tr("Write only numbers, separated by commas or spaces")) from None
        if len(doses) < 3 or min(doses) < 0:
            raise PanelError(tr("Give at least three added doses"))
        self.other = with_doses(self.plan, doses)
        self._show_mine()
        return self.other

    # ---- results ---------------------------------------------------------------
    def _show(self) -> None:
        from .. import plot

        p, u = self.plan, self.plan.unit
        self.summary.value = big([
            (tr("Expected error of De"), f"{100 * p.relative:.2g} %"),
            ("De", f"{format_value(p.De, p.De_sigma)} {u}"),
            (tr("Largest dose"), f"{p.doses.max():g} {u}"),
        ]) + table_html([{"d": f"{d:g}", "n": n} for d, n in p.levels],
                        [("d", tr("Added dose ({unit})", unit=u)), ("n", tr("Aliquots"))]) + "".join(
            message(x) for x in self._advice())
        self.out.value = figure_html(plot.plot_series_plan(p, title="").figure, width=600) + links(
            download_link(f"{slug(self.meta.name.value)}_doses.csv", self.doses_csv(), tr("Doses (CSV)")))
        if self.other is not None:
            self._show_mine()

    def _advice(self) -> list[str]:
        p = self.plan
        lo, hi = p.De_range
        out = [tr("If De were between {a} and {b} {unit}, the error would be {p} % at worst.",
                  a=f"{lo:.3g}", b=f"{hi:.3g}", unit=p.unit, p=f"{100 * p.worst:.2g}")] if hi > lo else []
        n = 2 * p.doses.size
        if p.limited_by == "scatter":
            out.append(tr("The error comes mostly from the scatter between aliquots: more scans would not reduce it. "
                          "With {n} aliquots it would be {p} %.", n=n, p=f"{100 * p.error(aliquots=n) / p.De:.2g}"))
        else:
            out.append(tr("The error comes mostly from the noise. With {s} scans per spectrum it would be {p} %.",
                          s=4 * p.scans, p=f"{100 * p.error(scans=4 * p.scans) / p.De:.2g}"))
        return out

    def _show_mine(self) -> None:
        p, o = self.plan, self.other
        if o.De_sigma == float("inf"):
            self.mine_html.value = message(tr("These doses do not fix all the parameters of the model."), "warn")
            return
        better = o.De_sigma > 1.05 * p.De_sigma
        text = tr("With your doses: {a} %. With the series above, of {n} aliquots: {b} %.", a=f"{100 * o.relative:.2g}",
                  b=f"{100 * p.relative:.2g}", n=p.doses.size)
        self.mine_html.value = message(text, "warn" if better else "ok")

    def doses_csv(self) -> str:
        """One line per aliquot."""
        buf = io.StringIO()
        out = csv.writer(buf, lineterminator="\n")
        out.writerow(["aliquot", f"dose_{self.plan.unit}"])
        out.writerows([i, f"{d:g}"] for i, d in enumerate(self.plan.doses, 1))
        return buf.getvalue()


__all__ = ["PlanPanel"]
