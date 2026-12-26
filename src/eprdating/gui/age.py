"""Age panel: De, tooth, sediment and site → dose rate and age (Monte Carlo).

It also gives the dose rate alone, without a De, and the age from a total
dose rate obtained elsewhere.
"""

from __future__ import annotations

import json
from collections.abc import Callable

import ipywidgets as w
import numpy as np

from .. import __version__
from .._types import as_value, format_value
from ..age import ToothSample, age_from_dose_rate
from ..budget import error_budget, label_of
from ..dose_rate import BQ_PER_KG, Sediment, available_factor_sets, cosmic_dose_rate
from ..history import History
from ..i18n import tr
from ..onegroup import ToothLayers
from ..record import load_record
from ..report import render_report
from ..uptake import USModel
from ..usesr import USESRMC, UseriesData, USESRSample
from ._common import (
    FULL,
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
    uploaded,
    value_field,
)

UPTAKE = {"EU (p = -1)": -1.0, "LU (p = 0)": 0.0, "US (give p)": None}
_US = "US (give p)"


class AgePanel(Panel):
    """Dose rate and age of a tooth (one step of :func:`eprdating.gui.app`).

    :meth:`sample` builds the :class:`~eprdating.ToothSample` or
    :class:`~eprdating.USESRSample` from the form and :meth:`fill` does the
    opposite; :meth:`compute` gives the result and :meth:`report` its report.
    ``goal`` is "age" or "rate" (dose rate without De, :meth:`set_goal`).
    """

    def __init__(self, T: Texts | None = None, meta: ReportMeta | None = None,
                 sources: Callable[[], dict] | None = None) -> None:
        super().__init__(T, meta)
        self.sources = sources or dict
        self.goal = "age"
        self.result = None
        self.mc = None
        self.budget = None
        self._used = None
        self._build()

    # ---- widgets -----------------------------------------------------------
    def _build(self) -> None:
        T = self.T
        v = lambda label, x, s, unit="": value_field(T, label, x, s, unit)

        self.source = T.options(w.ToggleButtons(options=["tooth", "known"], value="tooth"),
                                lambda: [(tr("From the tooth and the sediment"), "tooth"),
                                         (tr("I already have the total dose rate"), "known")])
        self.source.style.button_width = "auto"
        self.source.observe(lambda _: self._visibility(), names="value")
        self.open = T(w.FileUpload(accept=".json,.html", multiple=False, layout=w.Layout(width="auto")),
                      "Open a saved sample or report")
        self.open.observe(self._on_open, names="value")

        self.De = v("Equivalent dose De", 0.0, 0.0, "Gy")
        self.known_rate = v("Total dose rate", 0.0, 0.0, "Gy/ka")
        self.time = v("Burial time to consider", 50.0, 0.0, "ka")

        # tooth
        self.enamel_U = v("Enamel U", 0.5, 0.05, "µg/g")
        self.dentine_U = v("Dentine U", 10.0, 1.0, "µg/g")
        self.enamel_um = v("Enamel thickness", 1000.0, 100.0, "µm")
        self.strip_out = v("Removed, outer side", 50.0, 20.0, "µm")
        self.strip_in = v("Removed, inner side", 50.0, 20.0, "µm")
        self.dentine_um = v("Dentine thickness", 2000.0, 0.0, "µm")
        self.dentine_water = v("Dentine water", 0.05, 0.02)
        self.enamel_water = v("Enamel water", 0.0, 0.0)
        self.k_alpha = v("Alpha efficiency k", 0.13, 0.02)
        self.alpha_mode = T.options(w.Dropdown(options=["constant", "energy"], value="constant", **FULL),
                                    lambda: [(tr("constant"), "constant"), (tr("follows the alpha energy"), "energy")])
        self.uptake_mode = T.options(w.Dropdown(options=["assumed", "US", "CSUS"], value="assumed", **FULL),
                                     lambda: [(tr("assumed (early, linear or p)"), "assumed"),
                                              (tr("US-ESR, from U-series ratios"), "US"),
                                              (tr("CSUS-ESR, from U-series ratios"), "CSUS")])
        self.uptake_mode.observe(lambda _: self._visibility(), names="value")
        self.up_e, self.p_e, self._up_e = self._uptake_field("Uptake in the enamel")
        self.up_d, self.p_d, self._up_d = self._uptake_field("Uptake in the dentine")
        self.up_c, self.p_c, self._up_c = self._uptake_field("Uptake in the cementum")
        self.r_e = v("²³⁴U/²³⁸U enamel", 1.0, 0.0)
        self.r_d = v("²³⁴U/²³⁸U dentine", 1.0, 0.0)
        self.th_e = v("²³⁰Th/²³⁴U enamel", 0.0, 0.0)
        self.th_d = v("²³⁰Th/²³⁴U dentine", 0.0, 0.0)
        self.rn_e = v("Radon loss enamel", 0.0, 0.0, "(0–1)")
        self.rn_d = v("Radon loss dentine", 0.0, 0.0, "(0–1)")
        self.cem_U = v("Cementum U", 0.0, 0.0, "µg/g")
        self.cem_um = v("Cementum thickness", 0.0, 0.0, "µm")
        self.cem_water = v("Cementum water", 0.0, 0.0)
        self.by_segment = checkbox(T, "Beta attenuation per segment of the uranium chain (as ROSY; untick for a "
                                      "single factor, as DATA)")
        self.alpha_escape = checkbox(T, "Alphas crossing the enamel surfaces (as ROSY; matters when little is removed)",
                                     value=False)
        self.factors = w.Dropdown(options=available_factor_sets(), value="guerin_2011", **FULL)

        # sediment
        self.sed_unit = T.options(w.ToggleButtons(options=["content", "activity"], value="content"),
                                  lambda: [("µg/g, %", "content"), ("Bq/kg", "activity")])
        self.sed_unit.style.button_width = "auto"
        self.sed_unit.observe(self._convert_sediment, names="value")
        self.sed_U = v("U (²³⁸U)", 2.0, 0.1, "µg/g")
        self.sed_Th = v("Th (²³²Th)", 6.0, 0.3, "µg/g")
        self.sed_K = v("K (⁴⁰K)", 1.0, 0.05, "%")
        self.sed_Ura = v("²²⁶Ra, if measured apart (0: equilibrium)", 0.0, 0.0, "µg/g")
        self.sed_water = v("Water (water mass / dry mass)", 0.10, 0.05)

        # gamma and cosmic
        self.gamma_mode = T.options(w.Dropdown(options=["from the sediment", "measured in situ"],
                                               value="from the sediment", **FULL),
                                    lambda: [(tr("from the sediment"), "from the sediment"),
                                             (tr("measured in situ"), "measured in situ")])
        self.gamma = v("Gamma dose rate in situ", 0.0, 0.0, "Gy/ka")
        self.cosmic_mode = T.options(w.Dropdown(options=["from depth and site", "given"],
                                                value="from depth and site", **FULL),
                                     lambda: [(tr("from depth and site"), "from depth and site"),
                                              (tr("known value"), "given")])
        for d in (self.gamma_mode, self.cosmic_mode):
            d.observe(lambda _: self._visibility(), names="value")
        self.depth, self.density, self.lat, self.lon, self.alt = (number(x) for x in (1.0, 1.9, 4.6, -74.1, 2600.0))
        self.cosmic = v("Cosmic dose rate", 0.15, 0.015, "Gy/ka")

        self.n_mc = w.BoundedIntText(value=1000, min=0, max=100000, **FULL)
        self.run = button(T, "Compute", "play", primary=True)
        self._on(self.run, self.compute, "result")
        self.summary, self.out, self.budget_html = w.HTML(), w.HTML(), w.HTML()

        self._cards = {
            "source": card(T, "Dose rate", self.source, row(self.open), self._place("open")),
            "De": card(T, "Equivalent dose",
                       hint(T, "It is filled in after a fit in the EPR step, or type the value you have."),
                       grid(self.De)),
            "known": card(T, "Total dose rate",
                          hint(T, "Total dose rate to the enamel, already corrected for water and attenuation. It is "
                                  "taken as constant in time."), grid(self.known_rate)),
            "tooth": card(T, "Tooth",
                          grid(self.enamel_U, self.dentine_U, self.r_e, self.r_d),
                          grid(self.enamel_um, self.strip_out, self.strip_in, self.dentine_um),
                          grid(field(T, "Uranium uptake", self.uptake_mode), self._up_e, self._up_d,
                               self.th_e, self.th_d),
                          More(T, "Advanced options",
                               grid(self.dentine_water, self.enamel_water, self.k_alpha,
                                    field(T, "k with the alpha energy", self.alpha_mode), self.rn_e, self.rn_d,
                                    field(T, "Conversion factors", self.factors)),
                               self.by_segment, self.alpha_escape,
                               hint(T, "Cementum on the outer side of the enamel, if there is any:"),
                               grid(self.cem_U, self.cem_um, self.cem_water, self._up_c)).widget),
            "sediment": card(T, "Sediment",
                             hint(T, "Contents per dry mass, from the gamma step or from a study you already have. "
                                     "If only ²²⁶Ra was measured, leave U at 0."),
                             self.sed_unit,
                             grid(self.sed_U, self.sed_Th, self.sed_K, self.sed_Ura, self.sed_water)),
            "site": card(T, "Gamma and cosmic",
                         grid(field(T, "Gamma dose rate", self.gamma_mode), self.gamma,
                              field(T, "Cosmic dose rate", self.cosmic_mode), self.cosmic),
                         self._site_box()),
            "result": card(T, "Result",
                           grid(self.time, field(T, "Monte Carlo draws (0: none)", self.n_mc)),
                           row(self.run), self._place("result"), self.summary, self.out, self.budget_html),
            "report": self._report_card(None, self._export),
        }
        self.widget = w.VBox(list(self._cards.values()))
        self._visibility()
        T.bind(self._refresh)

    def _uptake_field(self, label: str):
        dd = self.T.options(w.Dropdown(options=list(UPTAKE), value="LU (p = 0)", **FULL),
                            lambda: [(tr("early (EU, p = −1)"), "EU (p = -1)"), (tr("linear (LU, p = 0)"), "LU (p = 0)"),
                                     (tr("other: give p"), _US)])
        p = w.FloatText(value=0.0, layout=w.Layout(width="90px", display="none"))
        dd.observe(lambda ch: show(p, ch["new"] == _US), names="value")
        return dd, p, field(self.T, label, w.HBox([dd, p], layout=w.Layout(width="100%")))

    def _site_box(self) -> w.Box:
        T = self.T
        self._site = grid(field(T, "Depth", self.depth, "m"), field(T, "Density of the overburden", self.density, "g/cm³"),
                          field(T, "Latitude", self.lat, "°"), field(T, "Longitude", self.lon, "°"),
                          field(T, "Altitude", self.alt, "m"))
        add_class(self._site, "epd-tight")
        return self._site

    def _visibility(self) -> None:
        """Only the fields the chosen calculation needs."""
        rate, known = self.goal == "rate", self.goal == "age" and self.source.value == "known"
        show(self.source, not rate)
        show(self._cards["De"], not rate)
        show(self._cards["known"], known)
        for k in ("tooth", "sediment", "site"):
            show(self._cards[k], not known)
        show(self.time, rate)
        us = not rate and self.uptake_mode.value != "assumed"
        for f in (self._up_e, self._up_d):
            show(f, not us)
        for f in (self.th_e, self.th_d):
            show(f, us)
        show(self.gamma, self.gamma_mode.value == "measured in situ")
        show(self.cosmic, self.cosmic_mode.value == "given")
        show(self._site, self.cosmic_mode.value != "given")

    def set_goal(self, goal: str) -> None:
        """"age", or "rate" for the dose rate of a tooth without De."""
        if goal not in ("age", "rate"):
            raise ValueError('goal must be "age" or "rate"')
        if goal != self.goal:
            self.goal = goal
            self._clear()
        self._visibility()

    def _clear(self) -> None:
        self.result = self.mc = self.budget = self._used = None
        self.summary.value = self.out.value = self.budget_html.value = self.export_html.value = ""

    def _refresh(self) -> None:
        self._say("")
        if self.result is not None:
            self._show()

    # ---- links from the other steps -----------------------------------------
    def set_De(self, value: float, sigma: float) -> None:
        set_value(self.De, value, sigma)

    def _sediment_fields(self):
        return ((self.sed_U, "U"), (self.sed_Th, "Th"), (self.sed_K, "K"), (self.sed_Ura, "U"))

    def _convert_sediment(self, change) -> None:
        """Same contents in the other unit."""
        to_bq = change["new"] == "activity"
        for box, el in self._sediment_fields():
            f = BQ_PER_KG[el] if to_bq else 1 / BQ_PER_KG[el]
            v, s = read_value(box)
            box.value_widget.value, box.sigma_widget.value = float(f"{v * f:.6g}"), float(f"{s * f:.6g}")
            unit = "Bq/kg" if to_bq else "%" if el == "K" else "µg/g"
            box.unit_widget.value = f'<span class="epd-unit">{unit}</span>'

    def set_sediment(self, sed: Sediment) -> None:
        f = {k: BQ_PER_KG[k] if self.sed_unit.value == "activity" else 1.0 for k in BQ_PER_KG}
        for (box, el), x in zip(self._sediment_fields(), (sed.U, sed.Th, sed.K, sed.U_ra226 or 0.0), strict=True):
            q = as_value(x)
            set_value(box, q.value * f[el], q.sigma * f[el])
        if not isinstance(sed.water, History):
            q = as_value(sed.water)
            if q.value > 0:  # 0 is the gamma step's "not given": the water typed here stays
                set_value(self.sed_water, q.value, q.sigma)

    # ---- form → sample ---------------------------------------------------------
    def _uptake(self, dd, p) -> USModel:
        val = UPTAKE[dd.value]
        return USModel(float(p.value) if val is None else val)

    def _sediment(self) -> Sediment:
        f = {k: 1 / BQ_PER_KG[k] if self.sed_unit.value == "activity" else 1.0 for k in BQ_PER_KG}
        u, th, k, ra = (tuple(x * f[el] for x in read_value(box)) for box, el in self._sediment_fields())
        if ra[0] <= 0:
            ra = None
        elif u[0] <= 0:  # only 226Ra measured: the chain in equilibrium with it
            u, ra = ra, None
        return Sediment(U=u, Th=th, K=k, water=read_value(self.sed_water), U_ra226=ra)

    def _need_De(self) -> tuple[float, float]:
        de = read_value(self.De)
        if de[0] <= 0:
            raise PanelError(tr("Give a positive De"))
        return de

    @in_language
    def tooth(self) -> ToothSample:
        """The tooth in the form (without De when the goal is the dose rate)."""
        rv = read_value
        de = None if self.goal == "rate" else self._need_De()
        if self.cosmic_mode.value == "given":
            cosmic = rv(self.cosmic)
        else:
            cosmic = cosmic_dose_rate(float(self.depth.value), float(self.density.value), float(self.lat.value),
                                      float(self.lon.value), float(self.alt.value))
        gamma = rv(self.gamma) if self.gamma_mode.value == "measured in situ" else None
        if gamma is not None and gamma[0] <= 0:
            raise PanelError(tr("Give the gamma dose rate measured in situ"))
        geo = ToothLayers(enamel_um=rv(self.enamel_um), dentine_um=rv(self.dentine_um), cementum_um=rv(self.cem_um),
                          strip_outer_um=rv(self.strip_out), strip_inner_um=rv(self.strip_in))
        if rv(self.cem_U)[0] > 0 and rv(self.cem_um)[0] <= 0:
            raise PanelError(tr("Give the thickness of the cementum"))
        return ToothSample(
            De=de, enamel_U=rv(self.enamel_U), dentine_U=rv(self.dentine_U), sediment=self._sediment(), beta=geo,
            cosmic=cosmic, gamma=gamma, k_alpha=rv(self.k_alpha), alpha_efficiency=self.alpha_mode.value,
            dentine_water=rv(self.dentine_water), enamel_water=rv(self.enamel_water),
            uptake_enamel=self._uptake(self.up_e, self.p_e), uptake_dentine=self._uptake(self.up_d, self.p_d),
            u234_u238_enamel=rv(self.r_e), u234_u238_dentine=rv(self.r_d),
            radon_loss_enamel=rv(self.rn_e), radon_loss_dentine=rv(self.rn_d),
            cementum_U=rv(self.cem_U), cementum_water=rv(self.cem_water),
            uptake_cementum=self._uptake(self.up_c, self.p_c),
            factors=self.factors.value, beta_by_segment=bool(self.by_segment.value),
            alpha_escape=bool(self.alpha_escape.value),
        )

    @in_language
    def sample(self) -> ToothSample | USESRSample:
        """The sample in the form; a :class:`~eprdating.USESRSample` when the
        uptake comes from U-series ratios."""
        tooth = self.tooth()
        if self.goal == "rate" or self.uptake_mode.value == "assumed":
            return tooth
        data = {}
        for name, u, th, r in (("enamel", self.enamel_U, self.th_e, self.r_e),
                               ("dentine", self.dentine_U, self.th_d, self.r_d)):
            if read_value(u)[0] > 0:
                if read_value(th)[0] <= 0:
                    raise PanelError(tr("Give the ²³⁰Th/²³⁴U ratio of every tissue with uranium"))
                data[name] = UseriesData(read_value(th), read_value(r))
        if not data:
            raise PanelError(tr("US-ESR needs a tissue with uranium"))
        return USESRSample(tooth=tooth, **data)

    # ---- sample → form ---------------------------------------------------------
    def _on_open(self, change) -> None:
        files = uploaded(self.open)
        if not files:
            return
        clear_upload(self.open)
        self._guard(lambda: self.open_file(FilePool().add_bytes(*files[0])), "open")

    @in_language
    def open_file(self, path) -> None:
        """Fill the form from a record or a report."""
        self.fill(load_record(path))
        self._say(tr("Sample loaded in the form."), "ok")

    @in_language
    def fill(self, sample: ToothSample | USESRSample | Sediment) -> None:
        """Fill the form from a sample."""
        if isinstance(sample, Sediment):
            self.set_sediment(sample)
            return
        us = sample if isinstance(sample, USESRSample) else None
        t = us.tooth if us is not None else sample
        if not isinstance(t, ToothSample):
            raise PanelError(tr("The file does not hold a tooth"))
        b = t.beta
        if not isinstance(b, ToothLayers) or any(
                isinstance(x, History) for x in (t.gamma, t.cosmic, t.sediment.water)) or not all(
                isinstance(m, USModel) for m in (t.uptake_enamel, t.uptake_dentine, t.uptake_cementum)):
            raise PanelError(tr("This sample uses options that the form does not have (periods in the past, fixed beta "
                                "factors…); compute it from code"))

        def put(box, x):
            q = as_value(x)
            box.value_widget.value, box.sigma_widget.value = q.value, q.sigma

        self.sed_unit.value = "content"
        s = t.sediment
        for box, x in (
            (self.enamel_U, t.enamel_U), (self.dentine_U, t.dentine_U), (self.enamel_um, b.enamel_um),
            (self.dentine_um, b.dentine_um), (self.strip_out, b.strip_outer_um), (self.strip_in, b.strip_inner_um),
            (self.dentine_water, t.dentine_water), (self.enamel_water, t.enamel_water), (self.k_alpha, t.k_alpha),
            (self.r_e, t.u234_u238_enamel), (self.r_d, t.u234_u238_dentine), (self.rn_e, t.radon_loss_enamel),
            (self.rn_d, t.radon_loss_dentine), (self.cem_U, t.cementum_U), (self.cem_um, b.cementum_um),
            (self.cem_water, t.cementum_water), (self.sed_U, s.U), (self.sed_Th, s.Th), (self.sed_K, s.K),
            (self.sed_Ura, s.U_ra226 or 0.0), (self.sed_water, s.water), (self.cosmic, t.cosmic),
        ):
            put(box, x)
        self.cosmic_mode.value = "given"
        self.gamma_mode.value = "from the sediment" if t.gamma is None else "measured in situ"
        if t.gamma is not None:
            put(self.gamma, t.gamma)
        for dd, p, m in ((self.up_e, self.p_e, t.uptake_enamel), (self.up_d, self.p_d, t.uptake_dentine),
                         (self.up_c, self.p_c, t.uptake_cementum)):
            dd.value = {-1.0: "EU (p = -1)", 0.0: "LU (p = 0)"}.get(float(m.p), _US)
            p.value = float(m.p)
        self.alpha_mode.value = t.alpha_efficiency
        self.factors.value = t.factors
        self.by_segment.value, self.alpha_escape.value = t.beta_by_segment, t.alpha_escape
        if us is not None:
            for d, th, r in ((us.enamel, self.th_e, self.r_e), (us.dentine, self.th_d, self.r_d)):
                if d is not None:
                    put(th, d.th230_u234)
                    put(r, d.u234_u238)
        if us is None:
            self.uptake_mode.value = "assumed"
        elif self.uptake_mode.value == "assumed":
            self.uptake_mode.value = "US"
        self.source.value = "tooth"
        if t.De is not None:
            put(self.De, t.De)
        self._visibility()

    # ---- calculation -------------------------------------------------------------
    @in_language
    def compute(self):
        """Result with its Monte Carlo error and, for an age, the error budget."""
        n = int(self.n_mc.value)
        self._clear()
        if self.goal == "rate":
            t = read_value(self.time)
            if t[0] <= 0:
                raise PanelError(tr("Give a positive burial time"))
            s = self.tooth()
            self.result = s.dose_at(t[0])
            self.mc = s.dose_mc(t, n=n, seed=1) if n > 0 else None
            self._used = {"sample": s, "time": t}
        elif self.source.value == "known":
            de, rate = self._need_De(), read_value(self.known_rate)
            if rate[0] <= 0:
                raise PanelError(tr("Give a positive dose rate"))
            self.mc = age_from_dose_rate(de, rate, n=max(n, 5000), seed=1)
            self.result = self.mc.nominal
            self._used = {"De": de, "dose_rate": rate}
        else:
            s = self.sample()
            kw = {"model": self.uptake_mode.value} if isinstance(s, USESRSample) else {}
            self.result = s.age(**kw)
            self.mc = s.age_mc(n=n, seed=1, **kw) if n > 0 else None
            self._used = {"sample": s, **kw}
            if self._detail() is not None:
                self.budget = error_budget(s, **kw)
        self._show()
        return self.result

    def _detail(self):
        """The :class:`~eprdating.AgeResult` behind the result, if there is one."""
        return getattr(self.result, "detail", self.result)

    def _show(self) -> None:
        import matplotlib.pyplot as plt

        from .. import plot

        d, mc = self._detail(), self.mc
        if d is None:
            self.summary.value = message(self.result.summary(), "warn")
            return
        gy = lambda x, s=0.0: f"{format_value(x, s)} Gy"
        x = None if mc is None else np.asarray(getattr(mc, "samples", getattr(mc, "ages", None)))
        err = 0.0 if mc is None or x.size < 2 else mc.std
        rate = f"{d.mean_dose_rate:.3g} Gy/ka"
        if self.goal == "rate":
            if self._used["time"][1] == 0:  # all the spread of the dose is that of the dose rate
                rate = f"{format_value(d.mean_dose_rate, err / d.age)} Gy/ka"
            head = [(tr("Mean dose rate"), rate), (tr("Dose in {t} ka", t=f"{d.age:g}"), gy(d.De, err))]
        else:
            head = [(tr("Age"), f"{format_value(d.age, err)} ka"),
                    (tr("Equivalent dose"), gy(*_used_De(self._used, d.De))),
                    (tr("Mean dose rate"), rate)]
        self.summary.value = big(head) + self._intervals(x) + self._notes()

        figs = []
        if len([r for r in d.accumulated.values() if r]) > 1:
            figs.append(plt.subplots(figsize=(5.8, 3.7))[0])
            plot.plot_dose_rate(d, ax=figs[-1].axes[0])
        if mc is not None and self.goal == "age" and x.size > 1:
            figs.append(plt.subplots(figsize=(5.8, 3.7))[0])
            plot.plot_age_distribution(mc, ax=figs[-1].axes[0])
        self.out.value = figure_html(*figs, width=500) if figs else ""
        self._show_budget()

    def _intervals(self, x) -> str:
        if x is None or x.size < 2:
            return ""
        q = np.quantile(x, [0.025, 0.16, 0.84, 0.975])
        unit = "Gy" if self.goal == "rate" else "ka"
        rows = [{"k": "68 %", "v": f"{q[1]:.4g}–{q[2]:.4g} {unit}"}, {"k": "95 %", "v": f"{q[0]:.4g}–{q[3]:.4g} {unit}"}]
        return table_html(rows, [("k", tr("Interval")), ("v", tr("Monte Carlo"))])

    def _notes(self) -> str:
        out = ""
        if isinstance(self.mc, USESRMC) and self.mc.marginal:
            out += message(tr("Only {f} of the draws have a solution: the age is conditional on them.",
                              f=f"{self.mc.solved_fraction:.0%}"), "warn")
        r = self.result
        if getattr(r, "model", "") == "US" and hasattr(r, "p_enamel"):
            ps = [f"p ({tr(t)}) = {p:.2f}" for t, p in (("enamel", r.p_enamel), ("dentine", r.p_dentine))
                  if p is not None]
            out += message("; ".join(ps))
        return out

    def _show_budget(self) -> None:
        from .. import plot

        b = self.budget
        if b is None or not b.rows:
            self.budget_html.value = ""
            return
        top = b.rows[0]
        text = message(tr("Halving the uncertainty of {name} would take the age error from {a} to {b} ka.",
                          name=top.label, a=f"{b.sigma:.2g}", b=f"{b.if_halved(top.key):.2g}"))
        if b.without_sigma:
            text += message(tr("Given without uncertainty, so not in the age error: {names}.",
                               names=", ".join(label_of(k)[0] for k in b.without_sigma)), "warn")
        if b.uptake_range:
            text += message(tr("The uptake model is a choice, not part of the error: {ages}.",
                               ages="; ".join(f"{k} {a:.4g} ka" for k, a in b.uptake_range.items())))
        self.budget_html.value = (f'<div class="epd-h" style="margin-top:14px">{tr("Where the uncertainty comes from")}'
                                  "</div>" + figure_html(plot.plot_error_budget(b).figure, width=600) + text)

    # ---- export --------------------------------------------------------------------
    def settings(self) -> dict:
        """The form, as plain data."""
        boxes = {k: getattr(self, k) for k in (
            "De", "known_rate", "time", "enamel_U", "dentine_U", "enamel_um", "dentine_um", "strip_out", "strip_in",
            "dentine_water", "enamel_water", "k_alpha", "r_e", "r_d", "th_e", "th_d", "rn_e", "rn_d", "cem_U",
            "cem_um", "cem_water", "sed_U", "sed_Th", "sed_K", "sed_Ura", "sed_water", "gamma", "cosmic")}
        return {
            "eprdating": __version__, "goal": self.goal, "dose_rate_source": self.source.value,
            **{k: read_value(b) for k, b in boxes.items()},
            "sediment_unit": self.sed_unit.value,
            "alpha_efficiency": self.alpha_mode.value, "uptake": self.uptake_mode.value,
            "uptake_enamel": [self.up_e.value, self.p_e.value],
            "uptake_dentine": [self.up_d.value, self.p_d.value],
            "uptake_cementum": [self.up_c.value, self.p_c.value], "beta_by_segment": self.by_segment.value,
            "alpha_escape": self.alpha_escape.value,
            "factors": self.factors.value, "gamma_mode": self.gamma_mode.value,
            "cosmic_mode": self.cosmic_mode.value,
            "site": {"depth_m": self.depth.value, "density": self.density.value, "lat": self.lat.value,
                     "lon": self.lon.value, "altitude_m": self.alt.value},
            "monte_carlo": self.n_mc.value,
            "age_ka": None if self.goal == "rate" or self.result is None else self.result.age,
        }

    @in_language
    def report(self) -> str:
        """HTML report of the last result."""
        if self._used is None:
            raise PanelError(tr("Compute the result first"))
        extra = self.sources() if self.goal == "age" else {}
        return render_report(**self._used, mc=self.mc, budget=self.budget or False, n=0, **extra,
                             **self.meta.values())

    def _export(self) -> str:
        name = slug(self.meta.name.value)
        return links(download_link(f"{name}_report.html", self.report(), tr("Report")),
                     download_link(f"{name}_settings.json", json.dumps(self.settings(), indent=2),
                                   tr("Settings (JSON)")))


def _used_De(used: dict, De: float) -> tuple[float, float]:
    """De ± sigma of the calculation shown (the form may have changed since)."""
    s = used.get("sample")
    x = used["De"] if s is None else (s.tooth if isinstance(s, USESRSample) else s).De
    q = as_value(De if x is None else x)
    return q.value, q.sigma


__all__ = ["AgePanel"]
