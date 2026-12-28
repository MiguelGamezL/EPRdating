"""Clay panel: De and the rock around the clay → dose rate and age in Ma."""

from __future__ import annotations

import json
from collections.abc import Callable

import ipywidgets as w

from .. import __version__
from .._types import as_value
from ..budget import error_budget
from ..clay import ClaySample
from ..dose_rate import BQ_PER_KG, Sediment, available_factor_sets
from ..history import History
from ..i18n import tr
from ..record import load_record
from ..uptake import LinearUptake, USModel
from ._common import (
    FULL,
    FilePool,
    More,
    PanelError,
    PastWater,
    ReportMeta,
    Texts,
    card,
    checkbox,
    clear_upload,
    download_link,
    field,
    grid,
    hint,
    in_language,
    links,
    read_value,
    row,
    set_value,
    slug,
    uploaded,
    value_field,
)
from ._result import ResultPanel, not_in_form


class ClayPanel(ResultPanel):
    """Age of a clay (one step of :func:`eprdating.gui.app`).

    :meth:`sample` builds the :class:`~eprdating.ClaySample` of the form and
    :meth:`fill` does the opposite. De goes in kGy.
    """

    def __init__(self, T: Texts | None = None, meta: ReportMeta | None = None,
                 sources: Callable[[], dict] | None = None) -> None:
        super().__init__(T, meta)
        self.sources = sources or dict
        self._build()

    # ---- widgets -----------------------------------------------------------
    def _build(self) -> None:
        T = self.T
        v = lambda label, x, s, unit="": value_field(T, label, x, s, unit)
        self.open = T(w.FileUpload(accept=".json,.html", multiple=False, layout=w.Layout(width="auto")),
                      "Open a saved sample or report")
        self.open.observe(self._on_open, names="value")

        self.De = v("Equivalent dose De", 0.0, 0.0, "kGy")
        self.sed_unit = T.options(w.ToggleButtons(options=["content", "activity"], value="content"),
                                  lambda: [("µg/g, %", "content"), ("Bq/kg", "activity")])
        self.sed_unit.style.button_width = "auto"
        self.sed_unit.observe(self._convert, names="value")
        self.U = v("U (²³⁸U)", 10.0, 0.5, "µg/g")
        self.Th = v("Th (²³²Th)", 20.0, 1.0, "µg/g")
        self.K = v("K (⁴⁰K)", 0.05, 0.005, "%")
        self.Ra = v("²²⁶Ra, if measured apart (0: equilibrium)", 0.0, 0.0, "µg/g")
        self.water = v("Water (water mass / dry mass)", 0.05, 0.02)
        self.past = PastWater(T, v, "Ma")
        self.entry = T.options(w.Dropdown(options=["EU", "LU"], value="EU", **FULL),
                               lambda: [(tr("from the start"), "EU"), (tr("entered steadily"), "LU")])

        self.quartz = v("Quartz fraction", 0.0, 0.0, "(0–1)")
        self.radius = v("Quartz grain radius", 0.0, 0.0, "µm")
        self.other = v("Other minerals", 0.0, 0.0, "(0–1)")
        self.U_in = v("U giving alphas to the clay", 1.0, 0.0, "(0–1)")
        self.Th_in = v("Th giving alphas to the clay", 1.0, 0.0, "(0–1)")
        self.radon = v("²²²Rn activity ratio", 1.0, 0.0)
        self.thoron = v("²²⁰Rn activity ratio", 1.0, 0.0)

        self.k_alpha = v("Alpha efficiency k", 1.0, 0.0)
        self.gamma = v("Gamma dose rate in situ", 0.0, 0.0, "Gy/ka")
        self.cosmic = v("Cosmic dose rate", 0.0, 0.0, "Gy/ka")
        self.factors = w.Dropdown(options=available_factor_sets(), value="guerin_2011", **FULL)
        self.decay = checkbox(T, "Decay of U, Th and K since the clay formed (matters beyond some tens of Ma)")

        self.widget = w.VBox([
            card(T, "Equivalent dose",
                 hint(T, "In kaolinite it is measured on the A-centre (g = 2.049 and 2.002), usually with aliquots "
                         "irradiated with He⁺ ions. It is filled in after a fit in kGy, or type the value you have."),
                 row(self.open), self._place("open"), grid(self.De)),
            card(T, "Rock around the clay",
                 hint(T, "Contents of the whole rock, per dry mass."),
                 self.sed_unit, grid(self.U, self.Th, self.K, self.Ra, self.water,
                                     field(T, "Uranium in the rock", self.entry)), self.past.widget.widget),
            card(T, "Grains and radon",
                 hint(T, "The clay takes the whole alpha dose of the rock, some nine tenths of the total. Quartz "
                         "grains concentrate it in the clay; U and Th inside coarse minerals (zircon) and radon that "
                         "escapes reduce it."),
                 grid(self.quartz, self.radius, self.other), grid(self.U_in, self.Th_in, self.radon, self.thoron),
                 More(T, "Advanced options",
                      grid(self.k_alpha, self.gamma, self.cosmic, field(T, "Conversion factors", self.factors)),
                      hint(T, "k is 1 when the aliquots are irradiated with He⁺. Leave gamma at 0 to calculate it from "
                              "the rock."), self.decay).widget),
            self._result_card(),
            self._report_card(None, self._export),
        ])
        T.bind(self._refresh)

    def _fields(self):
        return ((self.U, "U"), (self.Th, "Th"), (self.K, "K"), (self.Ra, "U"))

    def _convert(self, change) -> None:
        """Same contents in the other unit."""
        to_bq = change["new"] == "activity"
        for box, el in self._fields():
            f = BQ_PER_KG[el] if to_bq else 1 / BQ_PER_KG[el]
            v, s = read_value(box)
            box.value_widget.value, box.sigma_widget.value = float(f"{v * f:.6g}"), float(f"{s * f:.6g}")
            unit = "Bq/kg" if to_bq else "%" if el == "K" else "µg/g"
            box.unit_widget.value = f'<span class="epd-unit">{unit}</span>'

    def set_De(self, value: float, sigma: float) -> None:
        """De in Gy, from the step of the equivalent dose."""
        set_value(self.De, value / 1e3, sigma / 1e3)

    def set_sediment(self, sed: Sediment) -> None:
        f = {k: BQ_PER_KG[k] if self.sed_unit.value == "activity" else 1.0 for k in BQ_PER_KG}
        for (box, el), x in zip(self._fields(), (sed.U, sed.Th, sed.K, sed.U_ra226 or 0.0), strict=True):
            q = as_value(x)
            set_value(box, q.value * f[el], q.sigma * f[el])

    # ---- form ↔ sample -------------------------------------------------------
    @in_language
    def sample(self) -> ClaySample:
        """The clay in the form."""
        rv = read_value
        De = rv(self.De)
        if De[0] <= 0:
            raise PanelError(tr("Give a positive De"))
        f = {k: 1 / BQ_PER_KG[k] if self.sed_unit.value == "activity" else 1.0 for k in BQ_PER_KG}
        U, Th, K, Ra = (tuple(x * f[el] for x in rv(box)) for box, el in self._fields())
        if Ra[0] <= 0:
            Ra = None
        elif U[0] <= 0:
            U, Ra = Ra, None
        q, other, radius = rv(self.quartz), rv(self.other), rv(self.radius)
        if q[0] > 0 and radius[0] <= 0:
            raise PanelError(tr("Give the mean radius of the quartz grains"))
        if q[0] + other[0] >= 1:
            raise PanelError(tr("Quartz and other minerals must add up to less than 1"))
        gamma = rv(self.gamma)
        return ClaySample(
            De=(1e3 * De[0], 1e3 * De[1]), sediment=Sediment(U=U, Th=Th, K=K, water=self.past.of(rv(self.water)), U_ra226=Ra),
            quartz=q, quartz_radius_um=radius, clay=(1 - q[0] - other[0], other[1]) if other[0] > 0 else None,
            U_in_clay=rv(self.U_in), Th_in_clay=rv(self.Th_in), radon=rv(self.radon), thoron=rv(self.thoron),
            k_alpha=rv(self.k_alpha), gamma=gamma if gamma[0] > 0 else None, cosmic=rv(self.cosmic),
            decay=bool(self.decay.value), factors=self.factors.value,
            uptake=LinearUptake() if self.entry.value == "LU" else None)

    def _on_open(self, change) -> None:
        files = uploaded(self.open)
        if not files:
            return
        clear_upload(self.open)
        self._guard(lambda: self.open_file(FilePool().add_bytes(*files[0])), "open")

    @in_language
    def open_file(self, path) -> None:
        """Fill the form from a record or a report."""
        if not self.fill(load_record(path)):
            self._say(tr("Sample loaded in the form."), "ok")

    @in_language
    def fill(self, c: ClaySample) -> list[str]:
        """Fill the form from a sample; says, and gives back, what the sample has
        and the form does not."""
        if not isinstance(c, ClaySample):
            raise PanelError(tr("The file does not hold a clay"))
        s = c.sediment
        if not PastWater.fits(s.water) or any(isinstance(x, History) for x in (s.U, s.Th, s.K, s.U_ra226)) \
                or c.uptake not in (None, USModel(-1.0), LinearUptake()):
            raise PanelError(tr("This sample uses options that the form does not have (periods in the past, fixed beta "
                                "factors…); compute it from code"))

        def put(box, x, k: float = 1.0):
            q = as_value(x)
            box.value_widget.value, box.sigma_widget.value = q.value * k, q.sigma * k

        self.sed_unit.value = "content"
        self.entry.value = "LU" if c.uptake == LinearUptake() else "EU"
        for box, x in ((self.U, s.U), (self.Th, s.Th), (self.K, s.K), (self.Ra, s.U_ra226 or 0.0),
                       (self.water, self.past.fill(s.water)), (self.quartz, c.quartz), (self.radius, c.quartz_radius_um),
                       (self.U_in, c.U_in_clay), (self.Th_in, c.Th_in_clay), (self.radon, c.radon),
                       (self.thoron, c.thoron), (self.k_alpha, c.k_alpha), (self.gamma, c.gamma or 0.0),
                       (self.cosmic, c.cosmic)):
            put(box, x)
        clay = None if c.clay is None else as_value(c.clay)
        rest = 0.0 if clay is None else 1 - as_value(c.quartz).value - clay.value
        put(self.other, (0.0, 0.0) if clay is None else (round(max(rest, 0.0), 9), clay.sigma))
        put(self.De, 1.0 if c.De is None else c.De, 1e-3)
        self.decay.value, self.factors.value = c.decay, c.factors
        try:
            form = self.sample()
        except PanelError as e:
            return self._say_lost([str(e)])
        finally:
            if c.De is None:
                put(self.De, 0.0)
        return self._say_lost(not_in_form(c, form, ("alpha_range_um",)))

    # ---- calculation -----------------------------------------------------------
    @in_language
    def compute(self):
        """Age with its Monte Carlo error and the error budget."""
        n = int(self.n_mc.value)
        self._clear()
        s = self.sample()
        self.result = s.age()
        self.mc = s.age_mc(n=n, seed=1) if n > 0 else None
        self._used = {"sample": s}
        self.budget = error_budget(s)
        self._show()
        return self.result

    def _sources(self) -> dict:
        return self.sources()

    # ---- export ----------------------------------------------------------------
    def settings(self) -> dict:
        """The form, as plain data."""
        boxes = ("De", "U", "Th", "K", "Ra", "water", "quartz", "radius", "other", "U_in", "Th_in", "radon", "thoron",
                 "k_alpha", "gamma", "cosmic")
        return {"eprdating": __version__, "material": "clay", **{k: read_value(getattr(self, k)) for k in boxes},
                "De_unit": "kGy", "content_unit": self.sed_unit.value, "decay": self.decay.value,
                "factors": self.factors.value, "uranium_entry": self.entry.value, "past_water": self.past.settings(),
                "monte_carlo": self.n_mc.value,
                "age_Ma": None if self.result is None else self.result.age / 1e3}

    def _export(self) -> str:
        name = slug(self.meta.name.value)
        return links(download_link(f"{name}_report.html", self.report(), tr("Report")),
                     download_link(f"{name}_settings.json", json.dumps(self.settings(), indent=2),
                                   tr("Settings (JSON)")))


__all__ = ["ClayPanel"]
