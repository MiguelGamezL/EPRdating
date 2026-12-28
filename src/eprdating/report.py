"""Report of a calculation: one HTML file with all its inputs and results.

    from eprdating import write_report

    write_report("S1.html", tooth, dose_response=drc, name="S1", lang="es")

The file opens in any browser, prints to PDF, and needs nothing else: figures
and styles are inside. It holds the result, every input with its uncertainty,
the conventions of the calculation, the error budget, a checklist of the data
a publication needs for its ages to be reproducible, and the record of the
sample, so that ``load_record("S1.html")`` gives it back.

Any part of the chain can be reported on its own:

* only the equivalent dose: ``write_report(path, dose_response=drc)``;
* only the sediment: ``write_report(path, sediment)`` or ``gamma=result``;
* only the dose rate: a :class:`~eprdating.ToothSample` with ``De=None`` and
  ``time=60`` (ka);
* a De and a total dose rate obtained elsewhere:
  ``write_report(path, De=(60, 3), dose_rate=(1.1, 0.08))``.

:func:`write_batch_report` does it for all the samples of a table.

Needs matplotlib for the figures.
"""

from __future__ import annotations

import base64
import datetime
import html
import io
import json
import math
import warnings
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

from ._types import Value, ValueLike, as_value, format_value
from .age import AgeMC, DoseMC, ToothSample, age_from_dose_rate
from .beta import BetaGeometry
from .budget import ErrorBudget, error_budget, label_of
from .clay import ClaySample
from .dose_rate import Sediment, _today, conversion_factors, matrix_dose_rates, water_correction
from .doseresponse import DoseResponseResult
from .history import History
from .i18n import get_language, language, tr
from .onegroup import ToothLayers
from .record import to_record
from .uptake import AUModel
from .usesr import USESRMC, USESRSample


@dataclass
class Aliquot:
    """One point of the dose-response curve, for the report.

    intensity : the :class:`~eprdating.spectra.Intensity` of the aliquot.
    spectra   : its spectra; the frequency, power and scans are taken from them.
    """

    dose: float
    intensity: object
    spectra: Sequence = ()
    name: str = ""
    mass_mg: float | None = None
    in_fit: bool = True
    note: str = ""


# ------------------------------------------------------------------ HTML

_CSS = """
:root{color-scheme:light}
*{box-sizing:border-box}
body{margin:0;background:#eef2f8;color:#16213a;font:15px/1.55 system-ui,-apple-system,"Segoe UI",Roboto,Arial,sans-serif}
main{max-width:920px;margin:24px auto;background:#fff;border-radius:14px;padding:36px 44px 44px;
box-shadow:0 1px 3px rgba(0,32,96,.12)}
header{display:flex;align-items:center;gap:16px;border-bottom:3px solid #00a2e8;padding-bottom:16px}
header svg{flex:none}
h1{font-size:25px;line-height:1.25;margin:0;color:#002060}
header p{margin:2px 0 0;color:#52607a;font-size:14px}
h2{font-size:18px;color:#002060;margin:34px 0 10px;padding-bottom:5px;border-bottom:1px solid #d9e1ee}
h3{font-size:15px;margin:20px 0 6px;color:#16213a}
.big{display:flex;flex-wrap:wrap;gap:14px;margin:22px 0 6px}
.big div{flex:1 1 200px;background:#f0f7fd;border-left:4px solid #00a2e8;border-radius:8px;padding:12px 16px}
.big div.main{background:#002060;border-color:#eb8a1e;color:#fff}
.big small{display:block;font-size:13px;color:#52607a}
.big .main small{color:#c9d6ee}
.big b{font-size:25px;font-weight:650;white-space:nowrap}
.wrap{overflow-x:auto}
table{border-collapse:collapse;width:100%;margin:8px 0;font-size:14px}
th{text-align:left;font-weight:600;color:#52607a;border-bottom:1.5px solid #b9c6dc;padding:5px 10px 5px 0;
vertical-align:bottom}
td{border-bottom:1px solid #e6ebf4;padding:5px 10px 5px 0;vertical-align:top;font-variant-numeric:tabular-nums}
td.n,th.n{text-align:right;white-space:nowrap}
tr.off td{color:#8a94a8}
figure{margin:14px 0;text-align:center}
figure img{max-width:100%;height:auto}
.note{color:#52607a;font-size:13.5px;margin:6px 0}
.warn{background:#fff6e8;border-left:4px solid #eb8a1e;border-radius:6px;padding:9px 14px;margin:12px 0;font-size:14px}
.st{display:inline-block;width:1.4em;font-weight:700}
.ok{color:#1a7f4b}.part{color:#b26a00}.no{color:#c0392b}.na{color:#8a94a8}
pre{background:#f4f6fb;border:1px solid #dfe6f2;border-radius:8px;padding:12px 14px;font-size:12.5px;
overflow-x:auto;white-space:pre-wrap;overflow-wrap:anywhere}
footer{margin-top:34px;border-top:1px solid #d9e1ee;padding-top:12px;color:#52607a;font-size:13px}
@media (max-width:640px){main{margin:0;border-radius:0;padding:22px 18px}}
@media print{body{background:#fff;font-size:11pt}main{box-shadow:none;margin:0;max-width:none;padding:0}
h2{break-after:avoid}figure,tr,.big,.warn{break-inside:avoid}
.big div,.big div.main{print-color-adjust:exact;-webkit-print-color-adjust:exact}}
"""

#: the resonance line of the logo, simplified
LINE_PATH = ("M4 34 L16 33 L24 31 L29 25 L34 7 Q36 3 38 9 L44 47 Q47 58 51 52 Q55 47 59 52 Q63 58 67 51 "
             "L74 40 L84 36 L92 35")
_LOGO = (f'<svg width="66" height="44" viewBox="0 0 96 62" role="img" aria-label="EPRdating"><path d="{LINE_PATH}" '
         'fill="none" stroke="#00a2e8" stroke-width="4" stroke-linecap="round" stroke-linejoin="round"/></svg>')


def _e(x) -> str:
    return html.escape(str(x))


def _table(rows: Sequence[Sequence], head: Sequence[str] | None = None, num: Sequence[int] = (),
           off: Sequence[int] = ()) -> str:
    """HTML table; ``num`` are the right-aligned columns, ``off`` the rows in
    grey. A cell given as :class:`_Raw` is not escaped."""
    cls = lambda j: ' class="n"' if j in num else ""
    cell = lambda x: x if isinstance(x, _Raw) else _e(x)
    out = ["<div class='wrap'><table>"]
    if head:
        out.append("<tr>" + "".join(f"<th{cls(j)}>{cell(h)}</th>" for j, h in enumerate(head)) + "</tr>")
    for i, r in enumerate(rows):
        tag = '<tr class="off">' if i in off else "<tr>"
        out.append(tag + "".join(f"<td{cls(j)}>{cell(x)}</td>" for j, x in enumerate(r)) + "</tr>")
    return "".join(out) + "</table></div>"


class _Raw(str):
    """HTML that is already safe."""

    __slots__ = ()


def _figure(fig, alt: str, png: bool = False) -> str:
    import matplotlib.pyplot as plt

    buf = io.BytesIO()
    fig.tight_layout()
    with plt.rc_context({"svg.fonttype": "path"}):
        fig.savefig(buf, format="png" if png else "svg", dpi=160, facecolor="white")
    plt.close(fig)
    mime = "image/png" if png else "image/svg+xml"
    return (f'<figure><img alt="{_e(alt)}" src="data:{mime};base64,'
            f'{base64.b64encode(buf.getvalue()).decode()}"></figure>')


def _scale(unit: str) -> tuple[float, str]:
    """Factor and dose unit that go with an age unit: ages of clays are written
    in Ma and their doses in kGy."""
    return (1e-3, "kGy") if unit == "Ma" else (1.0, "Gy")


def _q(x: ValueLike | None, unit: str = "") -> str:
    """``value ± sigma unit`` of an input."""
    if x is None:
        return "—"
    v = as_value(x)
    return format_value(v.value, v.sigma) + (f" {unit}" if unit else "")


def _big(items: Sequence[tuple[str, str]]) -> str:
    """Headline figures; the first one is the main result."""
    return '<div class="big">' + "".join(
        f'<div{" class=main" if i == 0 else ""}><small>{_e(k)}</small><b>{_e(v)}</b></div>'
        for i, (k, v) in enumerate(items)) + "</div>"


# --------------------------------------------------------------- sections


def _uptake_name(m) -> str:
    p = getattr(m, "p", None)
    if p == -1:
        return tr("early (EU, p = −1)")
    if p == 0:
        return tr("linear (LU, p = 0)")
    if p is not None:
        return f"US, p = {p:.3g}"
    if isinstance(m, AUModel):
        return f"AU, n = {m.n:.3g} ka⁻¹"
    return tr("at once, {t} ka ago", t=f"{m.t_uptake:.4g}")


def _tissues(tooth: ToothSample) -> list[str]:
    return ["enamel", "dentine"] + (["cementum"] if as_value(tooth.cementum_U).value > 0 else [])


def _tooth_section(tooth: ToothSample, us: USESRSample | None) -> str:
    tis = _tissues(tooth)
    rows = [[tr("U (µg/g)"), *[_q(getattr(tooth, f"{t}_U")) for t in tis]]]
    if us is not None:
        data = [getattr(us, t) for t in tis]
        rows.append(["²³⁰Th/²³⁴U", *["—" if d is None else _q(d.th230_u234) for d in data]])
        rows.append(["²³⁴U/²³⁸U", *[_q(getattr(tooth, f"u234_u238_{t}")) if d is None else _q(d.u234_u238)
                                    for t, d in zip(tis, data, strict=True)]])
    else:
        rows.append(["²³⁴U/²³⁸U", *[_q(getattr(tooth, f"u234_u238_{t}")) for t in tis]])
    rows.append([tr("Water (per dry mass)"), *[_q(getattr(tooth, f"{t}_water")) for t in tis]])
    rows.append([tr("Radon loss"), *[_q(getattr(tooth, f"radon_loss_{t}")) for t in tis]])
    if us is None:
        rows.append([tr("Uptake"), *[_uptake_name(getattr(tooth, f"uptake_{t}")) for t in tis]])
    out = f"<h2>{_e(tr('Tooth'))}</h2>" + _table(rows, ["", *[tr(t.capitalize()) for t in tis]])
    b = tooth.beta
    if isinstance(b, ToothLayers):
        geo = [[tr("Enamel thickness"), _q(b.enamel_um, "µm")],
               [tr("Removed, outer side"), _q(b.strip_outer_um, "µm")],
               [tr("Removed, inner side"), _q(b.strip_inner_um, "µm")],
               [tr("Dentine thickness"), _q(b.dentine_um, "µm")]]
        if as_value(b.cementum_um).value > 0:
            geo.append([tr("Cementum thickness"), _q(b.cementum_um, "µm")])
        geo.append([tr("Densities (g/cm³)"), "; ".join(
            f"{tr(t.capitalize()).lower()} {_q(getattr(b, t + '_density'))}"
            for t in ("enamel", "dentine", "sediment"))])
        for k in ("radius_mm", "dentine_mineral", "sediment_calcite"):
            if getattr(b, k) is not None:
                geo.append([label_of(f"geo_{k}")[0], _q(getattr(b, k), label_of(f"geo_{k}")[1])])
    else:
        geo = [[label_of("beta_" + k)[0], _q(x)] for k, x in b.values().items()]
    return out + f"<h3>{_e(tr('Geometry'))}</h3>" + _table(geo)


def _history_rows(name: str, h: History, unit: str = "") -> list[list[str]]:
    dates = [_q((b, e)) for b, e in zip(h.breaks, h.break_errors, strict=True)]
    if h.gradual:
        when = [tr("today"), *(tr("{t} ka ago", t=d) for d in dates)]
        rows = [[f"{name}, {w}", _q(x, unit)] for w, x in zip(when, h.values, strict=True)]
        return [*rows, [name, tr("changes gradually between those dates")]] if h.breaks else rows
    if any(h.break_errors):
        when = [f"{a}–{b} ka" for a, b in zip(["0", *dates], dates)] + [f"> {dates[-1]} ka"]
        return [[f"{name}, {w}", _q(x, unit)] for w, x in zip(when, h.values, strict=True)]
    lims = [0.0, *h.breaks]
    out = []
    for i, x in enumerate(h.values):
        span = f"{lims[i]:g}–{lims[i + 1]:g} ka" if i + 1 < len(lims) else f"> {lims[i]:g} ka"
        out.append([f"{name}, {span}", _q(x, unit)])
    return out


def _sediment_section(sed: Sediment, gamma=None) -> str:
    act = sed.activities()
    U, Th, K, water = (_today(getattr(sed, k)) for k in ("U", "Th", "K", "water"))
    rows = [["U (²³⁸U)", _q(U, "µg/g"), _q(act["U238"], "Bq/kg")]]
    if sed.U_ra226 is not None:
        rows.append([tr("U from ²²⁶Ra"), _q(_today(sed.U_ra226), "µg/g"), _q(act["Ra226"], "Bq/kg")])
    rows += [["Th (²³²Th)", _q(Th, "µg/g"), _q(act["Th232"], "Bq/kg")],
             ["K (⁴⁰K)", _q(K, "%"), _q(act["K40"], "Bq/kg")]]
    out = f"<h2>{_e(tr('Sediment'))}</h2>" + _table(rows, ["", tr("Content (dry mass)"), tr("Activity (dry mass)")])
    wet = water.value
    names = {"U": ("U (²³⁸U)", "µg/g"), "U_ra226": (tr("U from ²²⁶Ra"), "µg/g"), "Th": ("Th (²³²Th)", "µg/g"),
             "K": ("K (⁴⁰K)", "%")}
    wrows = [r for k, (name, unit) in names.items() if isinstance(getattr(sed, k), History)
             for r in _history_rows(name, getattr(sed, k), unit)]
    wrows += _history_rows(tr("Water (per dry mass)"), sed.water) if isinstance(sed.water, History) else \
        [[tr("Water (per dry mass)"), _q(sed.water)]]
    out += _table(wrows)
    ura = None if sed.U_ra226 is None else _today(sed.U_ra226).value
    dry = matrix_dose_rates(U.value, Th.value, K.value, U_ra226=ura)
    out += f"<h3>{_e(tr('Infinite-matrix dose rates (Gy/ka)'))}</h3>"
    out += _table([[tr(k), f"{dry[k]:.3f}", f"{water_correction(dry[k], wet, k):.3f}"] for k in dry],
                  ["", tr("Dry"), tr("With {w} water", w=f"{100 * wet:.3g} %")], num=(1, 2))
    if gamma is not None:
        out += _gamma_part(gamma)
    return out


def _gamma_part(r) -> str:
    from . import plot

    unit = {"K": "%", "U": "µg/g", "Th": "µg/g"}
    rows = []
    for g in r.groups.values():
        for lr in g.lines:
            rows.append([f"{lr.line.emitter} {lr.line.energy:.1f} keV", g.element,
                         f"{format_value(lr.content, lr.content_sigma)} {unit[g.element]}"])
    out = (f"<h3>{_e(tr('Gamma spectrometry'))}</h3>"
           f"<p class=note>{_e(tr('Sample {name}, {m} g of dry mass, by comparison with reference materials.', name=r.sample, m=f'{r.mass_g:g}'))}</p>")
    fig = plot.plot_gamma_lines(r)[0].figure
    out += _figure(fig, tr("Content obtained from each gamma line"))
    out += _table(rows, [tr("Line"), "", tr("Content (dry mass)")])
    ratio = r.activity_ratio_ra226_u238
    if ratio is not None:
        out += f"<p class=note>²²⁶Ra/²³⁸U = {_e(_q(ratio))}</p>"
    return out


def _dose_section(drc: DoseResponseResult | None, aliquots: Sequence[Aliquot], De: Value | None,
                  unit: str = "Gy") -> str:
    from . import plot

    if drc is None and not aliquots:
        return ""
    out = f"<h2>{_e(tr('Equivalent dose'))}</h2>"
    if drc is not None:
        excluded = [(a.dose, a.intensity.value, a.intensity.sigma) for a in aliquots if not a.in_fit]
        ax = plot.plot_dose_response(drc, excluded=excluded or None, dose_unit=unit)
        out += _figure(ax.figure, tr("Dose-response curve"))
        rows = [[tr("Model"), drc.model], ["De", _q((drc.De, drc.De_sigma), unit)],
                [tr("Points in the fit"), str(drc.dose.size)],
                *_weights(drc), ["R²", f"{drc.r2:.4f}"]]
        rows += [[k, _q((x, drc.errors[k]))] for k, x in drc.params.items() if k != "De"]
        out += _table(rows)
        if De is not None:
            k = 1e-3 if unit == "kGy" else 1.0
            if not math.isclose(k * De.value, drc.De, rel_tol=2e-3):
                used = tr("The age uses De = {a}, not the value of this fit.", a=_q((k * De.value, k * De.sigma), unit))
                out += f"<p class=warn>{_e(used)}</p>"
    if aliquots:
        out += _aliquot_table(aliquots, unit)
    return out


def _weights(drc: DoseResponseResult) -> list[list[str]]:
    """Weights of the fit and how far the points are from the curve."""
    if drc.sigma is None:
        return [[tr("Weights"), tr("equal")]]
    if all(math.isclose(s, abs(x), rel_tol=1e-6) for s, x in zip(drc.sigma, drc.intensity, strict=True)):
        return [[tr("Weights"), tr("1/I² (same relative error)")],
                [tr("Relative scatter about the curve"), f"{100 * math.sqrt(drc.chi2_red):.2g} %"]]
    return [[tr("Weights"), tr("measured errors")], ["χ²ν", f"{drc.chi2_red:.3g}"]]


def _each(spectra, name: str) -> str:
    """The different values of a parameter among the spectra of an aliquot."""
    values = [getattr(q, name) for q in spectra]
    return ", ".join(dict.fromkeys("—" if x is None else f"{x:.6g}" for x in values)) or "—"


def _aliquot_table(aliquots: Sequence[Aliquot], unit: str = "Gy") -> str:
    peak = max((abs(a.intensity.value) for a in aliquots), default=1.0) or 1.0
    k = 3 * math.floor(math.log10(peak) / 3)
    f = 10.0 ** -k
    rows, off = [], []
    for i, a in enumerate(aliquots):
        x, s = a.intensity, list(a.spectra)
        rows.append([a.name or f"{a.dose:g} {unit}", f"{a.dose:g}", format_value(x.value * f, x.sigma * f),
                     "—" if x.p_noise is None else f"{x.p_noise:.3f}",
                     "—" if not a.mass_mg else f"{a.mass_mg:g}",
                     _each(s, "freq_GHz"), _each(s, "power_mW"),
                     " + ".join(str(q.n_scans) for q in s) or "—",
                     (tr("yes") if a.in_fit else tr("no")) + (f" ({a.note})" if a.note else "")])
        if not a.in_fit:
            off.append(i)
    head = [tr("Aliquot"), tr("Dose ({unit})", unit=unit), tr("Intensity") + (f" (×10{str(k).translate(_SUPER)})" if k else ""), "p_noise",
            tr("Mass (mg)"), "GHz", "mW", tr("Scans"), tr("In the fit")]
    x = aliquots[0].intensity
    lo, hi = x.window_mT
    text = tr("Intensity: {method}; window {lo}–{hi} mT ({w} mT).", method=tr(METHOD_NAMES.get(x.method, x.method)),
              lo=f"{lo:.2f}", hi=f"{hi:.2f}", w=f"{hi - lo:.3g}")
    return (f"<h3>{_e(tr('Intensities'))}</h3><p class=note>{_e(text)}</p>"
            + _table(rows, head, num=(1, 2, 3, 4, 5, 6, 7), off=off))


_SUPER = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
METHOD_NAMES = {
    "template": "least-squares fit of the average signal shape",
    "peak_to_peak": "peak to peak",
    "t1_b2": "T1-B2 amplitude",
    "double_integral": "double integral",
}


def _component_section(detail) -> str:
    """Dose rates by component, from an :class:`~eprdating.age.AgeResult`."""
    from . import plot

    T = detail.age
    s, gy = _scale(detail.unit)
    rows = [[tr(k), f"{dose / T:.4f}", f"{s * dose:.2f}", f"{100 * dose / detail.De:.1f} %"]
            for k, dose in detail.accumulated.items() if dose]
    rows.append([_Raw(f"<b>{_e(tr('total'))}</b>"), f"{detail.mean_dose_rate:.4f}", f"{s * detail.De:.2f}", "100 %"])
    out = f"<h2>{_e(tr('Dose rates'))}</h2>"
    out += _figure(plot.plot_dose_rate(detail).figure, tr("Mean dose rate of each component"))
    return out + _table(rows, ["", tr("Mean (Gy/ka)"), tr("Dose ({unit})", unit=gy), tr("Share")], num=(1, 2, 3))


def _clay_section(c: ClaySample) -> str:
    v = c._nominal()
    rows = [[tr("Clay fraction"), _q(v.get("clay_fraction", 1 - v["clay_quartz"]) if c.clay is None else c.clay)],
            [tr("Quartz fraction"), _q(c.quartz)]]
    if v["clay_quartz"] > 0:
        rows.append([tr("Quartz grain radius"), _q(c.quartz_radius_um, "µm")])
        rows.append([tr("Alpha dose of the clay over that of the rock"), f"{c.alpha_concentration():.3f}"])
    rows += [[tr("U giving alphas to the clay"), _q(c.U_in_clay)], [tr("Th giving alphas to the clay"), _q(c.Th_in_clay)],
             [tr("²²²Rn activity ratio"), _q(c.radon)], [tr("²²⁰Rn activity ratio"), _q(c.thoron)]]
    return f"<h2>{_e(tr('Clay'))}</h2>" + _table(rows)


def _clay_conventions(c: ClaySample, mc) -> str:
    rows = [[tr("Conversion factors"), conversion_factors(c.factors).reference],
            [tr("Alpha dose"), tr("whole, the crystals being thinner than the alpha range; quartz grains take it only "
                                  "in their outer {r} µm", r=f"{c.alpha_range_um:g}")],
            [tr("Alpha efficiency k"), _q(c.k_alpha)],
            [tr("Decay of the parents"), tr("taken into account") if c.decay else tr("not taken into account")],
            [tr("Uranium and thorium"), tr("contents that follow the history given, daughters in equilibrium except radon")
             if any(isinstance(getattr(c.sediment, k), History) for k in ("U", "Th")) else
             tr("contents constant in time, daughters in equilibrium except radon")],
            *([[tr("Uranium uptake"), _uptake_name(c.uptake)]] if c.uptake is not None else []),
            [tr("Water"), tr("mass of water / mass of dry material")]]
    if mc is not None:
        rows.append([tr("Uncertainty"), tr("Monte Carlo with {n} draws; every ± is one standard deviation",
                                           n=mc.samples.size + getattr(mc, "n_failed", 0))])
    return f"<h2>{_e(tr('Conventions of the calculation'))}</h2>" + _table(rows)


def _environment_section(tooth: ToothSample | ClaySample) -> str:
    rows = []
    if tooth.gamma is None:
        rows.append([tr("Gamma dose rate"), tr("from the sediment, infinite matrix")])
    elif isinstance(tooth.gamma, History):
        rows += _history_rows(tr("Gamma dose rate"), tooth.gamma, "Gy/ka")
    else:
        rows.append([tr("Gamma dose rate"), tr("{x}, given", x=_q(tooth.gamma, "Gy/ka"))])
    if isinstance(tooth.cosmic, History):
        rows += _history_rows(tr("Cosmic dose rate"), tooth.cosmic, "Gy/ka")
    else:
        rows.append([tr("Cosmic dose rate"), _q(tooth.cosmic, "Gy/ka")])
    return f"<h3>{_e(tr('Gamma and cosmic'))}</h3>" + _table(rows)


def _conventions(tooth: ToothSample, us: USESRSample | None, model: str, mc) -> str:
    cf = conversion_factors(tooth.factors)
    rows = [[tr("Conversion factors"), cf.reference]]
    if us is not None:
        rows.append([tr("Uranium uptake"), {
            "US": tr("US-ESR: p of each tissue solved together with the age from its U-series ratios"),
            "AU": tr("AU-ESR: the uptake rate of each tissue changes linearly with time and can become a loss; n is "
                     "solved together with the age from its U-series ratios"),
            "US-AU": tr("US-ESR, and AU-ESR in the tissues that lost uranium: p or n of each tissue solved together "
                        "with the age from its U-series ratios"),
            "CSUS": tr("CSUS-ESR: uranium taken up at the closed-system U-series age of each tissue"),
        }[model.upper()]])
    rows.append([tr("Daughters of uranium"), tr("grow in after the uptake") if tooth.ingrowth
                 else tr("taken in secular equilibrium")])
    rows.append(["²³⁴U/²³⁸U", tr("activity ratio measured today") if tooth.u234_u238_is == "present" or us is not None
                 else tr("activity ratio of the uranium taken up")])
    rows.append([tr("Radon loss"), tr("fraction of ²²²Rn escaping the tissue; it removes the dose of its daughters")])
    if isinstance(tooth.beta, BetaGeometry):
        rows.append([tr("Beta attenuation"), tr("fixed factors, given")])
    else:
        how = tr("one factor per segment of the uranium chain") if tooth.beta_by_segment else \
            tr("one factor for the whole uranium chain")
        if tooth.beta.radius_mm is not None:
            how += ", " + tr("corrected for the curvature of the enamel")
        rows.append([tr("Beta attenuation"), tr("curves simulated with Geant4, plane layers, {how}", how=how)
                     if tooth.beta.transport == "geant4" else tr("one-group theory in plane layers, {how}", how=how)])
    how = tr("constant") if tooth.alpha_efficiency == "constant" else \
        tr("follows the alpha energy, value at {e} MeV", e=f"{tooth.alpha_eref:g}")
    rows.append([tr("Alpha efficiency k"), f"{_q(tooth.k_alpha)}, {how}"])
    rows.append([tr("Alphas crossing the enamel surfaces"), tr("included") if tooth.alpha_escape
                 else tr("not included")])
    rows.append([tr("Water"), tr("mass of water / mass of dry material")])
    if mc is not None:
        n = mc.n if isinstance(mc, USESRMC) else mc.samples.size + getattr(mc, "n_failed", 0)
        rows.append([tr("Uncertainty"), tr("Monte Carlo with {n} draws; every ± is one standard deviation", n=n)])
    return f"<h2>{_e(tr('Conventions of the calculation'))}</h2>" + _table(rows)


def halving_text(b: ErrorBudget) -> str:
    """What halving the largest uncertainty would give."""
    top, k = b.rows[0], b.scale
    return tr("Halving the uncertainty of {name} would take the age error from {a} to {b} {unit}.", name=top.label,
              a=f"{k * b.sigma:.2g}", b=f"{k * b.if_halved(top.key):.2g}", unit=b.unit)


def _budget_section(b: ErrorBudget) -> str:
    from . import plot

    out = f"<h2>{_e(tr('Where the uncertainty comes from'))}</h2>"
    k, u = b.scale, b.unit
    if b.rows:
        out += _figure(plot.plot_error_budget(b).figure, tr("Age error from each input"))
        out += _table([[r.label, _q((r.value, r.sigma), r.unit), f"{k * r.effect:+.3g}", f"{100 * r.share:.1f} %"]
                       for r in b.rows if r.share >= 5e-4],
                      [tr("Input"), tr("Value"), tr("Age change for +1σ ({unit})", unit=u), tr("Share of the variance")], num=(2, 3))
        out += "<p class=note>" + _e(halving_text(b)) + "</p>"
    if b.without_sigma:
        out += "<p class=warn>" + _e(tr("Given without uncertainty, so not in the age error: {names}.",
                                        names=", ".join(label_of(k)[0] for k in b.without_sigma))) + "</p>"
    if b.uptake_range:
        out += "<p class=note>" + _e(b.uptake_note()) + "</p>"
    return out


# -------------------------------------------------------------- checklist


def checklist(sample: ToothSample | USESRSample | ClaySample | None = None, *, De: ValueLike | None = None,
              aliquots: Sequence[Aliquot] = ()) -> list[tuple[str, str]]:
    """Data a publication should give for its age to be recomputed, and
    whether the calculation holds them: ``(item, status)`` with the status
    "given", "no sigma" (given without uncertainty), "missing" or "does not
    apply"."""
    us = sample if isinstance(sample, USESRSample) else None
    clay = sample if isinstance(sample, ClaySample) else None
    tooth = us.tooth if us is not None else sample

    def state(*xs) -> str:
        if any(x is None for x in xs):
            return "missing"
        parts = [q for x in xs for q in (x.values if isinstance(x, History) else [as_value(x)])]
        return "no sigma" if any(q.sigma == 0 and q.value != 0 for q in map(as_value, parts)) else "given"

    out = [(tr("Equivalent dose De"), state(De if De is not None else getattr(tooth, "De", None)))]
    if clay is not None:
        s = clay.sediment
        out += [(tr("U, Th and K of the rock"), state(s.U, s.Th, s.K)), (tr("Water, per dry mass"), state(s.water)),
                (tr("Quartz: fraction and grain radius"), state(clay.quartz, clay.quartz_radius_um)),
                (tr("Uranium and thorium inside coarse minerals"), "given"), (tr("Radon in equilibrium or not"), "given"),
                (tr("Program, version and conversion factors"), "given")]
    elif tooth is not None:
        tis = [t for t in _tissues(tooth) if as_value(getattr(tooth, f"{t}_U")).value > 0]
        out.append((tr("Uranium of each tissue"), state(*[getattr(tooth, f"{t}_U") for t in tis]) if tis else "given"))
        if us is not None:
            data = [getattr(us, t) for t in tis]
            out.append((tr("²³⁴U/²³⁸U and ²³⁰Th/²³⁴U of each tissue"),
                        "missing" if any(d is None for d in data) else
                        state(*[x for d in data for x in (d.th230_u234, d.u234_u238)])))
        if isinstance(tooth.beta, ToothLayers):
            b = tooth.beta
            out.append((tr("Initial enamel thickness"), state(b.enamel_um)))
            out.append((tr("Thickness removed from each side"), state(b.strip_outer_um, b.strip_inner_um)))
            out.append((tr("Geometry of the layers"), "given"))
        else:
            out.append((tr("Initial enamel thickness"), "missing"))
            out.append((tr("Thickness removed from each side"), "missing"))
        s = tooth.sediment
        out.append((tr("Sediment U, Th and K"), state(s.U, s.Th, s.K)))
        out.append((tr("Sediment water, per dry mass"), state(s.water)))
        out.append((tr("Gamma and cosmic dose rates, separately"),
                    state(tooth.cosmic) if tooth.gamma is None else state(tooth.gamma, tooth.cosmic)))
        out.append((tr("Radon loss"), "given"))
        out.append((tr("Program, version and conversion factors"), "given"))
    if aliquots:
        s = [q for a in aliquots for q in a.spectra]
        out.append((tr("Mass of each aliquot"), "given" if all(a.mass_mg for a in aliquots) else "missing"))
        has = lambda get: "given" if s and all(get(q) for q in s) else "missing"
        out.append((tr("Microwave frequency and power of each spectrum"), has(lambda q: q.freq_GHz and q.power_mW)))
        out.append((tr("Scans of each spectrum"), has(lambda q: q.n_scans)))
        out.append((tr("Intensity window and method"), "given"))
    else:
        out.append((tr("Mass, frequency, power, scans and intensity window of the EPR measurement"), "missing"))
    return out


def _checklist_section(items) -> str:
    mark = {"given": ("ok", "✓", tr("given")), "no sigma": ("part", "◐", tr("given without uncertainty")),
            "missing": ("no", "✗", tr("not in this report")), "does not apply": ("na", "–", tr("does not apply"))}
    rows = []
    for name, status in items:
        cls, sign, text = mark[status]
        rows.append([name, _Raw(f'<span class="{cls}"><span class="st">{sign}</span>{_e(text)}</span>')])
    return (f"<h2>{_e(tr('Data needed to recompute the age'))}</h2><p class=note>"
            + _e(tr("What a publication should give for its age to be reproducible.")) + "</p>" + _table(rows))


# ------------------------------------------------------------------ report


def render_report(sample: ToothSample | USESRSample | ClaySample | Sediment | None = None, *, De: ValueLike | None = None,
                  dose_rate: ValueLike | Mapping | None = None, time: ValueLike | None = None,
                  dose_response: DoseResponseResult | None = None, aliquots: Sequence[Aliquot] = (), gamma=None,
                  mc: AgeMC | DoseMC | USESRMC | None = None, budget: ErrorBudget | bool = True, model: str = "US",
                  n: int = 2000, seed: int = 1, name: str = "", site: str = "", laboratory: str = "", author: str = "",
                  notes: str = "", dose_unit: str | None = None, lang: str | None = None) -> str:
    """The report as an HTML string; see :func:`write_report`."""
    with language(lang), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return _render(sample, De, dose_rate, time, dose_response, list(aliquots), gamma, mc, budget, model, n, seed,
                       {"name": name, "site": site, "laboratory": laboratory, "author": author}, notes, dose_unit)


def write_report(path: str | Path, sample=None, **kw) -> Path:
    """Write the report of a calculation as one HTML file.

    sample : a :class:`~eprdating.ToothSample`, a
        :class:`~eprdating.USESRSample`, a :class:`~eprdating.ClaySample` or a
        :class:`~eprdating.Sediment`.
        With a tooth that has no ``De``, give ``time``: the report is then of
        the dose rate.
    De, dose_rate : instead of a sample, a De and a total dose rate (or its
        parts by name) obtained elsewhere (:func:`~eprdating.age_from_dose_rate`).
    time : burial time (ka) for the dose rates of a tooth without De.
    dose_response : the fit that gave De (:func:`~eprdating.fit_dose_response`).
    aliquots : :class:`Aliquot` list with the intensity and spectra of each
        point, for the table of EPR measurements.
    gamma : the :class:`~eprdating.gamma.GammaResult` of the sediment.
    mc : a Monte Carlo result already computed; otherwise ``n`` draws are made
        (``n=0``: no Monte Carlo) with ``seed``.
    budget : an :class:`~eprdating.ErrorBudget`, or ``True`` / ``False`` to
        compute it or leave it out.
    model : "US", "AU", "US-AU" or "CSUS", for a :class:`~eprdating.USESRSample`.
    name, site, laboratory, author, notes : free text for the heading.
    dose_unit : unit of the added doses of ``dose_response`` and ``aliquots``:
        "Gy", or "kGy", the default for clays.
    lang : "en" or "es"; by default the current language
        (:func:`~eprdating.set_language`).
    """
    path = Path(path)
    path.write_text(render_report(sample, **kw), encoding="utf-8")
    return path


def _render(sample, De, dose_rate, time, drc, aliquots, gamma, mc, budget, model, n, seed, who, notes,
            dose_unit) -> str:
    from . import __version__

    us = sample if isinstance(sample, USESRSample) else None
    clay = isinstance(sample, ClaySample)
    dose_unit = dose_unit or ("kGy" if clay else "Gy")
    # a clay takes the way of a tooth, except in the sections of its own
    tooth = us.tooth if us is not None else sample if isinstance(sample, (ToothSample, ClaySample)) else None
    sed = sample if isinstance(sample, Sediment) else tooth.sediment if tooth is not None else None
    if sed is None and gamma is not None:
        sed = gamma.sediment()
    if tooth is not None and tooth.De is not None:
        De = as_value(tooth.De)
    elif De is not None:
        De = as_value(De)
    elif drc is not None and dose_rate is not None:
        g = 1e3 if dose_unit == "kGy" else 1.0
        De = Value(g * drc.De, g * drc.De_sigma)
    if all(x is None for x in (tooth, sed, drc)) and dose_rate is None and not aliquots:
        raise ValueError("nothing to report: give a sample, a dose response, a sediment, or De and dose_rate")

    big, body, warn = [], [], ""
    detail = result = None
    if tooth is not None and tooth.De is None:  # dose rates only
        if time is None:
            raise ValueError("the tooth has no De: give time (ka) for a report of its dose rate")
        t = as_value(time)
        mc = mc or (tooth.dose_mc(t, n=n, seed=seed) if n else None)
        detail = mc.nominal if mc is not None else tooth.dose_at(t.value)
        k, gy = _scale(detail.unit)
        rate_s = 0.0 if mc is None or t.sigma else mc.std / t.value
        big += [(tr("Mean dose rate"), f"{format_value(detail.mean_dose_rate, rate_s)} Gy/ka"),
                (tr("Burial time"), _q((k * t.value, k * t.sigma), detail.unit)),
                (tr("Accumulated dose"), f"{format_value(k * detail.De, 0.0 if mc is None else k * mc.std)} {gy}")]
        budget = None
    elif tooth is not None:
        if us is not None:
            mc = mc or (us.age_mc(n=n, seed=seed, model=model) if n else None)
            result = mc.nominal if mc is not None else us.age(model)
            detail = result.detail
        else:
            mc = mc or (tooth.age_mc(n=n, seed=seed) if n else None)
            detail = mc.nominal if mc is not None else tooth.age()
        if detail is None:
            big.append((tr("Age"), tr("no solution")))
            warn = result.reason()
        else:
            k, _ = _scale(detail.unit)
            big.append((tr("Age"), f"{format_value(k * detail.age, 0.0 if mc is None else k * mc.std)} {detail.unit}"))
        k, gy = _scale("Ma" if clay else "ka")
        big.append((tr("Equivalent dose"), _q((k * De.value, k * De.sigma), gy)))
        if detail is not None:
            big.append((tr("Mean dose rate"), f"{detail.mean_dose_rate:.3g} Gy/ka"))
        if budget is True:
            budget = error_budget(sample, model=model) if detail is not None else None
    elif dose_rate is not None:
        if De is None:
            raise ValueError("give De (or dose_response) together with dose_rate")
        mc = mc or age_from_dose_rate(De, dose_rate, n=max(n, 1000), seed=seed)
        detail = mc.nominal
        parts = dose_rate if isinstance(dose_rate, Mapping) else {"total": dose_rate}
        tot = Value(sum(as_value(x).value for x in parts.values()),
                    math.sqrt(sum(as_value(x).sigma ** 2 for x in parts.values())))
        big += [(tr("Age"), f"{format_value(detail.age, mc.std)} ka"), (tr("Equivalent dose"), _q(De, "Gy")),
                (tr("Total dose rate"), _q(tot, "Gy/ka"))]
        budget = None
    else:
        budget = None
        if drc is not None:
            big += [(tr("Equivalent dose"), _q((drc.De, drc.De_sigma), dose_unit)),
                    (tr("Dose-response model"), drc.model), (tr("Points in the fit"), str(drc.dose.size))]
        if sed is not None:
            big += [("U", _q(_today(sed.U), "µg/g")), ("Th", _q(_today(sed.Th), "µg/g")), ("K", _q(_today(sed.K), "%"))]

    if isinstance(mc, (AgeMC, USESRMC)):
        body.append(_age_section(mc))
    body.append(_dose_section(drc, aliquots, De, dose_unit))
    if clay:
        body.append(_clay_section(sample))
    elif tooth is not None:
        body.append(_tooth_section(tooth, us))
    if sed is not None:
        body.append(_sediment_section(sed, gamma))
    if tooth is not None:
        body.append(_environment_section(tooth))
    if detail is not None:
        body.append(_component_section(detail))
    if dose_rate is not None and tooth is None:
        body.append("<p class=note>" + _e(tr("The dose rate was obtained elsewhere and is taken as constant in time."))
                    + "</p>")
    if isinstance(budget, ErrorBudget):
        body.append(_budget_section(budget))
    if clay:
        body.append(_clay_conventions(sample, mc))
    elif tooth is not None:
        body.append(_conventions(tooth, us, model, mc))
    age_like = tooth is not None and tooth.De is not None
    if age_like:
        body.append(_checklist_section(checklist(sample, De=De, aliquots=aliquots)))
    if notes.strip():
        body.append(f"<h2>{_e(tr('Notes'))}</h2><p>{_e(notes.strip()).replace(chr(10), '<br>')}</p>")

    target = sample if sample is not None else sed
    record = to_record(target) if target is not None else {"record": 1, "eprdating": __version__}
    if isinstance(target, USESRSample):
        record["model"] = model.upper()
    if drc is not None:
        gy = 1e3 if dose_unit == "kGy" else 1.0
        record["dose_response"] = {"model": drc.model, "dose_Gy": [gy * float(x) for x in drc.dose],
                                   "intensity": [float(x) for x in drc.intensity],
                                   "sigma": None if drc.sigma is None else [float(x) for x in drc.sigma]}
    if target is not None:
        one = "sample.age()" if age_like else "sample.dose_at({t:g})"
        call = {"ToothSample": one, "ClaySample": one, "USESRSample": f'sample.age("{model}")',
                "Sediment": "sample"}[type(target).__name__]
        if time is not None:
            call = call.format(t=as_value(time).value)
        body.append(f"<h2>{_e(tr('To repeat the calculation'))}</h2><p class=note>"
                    + _e(tr("This file holds every input. With the package installed (pip install eprdating):"))
                    + f"</p><pre>from eprdating import load_record\n\nsample = load_record(\"report.html\")\n{_e(call)}</pre>")
    return _page(big, body, warn, record, who, __version__)


def render_batch_report(batch, *, joint: Mapping | bool = True, name: str = "", site: str = "", laboratory: str = "",
                        author: str = "", notes: str = "", lang: str | None = None) -> str:
    """The report of a table as an HTML string; see :func:`write_batch_report`."""
    from . import __version__, plot

    with language(lang), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if joint is True:
            joint = batch.joint()
        rows, off = [], []
        for i, r in enumerate(batch):
            if not r.ok:
                rows.append([r.name, r.level, r.problem, "", "", ""])
                off.append(i)
                continue
            k, gy = _scale(r.unit)
            rows.append([r.name, r.level, f"{format_value(k * r.age, k * r.sigma)} {r.unit}",
                         _q((k * r.De.value, k * r.De.sigma), gy), f"{r.dose_rate:.3g}",
                         f"{r.main_source} ({100 * r.main_share:.0f} %)" if r.main_source else "—"])
        big = [(tr("Samples dated"), f"{len(batch.dated)} / {len(batch)}")]
        body = [f"<h2>{_e(tr('Ages'))}</h2>"]
        if batch.dated:
            for unit in ("ka", "Ma"):  # enamel and clays do not share an axis
                some = [r for r in batch.dated if r.unit == unit]
                if some:
                    body.append(_figure(plot.plot_ages(some, unit=unit).figure, tr("Ages")))
        body.append(_table(rows, [tr("Sample"), tr("Level"), tr("Age"), "De", tr("Mean (Gy/ka)"),
                                  tr("Main source of error")], num=(4,), off=off))
        body.append("<p class=note>" + _e(tr("Errors of the first order, from the error budget of each sample.")
                                          if batch.method == "budget" else tr("Monte Carlo errors.")) + "</p>")
        for level, j in (joint or {}).items():
            big.append((tr("Joint age, {level}", level=level), _joint_value(j)))
            body.append(f"<h2>{_e(tr('Joint age, {level}', level=level))}</h2>" + _joint_section(j))
        if notes.strip():
            body.append(f"<h2>{_e(tr('Notes'))}</h2><p>{_e(notes.strip()).replace(chr(10), '<br>')}</p>")
        samples = {r.name: to_record(r.sample)["sample"] for r in batch.dated if not isinstance(r.sample, tuple)}
        who = {"name": name or tr("Ages of several samples"), "site": site, "laboratory": laboratory, "author": author}
        return _page(big, body, "", {"record": 1, "eprdating": __version__, "samples": samples}, who, __version__)


def write_batch_report(path: str | Path, batch, **kw) -> Path:
    """Report of a table of samples (:func:`~eprdating.run_batch`) as one HTML
    file: ages, what their errors come from, the joint age of every level
    (``joint=False`` leaves it out; a ``{level: JointAge}`` mapping uses those
    given) and the inputs of all the samples, which
    :func:`~eprdating.record.load_records` reads back."""
    path = Path(path)
    path.write_text(render_batch_report(batch, **kw), encoding="utf-8")
    return path


def _joint_value(j) -> str:
    k, _ = _scale(j.unit)
    return f"{format_value(k * j.age, k * j.sigma)} {j.unit}"


def joint_texts(j) -> tuple[list[list[str]], str]:
    """Table of a joint age and, when the ages do not agree, a warning."""
    k, _ = _scale(j.unit)
    rows = [[tr("Joint age"), _joint_value(j)],
            [tr("Error from each sample's own inputs"), f"±{k * j.sigma_own:.2g} {j.unit}"],
            [tr("Error from the shared inputs"), f"±{k * j.sigma_common:.2g} {j.unit}"],
            [tr("Shared inputs"), ", ".join(label_of(x)[0] for x in j.common) or "—"],
            ["χ²", tr("{chi2}, {dof} d.o.f., p = {p}", chi2=f"{j.chi2:.3g}", dof=j.dof,
                      p=f"{j.p_value:.2g}")]]
    warn = "" if j.consistent else tr(
        "The ages scatter more than their own errors explain. An extra scatter of {x} {unit} was added to each one; check "
        "that the samples are of the same age.", x=f"{k * j.extra_scatter:.2g}", unit=j.unit)
    return rows, warn


def _joint_section(j) -> str:
    from . import plot

    rows, warn = joint_texts(j)
    k, _ = _scale(j.unit)
    each = [[n, f"{format_value(k * a, k * s)} {j.unit}", f"{100 * w:.0f} %", f"{d:+.1f} σ"] for n, a, s, w, d in
            zip(j.names, j.ages, j.total, j.weights, j.departures(), strict=True)]
    return (_figure(plot.plot_ages(j).figure, tr("Joint age")) + _table(rows)
            + (f"<p class=warn>{_e(warn)}</p>" if warn else "")
            + _table(each, [tr("Sample"), tr("Age"), tr("Weight"), tr("Distance from the others")], num=(2, 3)))


def _age_section(mc) -> str:
    from . import plot

    if isinstance(mc, USESRMC):
        if not mc.ages.size:
            return f"<p class=warn>{_e(mc.summary())}</p>"
        x, failed = mc.ages, mc.n_failed
    else:
        x, failed = mc.samples, mc.n_failed
    import numpy as np

    u = getattr(mc.nominal, "unit", "ka")
    x = x * _scale(u)[0]
    q = np.quantile(x, [0.025, 0.16, 0.5, 0.84, 0.975])
    rows = [[tr("Mean ± standard deviation"), f"{format_value(float(np.mean(x)), float(np.std(x, ddof=1)))} {u}"],
            [tr("Median"), f"{q[2]:.4g} {u}"], ["68 %", f"{q[1]:.4g}–{q[3]:.4g} {u}"],
            ["95 %", f"{q[0]:.4g}–{q[4]:.4g} {u}"]]
    if failed:
        rows.append([tr("Draws without solution"), f"{failed} / {failed + x.size}"])
    if isinstance(mc, USESRMC) and mc.nominal.status == "ok":
        r = mc.nominal
        if r.model == "CSUS":
            rows += [[tr("U-series age, {tissue}", tissue=tr(k)), f"{a:.4g} ka"] for k, a in (r.uptake_ka or {}).items()]
        else:
            rows += [[f"p, {tr(t)}", f"{p:.3g}"] for t, p in
                     (("enamel", r.p_enamel), ("dentine", r.p_dentine), ("cementum", r.p_cementum)) if p is not None]
        rows += [[f"n, {tr(t)}", f"{n:.3g} ka⁻¹"] for t, n in (r.n_au or {}).items()]
        if not r.n_au:
            rows.append([tr("Lower bound from the U-series"), f"{r.min_age:.4g} ka"])
    out = f"<h2>{_e(tr('Age'))}</h2>" + _figure(plot.plot_age_distribution(mc).figure,
                                                tr("Distribution of the Monte Carlo ages")) + _table(rows)
    if isinstance(mc, USESRMC) and mc.marginal:
        out += "<p class=warn>" + _e(tr("Only {f} of the draws have a solution: the age is conditional on them.",
                                        f=f"{mc.solved_fraction:.0%}")) + "</p>"
    return out


def _page(big, body, warn, record, who, version) -> str:
    title = who["name"] or tr("ESR dating report")
    sub = " · ".join(x for x in (who["site"], who["laboratory"], who["author"],
                                 datetime.datetime.now().astimezone().date().isoformat()) if x)
    data = json.dumps(record, ensure_ascii=False).replace("<", "\\u003c")  # cannot close the script tag
    return (f'<!DOCTYPE html>\n<html lang="{get_language()}"><head><meta charset="utf-8">'
            '<meta name="viewport" content="width=device-width,initial-scale=1">'
            f"<title>{_e(title)}</title><style>{_CSS}</style></head><body><main>"
            f"<header>{_LOGO}<div><h1>{_e(title)}</h1><p>{_e(sub)}</p></div></header>"
            + _big(big) + (f"<p class=warn>{_e(warn)}</p>" if warn else "") + "\n".join(b for b in body if b)
            + "<footer>" + _e(tr("Written with EPRdating {v}", v=version))
            + ' · <a href="https://github.com/MiguelGamezL/EPRdating">github.com/MiguelGamezL/EPRdating</a></footer>'
            f'</main><script type="application/json" id="eprdating-record">{data}</script></body></html>\n')


__all__ = ["Aliquot", "checklist", "render_batch_report", "render_report", "write_batch_report", "write_report"]
