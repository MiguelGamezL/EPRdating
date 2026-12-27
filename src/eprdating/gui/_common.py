"""Pieces shared by the panels: language, theme, fields, files, results."""

from __future__ import annotations

import base64
import functools
import html
import math
import tempfile
import warnings
from collections.abc import Callable, Iterable, Sequence
from pathlib import Path

import ipywidgets as w

from .._types import as_value
from ..history import History
from ..i18n import get_language, language, tr
from ..report import LINE_PATH, Aliquot  # noqa: F401 - Aliquot is used by the panels

# ------------------------------------------------------------------ theme

CSS = """
.epd{--navy:#002060;--cyan:#00a2e8;--orange:#eb8a1e;--ink:#16213a;--soft:#52607a;--line:#d5dfee;
--jp-widgets-color:#16213a;--jp-widgets-label-color:#16213a;--jp-widgets-readout-color:#16213a;
--jp-widgets-input-color:#16213a;--jp-widgets-input-background-color:#fff;--jp-widgets-input-border-color:#b9c6dc;
--jp-widgets-input-focus-border-color:#00a2e8;--jp-widgets-inline-height:34px;--jp-ui-font-color1:#16213a;
--jp-content-font-color1:#16213a;
color-scheme:light;background:#eef3fa;color:var(--ink);border-radius:16px;padding:18px 20px 22px!important;
max-width:1120px;font:14px/1.5 system-ui,-apple-system,"Segoe UI",Roboto,Arial,sans-serif;box-sizing:border-box}
.epd *{box-sizing:border-box}
.epd .widget-box,.epd .jupyter-widget-box{overflow:visible}
.epd .widget-html-content,.epd .widget-html{line-height:1.5;font-size:14px;color:var(--ink);height:auto}
.epd a{color:#0072a8}
.epd-logo{display:flex;align-items:center;gap:12px}
.epd-logo b{font-size:21px;color:var(--navy);letter-spacing:-.01em;line-height:1.1;display:block}
.epd-logo small{color:var(--soft);font-size:12.5px}
.epd-head .widget-toggle-buttons{margin:0}
.epd-head{align-items:center!important;justify-content:space-between;flex-wrap:wrap!important;gap:8px;
border-bottom:3px solid var(--cyan);padding-bottom:12px!important;margin-bottom:16px!important}
.epd h2{font-size:23px;margin:10px 0 2px;color:var(--navy);line-height:1.25}
.epd .epd-lead{color:var(--soft);margin:0 0 12px}
.epd-goals{display:grid!important;grid-template-columns:repeat(4,1fr);gap:14px;width:100%}
@media (max-width:980px){.epd-goals{grid-template-columns:repeat(2,1fr)}}
@media (max-width:560px){.epd-goals{grid-template-columns:1fr}}
.epd-pick{position:relative;background:#fff;border:1.5px solid var(--line);border-radius:14px;padding:18px!important;
transition:border-color .15s,box-shadow .15s}
.epd-pick svg{display:block;margin-bottom:10px}
.epd-pick b{display:block;font-size:16.5px;color:var(--navy);margin-bottom:3px;line-height:1.3}
.epd-pick span{color:var(--soft)}
.epd-pick .jupyter-button{position:absolute;inset:0;width:100%!important;height:100%!important;margin:0;opacity:0;
cursor:pointer}
.epd-pick:hover,.epd-pick:focus-within{border-color:var(--cyan);box-shadow:0 4px 16px rgba(0,82,150,.16)}
.epd-pick:focus-within{outline:3px solid rgba(0,162,232,.35)}
.epd-card{background:#fff;border:1px solid var(--line);border-radius:14px;padding:16px 20px 18px!important;
margin:0 0 14px!important;width:100%}
.epd-h{display:flex;align-items:center;gap:10px;font-size:17px;font-weight:650;color:var(--navy);margin:0 0 6px}
.epd-n{display:inline-flex;align-items:center;justify-content:center;flex:none;width:26px;height:26px;border-radius:50%;
background:var(--navy);color:#fff;font-size:13.5px;font-weight:650}
.epd-hint{color:var(--soft);font-size:13px;max-width:105ch;margin-bottom:4px}
.epd-grid{display:grid!important;grid-template-columns:repeat(auto-fill,minmax(228px,1fr));gap:10px 22px;width:100%}
.epd-row{align-items:center!important;flex-wrap:wrap!important;gap:6px 10px}
.epd-grid{margin-bottom:10px!important;align-items:end!important}
.epd .widget-toggle-buttons{margin:4px 0 10px}
.epd-tight{grid-template-columns:repeat(auto-fill,minmax(168px,1fr))}
.epd-field{width:100%;min-width:0}
.epd-field>.widget-hbox,.epd .epd-line{align-items:center!important}
.epd .widget-checkbox{height:auto;align-items:center}
.epd .widget-label-basic{display:flex;align-items:center;gap:8px}
.epd .widget-label-basic input{margin:0}
.epd-label{font-size:13px;font-weight:600;color:#33415e;line-height:1.35}
.epd-pm,.epd-unit{color:var(--soft);white-space:nowrap}
.epd-unit{font-size:13px}
.epd input:not([type=checkbox]),.epd select,.epd textarea{border-radius:8px!important;border:1px solid #b9c6dc!important;
background:#fff!important;color:var(--ink)!important;padding:0 10px!important;font-size:14px!important;height:34px}
.epd textarea{padding:8px 10px!important;height:auto}
.epd select{padding-right:26px!important;background:#fff url("data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' width='10' height='6'%3E%3Cpath d='M1 1l4 4 4-4' fill='none' stroke='%2352607a' stroke-width='1.6'/%3E%3C/svg%3E") no-repeat right 10px center!important;
appearance:none!important;-webkit-appearance:none!important}
.epd input:focus,.epd select:focus,.epd textarea:focus{border-color:var(--cyan)!important;outline:none;
box-shadow:0 0 0 3px rgba(0,162,232,.2)!important}
.epd input:disabled,.epd select:disabled{background-color:#f1f4f9!important;color:#8a94a8!important}
.epd input[type=checkbox]{accent-color:var(--navy);width:16px;height:16px}
.epd input[type=number]{-moz-appearance:textfield}
.epd input,.epd select,.epd textarea,.epd .jupyter-button{font-family:inherit!important}
.epd .jupyter-button{height:36px;line-height:34px;border-radius:9px;border:1px solid #b9c6dc;background:#fff;
color:var(--navy);font-size:14px;font-weight:600;padding:0 14px;width:auto;box-shadow:none}
.epd .jupyter-button:hover:enabled{border-color:var(--cyan);background:#f2f9fe;box-shadow:none}
.epd .jupyter-button:focus-visible{outline:3px solid rgba(0,162,232,.4);outline-offset:1px}
.epd .jupyter-button.mod-primary{background:var(--navy);border-color:var(--navy);color:#fff}
.epd .jupyter-button.mod-primary:hover:enabled{background:#0a3a8c}
.epd .jupyter-button:disabled{opacity:.55}
.epd .epd-more .jupyter-button,.epd .epd-link.jupyter-button{border:0;background:none;padding:0 4px;color:#0072a8;
font-weight:600}
.epd .widget-toggle-buttons .jupyter-button{margin:0;border-radius:0;border-left-width:0;height:34px;line-height:32px;
font-weight:500;width:auto}
.epd .widget-toggle-buttons .jupyter-button:first-child{border-radius:9px 0 0 9px;border-left-width:1px}
.epd .widget-toggle-buttons .jupyter-button:last-child{border-radius:0 9px 9px 0}
.epd .widget-toggle-buttons .jupyter-button.mod-active{background:var(--navy);border-color:var(--navy);color:#fff;
font-weight:600}
.epd-steps{gap:8px;align-items:center!important;flex-wrap:wrap!important;margin-bottom:12px!important}
.epd .epd-step.jupyter-button{border-radius:18px;padding:0 16px}
.epd .epd-step.epd-on.jupyter-button{background:var(--navy);border-color:var(--navy);color:#fff}
.epd-big{display:flex;flex-wrap:wrap;gap:12px;margin:10px 0 4px}
.epd-big div{flex:1 1 180px;background:#f0f7fd;border-left:4px solid var(--cyan);border-radius:8px;padding:9px 15px}
.epd-big div.main{background:var(--navy);border-color:var(--orange);color:#fff}
.epd-big small{display:block;font-size:12.5px;color:var(--soft)}
.epd-big .main small{color:#c9d6ee}
.epd-big b{font-size:23px;font-weight:650;white-space:nowrap;line-height:1.35}
.epd-table{overflow-x:auto}
.epd-table table{border-collapse:collapse;font-size:13.5px;margin:8px 0;min-width:50%}
.epd-table th{text-align:left;color:var(--soft);font-weight:600;border-bottom:1.5px solid #b9c6dc;padding:4px 16px 4px 0;
background:none}
.epd-table td{text-align:left;border-bottom:1px solid #e6ebf4;padding:4px 16px 4px 0;background:none;
font-variant-numeric:tabular-nums}
.epd-table .n{text-align:right}
.epd-msg{border-left:4px solid var(--cyan);background:#f0f7fd;border-radius:6px;padding:7px 12px;margin:8px 0;
font-size:13.5px}
.epd-msg.ok{border-color:#1a7f4b;background:#eef8f2}
.epd-msg.warn{border-color:var(--orange);background:#fff6e8}
.epd-msg.error{border-color:#c0392b;background:#fdf0ee}
.epd-fig{display:flex;flex-wrap:wrap;justify-content:center;gap:10px 18px}.epd-fig img{max-width:100%;height:auto}
.epd-files{max-height:420px;overflow:auto!important;border:1px solid #e6ebf4;border-radius:10px;padding:8px 10px!important}
.epd-files>.widget-box>.widget-box{padding-right:10px!important;align-items:center!important}
.epd-files .widget-checkbox{margin:0;height:auto;display:flex;align-items:center}
.epd-files>.widget-box{flex-wrap:nowrap!important;align-items:center!important;border-bottom:1px solid #eef2f8}
.epd-th{color:var(--soft);font-weight:600;font-size:13px}
.epd-dl a{display:inline-block;margin:6px 10px 0 0;padding:6px 14px;border-radius:9px;background:#f0f7fd;
border:1px solid #a9d8f2;font-weight:600;text-decoration:none}
@media (max-width:640px){.epd{padding:12px!important;border-radius:0}.epd-card{padding:12px!important}}
"""


def style_widget() -> w.HTML:
    return w.HTML(f"<style>{CSS}</style>", layout=w.Layout(margin="0", height="0"))


def logo(size: int = 54) -> str:
    return (f'<svg width="{size}" height="{size * 2 // 3}" viewBox="0 0 96 62" aria-hidden="true"><path d="{LINE_PATH}" '
            'fill="none" stroke="#00a2e8" stroke-width="4.5" stroke-linecap="round" stroke-linejoin="round"/></svg>')


# --------------------------------------------------------------- language


class Texts:
    """Widget texts that follow the language: every text is kept with the
    widget that shows it and written again by :meth:`set`."""

    def __init__(self, lang: str | None = None) -> None:
        self.lang = lang or get_language()
        self._bound: list[Callable[[], None]] = []

    def bind(self, fn: Callable[[], None]) -> None:
        """Call ``fn`` now and after every change of language."""
        self._bound.append(fn)
        with language(self.lang):
            fn()

    def __call__(self, widget, text: str, *, attr: str = "description", fmt: str = "{}"):
        """Show ``text`` in ``widget``; returns the widget."""
        self.bind(lambda: setattr(widget, attr, fmt.format(tr(text))))
        return widget

    def html(self, text: str, fmt: str = "{}") -> w.HTML:
        return self(w.HTML(), text, attr="value", fmt=fmt)

    def options(self, widget, make: Callable[[], Sequence[tuple[str, object]]]):
        """Options as ``(label, value)``; the value chosen is kept."""

        def write():
            new, old = list(make()), widget.value
            if list(widget.options) != new:
                widget.options = new
                if old in [v for _, v in new]:
                    widget.value = old

        self.bind(write)
        return widget

    def set(self, lang: str) -> None:
        self.lang = lang
        with language(lang):
            for fn in self._bound:
                fn()


def in_language(method):
    """Run a panel's method with the texts in the panel's language."""

    @functools.wraps(method)
    def run(self, *a, **kw):
        with language(self.T.lang):
            return method(self, *a, **kw)

    return run


class PanelError(ValueError):
    """A problem the user can fix; only its text is shown."""


# ----------------------------------------------------------------- layout


def add_class(widget, *names: str):
    for n in names:
        widget.add_class(n)
    return widget


def show(widget, visible: bool) -> None:
    widget.layout.display = None if visible else "none"


def row(*children) -> w.HBox:
    return add_class(w.HBox(list(children)), "epd-row")


def grid(*children) -> w.Box:
    return add_class(w.Box(list(children)), "epd-grid")


def card(T: Texts, title: str, *children, n: int | None = None) -> w.VBox:
    """White card with a title and, for the steps, its number."""
    badge = f'<span class="epd-n">{n}</span>' if n is not None else ""
    return add_class(w.VBox([T.html(title, f'<div class="epd-h">{badge}{{}}</div>'), *children]), "epd-card")


def hint(T: Texts, text: str) -> w.HTML:
    return T.html(text, '<div class="epd-hint">{}</div>')


def button(T: Texts, text: str, icon: str = "", primary: bool = False) -> w.Button:
    b = w.Button(icon=icon, button_style="primary" if primary else "", layout=w.Layout(width="auto"))
    return T(b, text)


def checkbox(T: Texts, text: str, value: bool = True) -> w.Checkbox:
    return T(w.Checkbox(value=value, indent=False, layout=w.Layout(width="auto")), text)


class More:
    """Options that stay folded until asked for."""

    def __init__(self, T: Texts, text: str, *children) -> None:
        self.box = w.VBox(list(children), layout=w.Layout(display="none"))
        self.btn = w.Button(layout=w.Layout(width="auto"))
        self.open = False
        self._write = lambda: setattr(self.btn, "description", ("▾ " if self.open else "▸ ") + tr(text))
        T.bind(self._write)
        self._T = T
        self.btn.on_click(lambda _: self.toggle())
        self.widget = w.VBox([add_class(w.HBox([self.btn]), "epd-more"), self.box])

    def toggle(self, is_open: bool | None = None) -> None:
        self.open = not self.open if is_open is None else is_open
        show(self.box, self.open)
        with language(self._T.lang):
            self._write()


FULL = {"layout": w.Layout(width="100%")}


class PastWater:
    """Water of the sediment that was different in the past: its value, when it
    changed and how. ``ka`` is the unit of the date in ka (1000 for Ma)."""

    def __init__(self, T: Texts, v, unit: str = "ka") -> None:
        self.ka = 1000.0 if unit == "Ma" else 1.0
        self.water = v("Water before the change", 0.0, 0.0)
        self.date = v("Date of the change (0: none)", 0.0, 0.0, unit)
        self.gradual = checkbox(T, "It changed little by little from that date to today", value=False)
        self.widget = More(T, "The water was different in the past", grid(self.water, self.date), self.gradual)

    def of(self, today: tuple[float, float]) -> tuple[float, float] | History:
        """Water for the sample, given today's."""
        date = read_value(self.date)
        if date[0] <= 0:
            return today
        return History([today, read_value(self.water)], [(date[0] * self.ka, date[1] * self.ka)],
                       gradual=bool(self.gradual.value))

    def fill(self, x) -> tuple[float, float]:
        """Fill the fields from the water of a sample; returns today's."""
        past = x if isinstance(x, History) and x.breaks else None
        q = as_value(0.0) if past is None else past.values[1]
        self.water.value_widget.value, self.water.sigma_widget.value = q.value, q.sigma
        self.date.value_widget.value = 0.0 if past is None else past.breaks[0] / self.ka
        self.date.sigma_widget.value = 0.0 if past is None else past.break_errors[0] / self.ka
        self.gradual.value = past is not None and past.gradual
        if past is not None:
            self.widget.toggle(True)
        q = x.values[0] if isinstance(x, History) else as_value(x)
        return q.value, q.sigma

    @staticmethod
    def fits(x) -> bool:
        """Whether the fields can hold this water."""
        return not isinstance(x, History) or len(x.breaks) <= 1

    def settings(self) -> dict:
        return {"water": read_value(self.water), "date_ka": [q * self.ka for q in read_value(self.date)],
                "gradual": self.gradual.value}


def number(value: float = 0.0) -> w.FloatText:
    return w.FloatText(value=value, layout=w.Layout(width="100%", min_width="70px"))


def field(T: Texts, label: str, widget, unit: str = "") -> w.VBox:
    """An input under its label."""
    line = [widget] + ([w.HTML(f'<span class="epd-unit">{html.escape(unit)}</span>')] if unit else [])
    return add_class(w.VBox([T.html(label, '<div class="epd-label">{}</div>'),
                             add_class(w.HBox(line), "epd-line")]), "epd-field")


def value_field(T: Texts, label: str, value: float = 0.0, sigma: float = 0.0, unit: str = "") -> w.VBox:
    """``value ± sigma unit`` input; read it with :func:`read_value`."""
    v, s = number(value), number(sigma)
    u = w.HTML(f'<span class="epd-unit">{html.escape(unit)}</span>')
    box = add_class(w.VBox([T.html(label, '<div class="epd-label">{}</div>'),
                            w.HBox([v, w.HTML('<span class="epd-pm">±</span>'), s, u])]), "epd-field")
    box.value_widget, box.sigma_widget, box.unit_widget = v, s, u
    return box


def read_value(box) -> tuple[float, float]:
    return float(box.value_widget.value), float(box.sigma_widget.value)


def _round(x: float, digits: int = 4) -> float:
    return float(f"{x:.{digits}g}") if x else 0.0


def set_value(box, value: float, sigma: float) -> None:
    """Fill a value ± sigma field, rounded to four significant digits."""
    box.value_widget.value = _round(float(value))
    box.sigma_widget.value = _round(float(sigma), 2)


# ------------------------------------------------------------------ files


def uploaded(upload: w.FileUpload) -> list[tuple[str, bytes]]:
    """``(name, content)`` of the files in a FileUpload, ipywidgets 7 or 8."""
    v = upload.value
    if isinstance(v, dict):  # ipywidgets 7: {name: {"metadata": ..., "content": bytes}}
        return [(name, bytes(d["content"])) for name, d in v.items()]
    return [(d["name"], bytes(d["content"])) for d in v]  # ipywidgets 8: tuple of dicts


def clear_upload(upload: w.FileUpload) -> None:
    try:
        upload.value = () if not isinstance(upload.value, dict) else {}
    except Exception:  # noqa: BLE001, S110 - some front ends keep the value read-only
        pass


class FilePool:
    """Files given by upload or from a folder, kept on disk so that readers
    that need a companion file (``.dat`` + ``.par``, ``.DSC`` + ``.DTA``)
    find it next to the main one."""

    def __init__(self) -> None:
        self.dir = Path(tempfile.mkdtemp(prefix="eprdating_"))
        self.paths: dict[str, Path] = {}

    def add_bytes(self, name: str, content: bytes) -> Path:
        p = self.dir / Path(name).name
        p.write_bytes(content)
        self.paths[p.name] = p
        return p

    def add_path(self, path: str | Path) -> Path:
        p = Path(path).expanduser()
        if not p.is_file():
            raise FileNotFoundError(p)
        self.paths[p.name] = p
        return p

    def add_folder(self, folder: str | Path, suffixes: tuple[str, ...],
                   also: Callable[[Path], bool] | None = None) -> list[Path]:
        """Files of a folder with one of the ``suffixes``, or that ``also`` accepts."""
        d = Path(folder).expanduser()
        if not d.is_dir():
            raise PanelError(tr("There is no folder {path}", path=str(d)))
        found = sorted(p for p in d.iterdir() if p.is_file()
                       and (p.suffix.lower() in suffixes or (also is not None and also(p))))
        for p in found:
            self.paths[p.name] = p
        return found

    def names(self) -> list[str]:
        return sorted(self.paths)


def download_link(filename: str, content: str | bytes, label: str) -> str:
    """HTML link that saves ``content`` as ``filename`` (works in Jupyter and Colab)."""
    data = content.encode() if isinstance(content, str) else content
    mime = "text/html" if filename.endswith(".html") else "application/octet-stream"
    b64 = base64.b64encode(data).decode()
    return f'<a download="{html.escape(filename)}" href="data:{mime};base64,{b64}">⭳ {html.escape(label)}</a>'


def links(*items: str) -> str:
    return f'<div class="epd-dl">{"".join(items)}</div>'


def slug(name: str) -> str:
    """A file name from the sample's name."""
    out = "".join(c if c.isalnum() or c in "-_" else "_" for c in name.strip())
    return out or "eprdating"


# ---------------------------------------------------------------- results


def scale_of(values) -> tuple[float, str]:
    """Power of ten that brings the largest ``values`` to 1-1000, and its label."""
    m = max((abs(v) for v in values if math.isfinite(v)), default=0.0)
    if not m:
        return 1.0, ""
    k = 3 * math.floor(math.log10(m) / 3)
    sup = str(k).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return (10.0 ** -k, f" (×10{sup})") if k else (1.0, "")


def message(text: str, kind: str = "info") -> str:
    return f'<div class="epd-msg {kind}">{html.escape(text)}</div>'


def big(items: Iterable[tuple[str, str]]) -> str:
    """Results in large type; the first one stands out."""
    return '<div class="epd-big">' + "".join(
        f'<div{" class=main" if i == 0 else ""}><small>{html.escape(k)}</small><b>{html.escape(v)}</b></div>'
        for i, (k, v) in enumerate(items)) + "</div>"


def table_html(rows: Sequence[dict], columns: Sequence[tuple[str, str]], num: Sequence[str] = ()) -> str:
    """Small HTML table; ``columns`` = ``(key, header)``, ``num`` the keys
    aligned to the right."""
    c = lambda k: ' class="n"' if k in num else ""
    head = "".join(f"<th{c(k)}>{html.escape(h)}</th>" for k, h in columns)
    body = "".join("<tr>" + "".join(f"<td{c(k)}>{html.escape(str(r.get(k, '')))}</td>" for k, _ in columns) + "</tr>"
                   for r in rows)
    return f'<div class="epd-table"><table><tr>{head}</tr>{body}</table></div>'


def figure_html(*figs, width: int = 760) -> str:
    """matplotlib figures as images that adapt to the width available."""
    import io

    import matplotlib.pyplot as plt

    out = []
    for fig in figs:
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=170, facecolor="white", bbox_inches="tight")
        plt.close(fig)
        out.append(f'<img style="width:{width}px" alt="" src="data:image/png;base64,'
                   f'{base64.b64encode(buf.getvalue()).decode()}">')
    return f'<div class="epd-fig">{"".join(out)}</div>'


def colab_hint(T: Texts) -> w.HTML:
    """A line for Google Colab users, empty elsewhere."""
    import sys

    if "google.colab" not in sys.modules:
        return w.HTML()
    return hint(T, "In Colab you can also drop the files in the Files panel (left) or mount Google Drive, "
                   "and load the folder (e.g. /content).")


# ------------------------------------------------------------------ panel


class ReportMeta:
    """Name, place and notes for the reports, shared by the panels."""

    def __init__(self, T: Texts) -> None:
        self.name, self.site, self.laboratory, self.author = (w.Text(**FULL) for _ in range(4))
        self.notes = w.Textarea(rows=2, **FULL)
        self.T = T

    def box(self) -> w.VBox:
        T = self.T
        return w.VBox([grid(field(T, "Sample", self.name), field(T, "Site", self.site),
                            field(T, "Laboratory", self.laboratory), field(T, "Analyst", self.author)),
                       field(T, "Notes", self.notes)])

    def values(self) -> dict[str, str]:
        return {k: getattr(self, k).value for k in ("name", "site", "laboratory", "author", "notes")}


class Panel:
    """Base of the panels: language, messages and display.

    ``status`` holds the last message; it is also shown in the card where the
    action was started (``self._places``).
    """

    def __init__(self, T: Texts | None = None, meta: ReportMeta | None = None) -> None:
        self.T = T or Texts()
        self.meta = meta or ReportMeta(self.T)
        self.status = w.HTML()
        self._places: dict[str, w.HTML] = {}
        self._where = ""

    def _place(self, name: str) -> w.HTML:
        return self._places.setdefault(name, w.HTML())

    def _say(self, text: str, kind: str = "info") -> None:
        self.status.value = message(text, kind) if text else ""
        for name, p in self._places.items():
            p.value = self.status.value if name == self._where else ""

    def _guard(self, fn, where: str = "", busy: w.Button | None = None) -> None:
        """Run an action started by the user; a problem is shown, not raised."""
        self._where = where
        if busy is not None:
            busy.disabled = True
        try:
            with warnings.catch_warnings(), language(self.T.lang):
                warnings.simplefilter("ignore")
                if busy is not None:
                    self._say(tr("Working…"))
                fn()
                if self.status.value == message(tr("Working…")):
                    self._say("")
        except PanelError as e:
            self._say(str(e), "error")
        except Exception as e:  # noqa: BLE001 - show the problem in the panel, not as a traceback
            self._say(f"{type(e).__name__}: {e}", "error")
        finally:
            if busy is not None:
                busy.disabled = False

    def _on(self, btn: w.Button, fn, where: str, busy: bool = True) -> None:
        btn.on_click(lambda _: self._guard(fn, where, btn if busy else None))

    def _report_card(self, n: int, make: Callable[[], str]) -> w.VBox:
        """Card with the report's heading data, its button and the downloads.
        ``make`` returns the links."""
        T = self.T
        self.export_btn = button(T, "Create report", "file-text", primary=True)
        self.export_html = w.HTML()

        def run():
            self.export_html.value = make()

        self._on(self.export_btn, run, "report")
        T.bind(lambda: setattr(self.export_html, "value", ""))  # links are in the old language
        return card(T, "Report and downloads",
                    hint(T, "One file with the inputs, conventions, figures and results. It opens in the browser, "
                            "prints to PDF and can be loaded back."),
                    self.meta.box(), row(self.export_btn), self._place("report"), self.export_html, n=n)

    def _ipython_display_(self):
        from IPython.display import display

        display(add_class(w.VBox([style_widget(), self.widget]), "epd"))
