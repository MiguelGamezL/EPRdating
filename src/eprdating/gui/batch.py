"""Table panel: the ages of many samples at once, and the joint age of each level."""

from __future__ import annotations

import ipywidgets as w

from .._types import format_value
from ..batch import run_batch, template
from ..i18n import tr
from ..report import joint_texts, render_batch_report
from ._common import (
    FULL,
    FilePool,
    Panel,
    PanelError,
    ReportMeta,
    Texts,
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
    row,
    show,
    slug,
    table_html,
    uploaded,
)


class BatchPanel(Panel):
    """Ages of the samples of a table (one step of :func:`eprdating.gui.app`):
    :meth:`load` a file, then :meth:`compute`."""

    def __init__(self, T: Texts | None = None, meta: ReportMeta | None = None) -> None:
        super().__init__(T, meta)
        self.path = None
        self.result = None
        self.joints: dict = {}
        self._build()

    def _build(self) -> None:
        T = self.T
        self.kind = T.options(w.Dropdown(options=["tooth", "clay", "both"], value="tooth", **FULL),
                              lambda: [(tr("teeth"), "tooth"), (tr("clays"), "clay"), (tr("teeth and clays"), "both")])
        self.sep = T.options(w.Dropdown(options=[",", ";"], value=";" if T.lang == "es" else ",", **FULL),
                             lambda: [(tr("comma, with decimal point"), ","), (tr("semicolon, with decimal comma"), ";")])
        self.template_html = w.HTML()
        for d in (self.kind, self.sep):
            d.observe(lambda _: self._link(), names="value")
        T.bind(self._link)
        self.upload = T(w.FileUpload(accept=".csv,.txt,.tsv,.xlsx", multiple=False, button_style="primary",
                                     layout=w.Layout(width="auto")), "Upload the table")
        self.upload.observe(self._on_upload, names="value")

        self.n_mc = w.BoundedIntText(value=0, min=0, max=20000, **FULL)
        self.with_joint = checkbox(T, "Joint age of the samples of the same level")
        self.calibration = number(0.0)
        self.with_joint.observe(lambda ch: show(self._cal, ch["new"]), names="value")
        self._cal = field(T, "Error of the source calibration, common to all", self.calibration, "%")
        self.run = button(T, "Compute", "play", primary=True)
        self._on(self.run, self.compute, "result")
        self.summary, self.out, self.joint_html = w.HTML(), w.HTML(), w.HTML()

        self.widget = w.VBox([
            card(T, "Table of samples",
                 hint(T, "One row per sample. Download the table, fill it in with a spreadsheet, save it as CSV or "
                         "Excel and upload it here. The error of a quantity goes in the column that ends in _err; "
                         "columns you do not need can be deleted, and the lines that start with # explain each one."),
                 grid(field(T, "Samples", self.kind), field(T, "Separator", self.sep)), self.template_html,
                 row(self.upload), self._place("table")),
            card(T, "Ages",
                 grid(field(T, "Monte Carlo draws (0: first-order errors, faster)", self.n_mc), self._cal),
                 self.with_joint, row(self.run), self._place("result"), self.summary, self.out),
            card(T, "Joint age",
                 hint(T, "Samples with the same text in the column level. What they share (sediment, water, cosmic "
                         "rays, alpha efficiency) moves all the ages together, so that part of the error does not "
                         "fall with the number of samples."), self.joint_html),
            self._report_card(None, self._export),
        ])
        self._joint_card = self.widget.children[2]
        show(self._joint_card, False)
        T.bind(self._refresh)

    def _link(self) -> None:
        name = f"eprdating_{self.kind.value}.csv"
        with_bom = "\ufeff" + template(self.kind.value, self.sep.value)  # so that Excel reads it as UTF-8
        self.template_html.value = links(download_link(name, with_bom, tr("Table to fill in (CSV)")))

    def _on_upload(self, change) -> None:
        files = uploaded(self.upload)
        if not files:
            return
        clear_upload(self.upload)
        self._guard(lambda: self.load(FilePool().add_bytes(*files[0])), "table")

    @in_language
    def load(self, path) -> None:
        """Take a table and calculate it."""
        self.path = path
        self.compute()
        self._say(tr("{name}: {n} samples.", name=getattr(path, "name", str(path)), n=len(self.result)), "ok")

    @in_language
    def compute(self):
        """The ages of the table (:class:`~eprdating.batch.BatchResult`)."""
        if self.path is None:
            raise PanelError(tr("Upload a table first"))
        self.result, self.joints = None, {}
        self.export_html.value = ""

        def progress(i, n, name):
            self.summary.value = message(tr("{i} of {n}: {name}", i=i + 1, n=n, name=name))

        try:
            self.result = run_batch(self.path, n=int(self.n_mc.value), seed=1, progress=progress)
        finally:
            self._show()
        return self.result

    def _refresh(self) -> None:
        self._say("")
        if self.result is not None:
            self._show()

    def _show(self) -> None:
        import matplotlib.pyplot as plt

        from .. import plot

        b = self.result
        self.summary.value = self.out.value = self.joint_html.value = ""
        show(self._joint_card, False)
        if b is None:
            return
        rows = []
        for r in b:
            k, gy = (1e-3, "kGy") if r.unit == "Ma" else (1.0, "Gy")
            rows.append({"name": r.name, "level": r.level, "age": r.problem or
                         f"{format_value(k * r.age, k * r.sigma)} {r.unit}",
                         "De": "" if not r.ok else f"{format_value(k * r.De.value, k * r.De.sigma)} {gy}",
                         "rate": f"{r.dose_rate:.3g}" if r.ok else "",
                         "why": f"{r.main_source} ({100 * r.main_share:.0f} %)" if r.main_key else ""})
        note = "" if not b.problems else message(
            tr("Not dated: {names}. The others are not affected; correct those rows and upload the table again.",
               names=", ".join(r.name for r in b.problems)), "warn")
        self.summary.value = big([(tr("Samples dated"), f"{len(b.dated)} / {len(b)}")]) + note + table_html(
            rows, [("name", tr("Sample")), ("level", tr("Level")), ("age", tr("Age")), ("De", "De"),
                   ("rate", tr("Mean (Gy/ka)")), ("why", tr("Main source of error"))], num=("rate",))
        figs = []
        for unit in ("ka", "Ma"):
            some = [r for r in b.dated if r.unit == unit]
            if len(some) > 1:
                figs.append(plot.plot_ages(some, unit=unit).figure)
        self.out.value = figure_html(*figs, width=560) if figs else ""
        plt.close("all")
        if self.with_joint.value:
            self.joints = b.joint(dose_calibration=float(self.calibration.value) / 100)
            self._show_joint()

    def _show_joint(self) -> None:
        from .. import plot

        show(self._joint_card, bool(self.joints))
        out = ""
        for level, j in self.joints.items():
            rows, warn = joint_texts(j)
            out += big([(tr("Joint age, {level}", level=level), rows[0][1])])
            out += figure_html(plot.plot_ages(j).figure, width=560)
            out += table_html([{"k": a, "v": x} for a, x in rows[1:]], [("k", ""), ("v", "")])
            out += message(warn, "warn") if warn else ""
        self.joint_html.value = out

    # ---- export ------------------------------------------------------------
    @in_language
    def report(self) -> str:
        """HTML report with all the samples."""
        if self.result is None:
            raise PanelError(tr("Compute the result first"))
        return render_batch_report(self.result, joint=self.joints, **self.meta.values())

    def _export(self) -> str:
        name = slug(self.meta.name.value) if self.meta.name.value.strip() else "ages"
        report = self.report()
        return links(download_link(f"{name}_report.html", report, tr("Report")),
                     download_link(f"{name}.csv", "\ufeff" + self.result.to_csv(sep=self.sep.value), tr("Ages (CSV)")))


__all__ = ["BatchPanel"]
