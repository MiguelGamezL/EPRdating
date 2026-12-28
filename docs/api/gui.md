# Interface

`eprdating.gui`

Interactive interface for Jupyter and Google Colab.

    from eprdating.gui import app
    app()              # app("es") opens it in Spanish

It starts by asking what is to be computed: only the equivalent dose, only
the sediment, only the dose rate, the age from data already at hand,
everything from the spectra, the age of a clay, many samples from a table, or
the doses of a series still to be measured. Only the steps of that choice are
shown, and what one step gives goes into the next. The language can be changed
at any moment. Needs `ipywidgets` and `matplotlib`
(`pip install "eprdating[gui]"`; both come with Google Colab).

Each step is also available alone (`DePanel`, `GammaPanel`,
`AgePanel`, `ClayPanel`, `BatchPanel`, `PlanPanel`) and can be driven from code, which is how it is tested.

**Contents:** [`AgePanel`](#agepanel), [`App`](#app), [`BatchPanel`](#batchpanel), [`ClayPanel`](#claypanel), [`DePanel`](#depanel), [`GammaPanel`](#gammapanel), [`PlanPanel`](#planpanel), [`app`](#app)

### `AgePanel`

*class* `AgePanel(T: Texts | None = None, meta: ReportMeta | None = None, sources: Callable[[], dict] | None = None)`

Dose rate and age of a tooth (one step of `app`).

`sample` builds the `ToothSample` or
`USESRSample` from the form and `fill` does the
opposite; `compute` gives the result and `report` its report.
`goal` is "age" or "rate" (dose rate without De, `set_goal`).

**Members**

- `compute(self)` — Result with its Monte Carlo error and, for an age, the error budget.
- `fill(self, sample: ToothSample | USESRSample | Sediment, model: str | None = None) -> list[str]` — Fill the form from a sample; `model` is that of its US-ESR age. Says,
and gives back, what the sample has and the form does not.
- `open_file(self, path)` — Fill the form from a record or a report.
- `sample(self) -> ToothSample | USESRSample` — The sample in the form; a `USESRSample` when the
uptake comes from U-series ratios.
- `set_De(self, value: float, sigma: float)`
- `set_goal(self, goal: str)` — "age", or "rate" for the dose rate of a tooth without De.
- `set_sediment(self, sed: Sediment)`
- `settings(self) -> dict` — The form, as plain data.
- `tooth(self) -> ToothSample` — The tooth in the form (without De when the goal is the dose rate).

### `App`

*class* `App(lang: str | None = None)`

The interface. `app.de`, `app.gamma`, `app.age`, `app.clay`,
`app.batch` and `app.plan` are the steps and `app.choose(goal)` does
what the first screen does; the goals are the keys of `GOALS`.

**Members**

- `choose(self, goal: str | None)` — Show the steps of a goal; `None` goes back to the first screen.
- `go(self, step: str)` — Show one step: "de", "gamma" or "age".
- `set_language(self, lang: str)`

### `BatchPanel`

*class* `BatchPanel(T: Texts | None = None, meta: ReportMeta | None = None)`

Ages of the samples of a table (one step of `app`):
`load` a file, then `compute`.

**Members**

- `compute(self)` — The ages of the table (`BatchResult`).
- `load(self, path)` — Take a table and calculate it.
- `report(self) -> str` — HTML report with all the samples.

### `ClayPanel`

*class* `ClayPanel(T: Texts | None = None, meta: ReportMeta | None = None, sources: Callable[[], dict] | None = None)`

Age of a clay (one step of `app`).

`sample` builds the `ClaySample` of the form and
`fill` does the opposite. De goes in kGy.

**Members**

- `compute(self)` — Age with its Monte Carlo error and the error budget.
- `fill(self, c: ClaySample) -> list[str]` — Fill the form from a sample; says, and gives back, what the sample has
and the form does not.
- `open_file(self, path)` — Fill the form from a record or a report.
- `sample(self) -> ClaySample` — The clay in the form.
- `set_De(self, value: float, sigma: float)` — De in Gy, from the step of the equivalent dose.
- `set_sediment(self, sed: Sediment)`
- `settings(self) -> dict` — The form, as plain data.

### `DePanel`

*class* `DePanel(on_de: Callable[[float, float], None] | None = None, T: Texts | None = None, meta: ReportMeta | None = None)`

Interactive equivalent-dose analysis (one step of `app`).

Every step is also a method, so the panel can be driven from code:
`load`, `compute`, `fit`, `report`, `settings`.

**Members**

- `aliquots(self) -> list[Aliquot]` — The points of the curve, for a report.
- `compare_methods(self) -> list[dict]` — De with every intensity method, with the same files, window, ticked
points and model. The methods agree within their errors when the
signal is strong and alone in the window; a systematic difference
points to noise bias (peak-to-peak, T1-B2), baseline problems
(double integral) or other signals in the window.
- `comparison_csv(self) -> str`
- `compute(self) -> list[dict]` — Intensity of every aliquot (repeats averaged; see `_measure`
for spectra recorded with different sweeps), then a fit.
- `fit(self)` — Dose-response fit of the ticked points.
- `group_by_dose(self)`
- `load(self, paths) -> list[str]` — Read the spectra among `paths` (companion files are skipped) and
add a row for each. Returns the names read.
- `report(self) -> str` — HTML report of the equivalent dose alone.
- `results(self) -> list[dict]`
- `results_csv(self) -> str`
- `set_file(self, name: str, dose: float | None = None, aliquot: str | None = None, mass_mg: float | None = None, use: bool | None = None)` — Fill a file's row from code.
- `set_point(self, aliquot: str, in_fit: bool)`
- `settings(self) -> dict` — Everything needed to repeat the analysis.
- `window(self) -> IntensityWindow`

### `GammaPanel`

*class* `GammaPanel(on_sediment: Callable[[Sediment], None] | None = None, T: Texts | None = None, meta: ReportMeta | None = None)`

Sediment U, Th and K by the comparative method (one step of
`app`). Drive it from code with `load`,
`set_roles` and `analyse`.

**Members**

- `analyse(self)`
- `load(self, paths) -> list[str]` — Add files and guess their roles from their names.
- `report(self) -> str` — HTML report of the sediment alone.
- `set_roles(self, sample: str, U: str, Th: str, K: str, background: str | None = None)`
- `settings(self) -> dict`

### `PlanPanel`

*class* `PlanPanel(T: Texts | None = None, meta: ReportMeta | None = None, pilot: Callable[[], tuple] | None = None)`

Plan of a dose series (one step of `app`).

`pilot` returns the fit made in the step of the equivalent dose, if any,
and its unit: `from_pilot` takes De, D0, noise and scatter from it.

**Members**

- `compare_mine(self)` — The error with the doses typed.
- `compute(self)` — The best series (`SeriesPlan`).
- `doses_csv(self) -> str` — One line per aliquot.
- `from_pilot(self)` — Fill the form from the fit of the equivalent-dose step.

### `app`

`app(lang: str | None = None) -> App`

Open the interface (in a notebook cell: `app()`, or `app("es")`).
