# Reports

`eprdating.report`

Report of a calculation: one HTML file with all its inputs and results.

    from eprdating import write_report

    write_report("S1.html", tooth, dose_response=drc, name="S1", lang="es")

The file opens in any browser, prints to PDF, and needs nothing else: figures
and styles are inside. It holds the result, every input with its uncertainty,
the conventions of the calculation, the error budget, a checklist of the data
a publication needs for its ages to be reproducible, and the record of the
sample, so that `load_record("S1.html")` gives it back.

Any part of the chain can be reported on its own:

* only the equivalent dose: `write_report(path, dose_response=drc)`;
* only the sediment: `write_report(path, sediment)` or `gamma=result`;
* only the dose rate: a `ToothSample` with `De=None` and
  `time=60` (ka);
* a De and a total dose rate obtained elsewhere:
  `write_report(path, De=(60, 3), dose_rate=(1.1, 0.08))`.

Needs matplotlib for the figures.

**Contents:** [`Aliquot`](#aliquot), [`checklist`](#checklist), [`render_report`](#render_report), [`write_report`](#write_report)

### `Aliquot`

*dataclass* `Aliquot(dose: float, intensity: object, spectra: Sequence = (), name: str = '', mass_mg: float | None = None, in_fit: bool = True, note: str = '')`

One point of the dose-response curve, for the report.

- `intensity`: the `Intensity` of the aliquot.
- `spectra`: its spectra; the frequency, power and scans are taken from them.

### `checklist`

`checklist(sample: ToothSample | USESRSample | None = None, *, De: ValueLike | None = None, aliquots: Sequence[Aliquot] = ()) -> list[tuple[str, str]]`

Data a publication should give for its age to be recomputed, and
whether the calculation holds them: `(item, status)` with the status
"given", "no sigma" (given without uncertainty), "missing" or "does not
apply".

### `render_report`

`render_report(sample: ToothSample | USESRSample | Sediment | None = None, *, De: ValueLike | None = None, dose_rate: ValueLike | Mapping | None = None, time: ValueLike | None = None, dose_response: DoseResponseResult | None = None, aliquots: Sequence[Aliquot] = (), gamma = None, mc: AgeMC | DoseMC | USESRMC | None = None, budget: ErrorBudget | bool = True, model: str = 'US', n: int = 2000, seed: int = 1, name: str = '', site: str = '', laboratory: str = '', author: str = '', notes: str = '', lang: str | None = None) -> str`

The report as an HTML string; see `write_report`.

### `write_report`

`write_report(path: str | Path, sample = None, **kw) -> Path`

Write the report of a calculation as one HTML file.

- `sample`: a `ToothSample`, a `USESRSample` or a `Sediment`. With a tooth that has no `De`, give `time`: the report is then of the dose rate.
- `De`, `dose_rate`: instead of a sample, a De and a total dose rate (or its parts by name) obtained elsewhere (`age_from_dose_rate`).
- `time`: burial time (ka) for the dose rates of a tooth without De.
- `dose_response`: the fit that gave De (`fit_dose_response`).
- `aliquots`: `Aliquot` list with the intensity and spectra of each point, for the table of EPR measurements.
- `gamma`: the `GammaResult` of the sediment.
- `mc`: a Monte Carlo result already computed; otherwise `n` draws are made (`n=0`: no Monte Carlo) with `seed`.
- `budget`: an `ErrorBudget`, or `True` / `False` to compute it or leave it out.
- `model`: "US" or "CSUS", for a `USESRSample`.
- `name`, `site`, `laboratory`, `author`, `notes`: free text for the heading.
- `lang`: "en" or "es"; by default the current language (`set_language`).
