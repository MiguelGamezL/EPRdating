# Changelog

## 0.5.0 — 2026-12-27

- **Teeth that lost uranium (AU-ESR).** `USESRSample.age(model="AU")` uses the
  model of Shao et al. (2012), whose uptake rate changes linearly with time and
  can become a loss; `model="US-AU"` uses it only in the tissues that no *p*
  can explain. It works in the Monte Carlo, the error budget, the joint age,
  the reports, the tables and the interface. Checked against Arago cave
  (Falguères et al. 2015), four Italian sites (Bahain et al. 2021) and Fumane
  (Falguères et al. 2025): *n* agrees in 24 of 25 tissues of the first two, and
  the ages within the published 1σ (`PUBLISHED_FINDINGS.md`).
- A tooth without an age at the values given: the interface, the reports and the
  tables say why, in their language, and the interface shows the age that there
  is within the errors, with the fraction of draws that have a solution.
- **Histories.** The dates of a `History` can have an error, sampled in the
  Monte Carlo and shown in the error budget, and a change can be gradual
  (`gradual=True`). Besides the water, the cosmic and the gamma dose rates, the
  contents of the sediment and its 226Ra (radon that escaped more or less in the
  past) can change in time. Histories that change at the same date share it.
- **Clays that were not a closed system.** Contents and water can follow a
  `History`, uranium can enter steadily (`uptake`), and `uranium_range` gives
  the ages if the mean uranium was half or twice today's, which the error budget
  and the report show next to the age.
- **Composition of the layers with its uncertainty:**
  `ToothLayers(dentine_mineral=(0.70, 0.05), sediment_calcite=(0.2, 0.1))`.
- Conversion factors of Cresswell et al. (2018), `factors="cresswell_2018"`,
  with the uncertainties of the paper. Their main change, some 5 % more beta
  dose from 40K, moves the ages by less than 1 %.
- **Curved teeth.** `ToothLayers(radius_mm=(5, 1))` corrects the beta doses of the
  dentine and the sediment for the curvature of the enamel, a rule checked with
  Geant4. It matters with radii of some 5 mm or less and much uranium in the
  dentine.
- **Alpha escape checked with Geant4** (`GEANT4_FINDINGS.md`). The ranges of the
  alphas now come from the stopping powers of ICRU Report 49 and are 10–15 %
  longer; ages with `alpha_escape=True` or `alpha_efficiency="energy"` change by
  less than 1 %, the others do not change.
- One change of the water in the interface and in the tables of samples
  (`past_water`, `past_water_date`, `past_water_gradual`), with the radius, the two
  compositions and, for clays, how the uranium entered (`rock_uptake`).
- `joint_age` takes one uptake model for each sample.
- The guide explains the uptake models, the conversion factors and the figure of
  the error budget, and its examples are run by the tests.
- A sample opened in the interface keeps the uptake model of its report, and a
  notice names what it has and the form does not, such as the U-series ratios of
  the cementum or another density.
- Text files of spectra are read with any separator and with decimal commas, as
  Excel writes them in Spanish; damaged files are explained. Tables of samples
  are also written as Excel workbooks.
- **Fix:** the fit of the dose-response curve could stop before the minimum, or
  depend on the units, mostly in kGy, with EXPLIN or DSE, or with a curve far from
  saturation. It now works with scaled doses and intensities from several
  starting points. De does not change in the series used to validate the package.
- **Fix:** `plan_series` with EXPLIN and no linear part said that no series was
  possible.
- **Fix:** `write_template("samples.xlsx")` wrote a CSV file with that name.
- **Fix:** a sample with a history of exactly two dates was saved in a form that
  could not be opened again (`TypeError`). Files saved like that by 0.3 and
  0.4 now open.

## 0.4.0 — 2026-12-26

- **Clays.** `ClaySample` dates kaolinite and other clays: the whole alpha
  dose of the rock, quartz grains that concentrate it, uranium and thorium
  inside coarse minerals, radon and thoron, and the decay of the parents.
  Ages are written in Ma and doses in kGy; `fluence_to_dose` converts a He⁺
  fluence. Checked against ten published dose rates and ages (within 3 %).
- **Several samples from a table.** `run_batch` dates every row of a CSV or
  Excel table (teeth, clays, US-ESR, or De with a total dose rate),
  `write_template` writes the table to fill in, `write_batch_report` puts all
  the ages in one report, and `python -m eprdating` does it from a
  terminal. A row with a problem is explained and does not stop the others.
- **Joint age.** `joint_age` joins the ages of several samples keeping apart
  their own errors and those they share (sediment, water, cosmic rays, alpha
  efficiency), which do not average out; it tests whether the ages agree.
  `combine_ages` does it for ages already calculated.
- **Plan of a dose series.** `plan_series` gives the added doses that measure
  De best and the error to expect, before irradiating.
- **Beta attenuation checked with DosiVox and Geant4**
  (`tests/validation/GEANT4_FINDINGS.md`). With 1 mm of enamel the one-group
  theory gives 6-14 % more beta dose from U and Th outside the enamel, and some
  20 % more from K. `ToothLayers(transport="geant4")` uses simulated curves
  instead, which make most ages 2-5 % older. The theory stays as the default,
  so ages do not change unless the option is chosen.
- Interface: cards for clays, several samples and the plan of a series; the
  step of the equivalent dose works in Gy or kGy and tests whether the linear
  part of EXPLIN is needed (`f_test`).
- **Fix:** `fit_dose_response` stopped with an error when the series had four
  or more aliquots with the lowest dose (e.g. several naturals). It also
  asks for enough different doses for the model.
- **Fix:** a `ToothLayers` copied with `dataclasses.replace`, or with a field
  changed after being used, kept the beta factors of the original in
  `fraction` and `chain_fraction`. Ages were only affected if the
  composition of a layer was changed in a sample already dated.
- Figures `plot_ages` and `plot_series_plan`; records of clays;
  `load_records` reads back all the samples of a batch report.

## 0.3.0 — 2026-12-26

- **Fix:** errors of the intensities when the signal-free sweep on each side
  is barely longer than the intensity window (e.g. a 30 mT sweep with the
  10 mT window, or a 12 mT sweep with a 4 mT one). The noise was injected as
  blocks cut from that stretch, which were then almost the same block, and
  the template and double-integral errors came out up to 10-100 times too
  small. They now use independent realisations with the spectrum of the
  noise, as `p_noise` already did. Intensities, `p_noise` and De with 1/I²
  or equal weights do not change; De weighted with the measured errors can.
  Sweeps of 50 mT or more with the 10 mT window were not affected.
- Interface, new design: it asks first what is to be computed (only De, only
  the sediment, only the dose rate, the age from data already at hand, or
  everything) and shows only those steps. In English and Spanish, changed at
  any moment (`app("es")`). New in it: known total dose rate, contents in
  Bq/kg, US-ESR and CSUS-ESR, cementum, error budget, reports, and opening a
  saved sample. The window is in mT by default; JEOL files need no extension;
  masses must be given for every aliquot or for none; a window too wide for
  the sweep is explained. *Compare methods* compares the values pair by pair.
- Report of a calculation as one HTML file (`write_report`): result, every
  input, conventions, figures, error budget, a checklist of the data needed
  to recompute the age, and the record of the sample. Works for a whole age
  or for one part: only De, only the sediment, only the dose rate, or a De
  and a dose rate obtained elsewhere.
- Records (`save_record`, `load_record`): the inputs of a sample in a JSON
  file, read back as the same sample; a report can be read back too.
- Error budget (`tooth.error_budget()`, `plot_error_budget`): age error
  caused by each input, what halving one would give, and the inputs given
  without uncertainty.
- Calculations with part of the data: `ToothSample(De=None)` with
  `dose_at(T)` and `dose_mc(T)` for the dose rates alone,
  `age_from_dose_rate(De, dose_rate)`, and `Sediment.from_activity` /
  `activities()` for contents in Bq/kg.
- `AgeResult.summary()` gives the mean dose rate of each component. It gave
  the rate today's uranium would have with all its daughters grown in, which
  for the dental tissues is not the present rate; that value is still in
  `AgeResult.components`. Ages do not change.
- Figures and reports in Spanish or English (`set_language("es")`).
- Magnetic fields in mT everywhere: the default intensity window is written
  10 mT (the same as the 100 G of before), `IntensityWindow(width, "mT")`,
  `--window-mT` in the example. A width without a unit is still read in G,
  with a warning.
- Reader for JEOL JES-FA / JES-X3 files (`read_jeol`, also through
  `read_epr`, which recognises them by their header; `read_jeol_series` for
  `.2d` power or temperature series). Checked on the JES-FA200 files of
  EasySpin's collection.
- `examples/dose_series_dat.py` and `tools/synthetic_dose_series.py` read
  the series from a design table (file, dose, aliquot, exclude) instead of
  a hard-coded series; `--bridge` names the aliquot measured on both sweeps.
- Documentation: the comparisons with other programs describe the
  configurations that are not directly comparable and how to check a US-ESR
  solution against the measured ratios; the published-age figure shows the
  58 ages of the comparison.

## 0.2.0 — 2026-10-07

- Interface: weights of the dose-response fit (measured errors, 1/I² or
  equal); with 1/I² the fit reports the relative scatter about the curve.
- Optional protocol for enamel fragments measured at several angles
  (`eprdating.spectra.fragments`): orientation and angle from file names,
  orientation-balanced merged spectrum, angular profile, intensity of the
  merged spectrum, X-ray calibration (De fitted in seconds, converted with
  the calibration error). The isotropic correction is not included.
- Alpha escape at the enamel surfaces (`ToothSample(alpha_escape=True)`,
  optional, also in the interface): own alphas leaving the unstripped enamel
  and alphas entering from dentine, sediment or cementum, per emitter
  (`eprdating.alpha.escape_fractions`). Brings unstripped ROSY reference
  ages from up to 5-8 % to within 0.5-2.5 %.
- Interactive interface for Jupyter and Google Colab (`eprdating.gui.app`,
  extra `gui`): equivalent dose, sediment gamma spectrometry and age in
  three tabs, with downloads of results and settings.
- README: quick start from spectra to De with the functions; the interface
  is presented as optional (extra `gui`).
- `eprdating.spectra.empirical_template`: line-shape template from the
  strongest spectra of a series.
- Interface: the window centre can be given as a g value or as a field in
  G or mT; *Compare methods* gives De with the four intensity methods.
- Reader for Freiberg Instruments MS5000 spectra (ESRStudio `.xml`, its
  `.csv` export, or a folder of runs as scans): `read_ms5000`, also through
  `read_epr` and the interface. Repeats whose grids differ by a few points
  are combined. Checked on the public Calio dose series (Hakim et al. 2025):
  the published De is reproduced once the 8000 and 15 000 Gy labels of the
  archive are exchanged (`docs/validation.md`). The Calio spectra are
  included (`tests/data/calio_p4`, CC-BY 4.0) and tested (`tests/test_calio.py`).
- Double integral (`intensity(..., "double_integral")`): derivative baseline
  fitted to the sweep within one window width on each side of the window,
  absorption baseline through the outer 20 % of the window, noise injected
  over the window and both baseline regions. About 40 % less scatter than
  the previous end-point baselines. `double_integral(..., baseline="outside")`
  gives the same on its own.

## 0.1.1 — 2026-10-06

- Published on PyPI: `pip install eprdating`. Releases on GitHub publish to
  PyPI automatically (trusted publishing).
- Tests run on every push (Python 3.10 and 3.13).
- README renders on PyPI (absolute image and link URLs); Zenodo DOI and
  how to cite.
- Quickstart notebook: intensity window, repeated spectra and burial
  history; opens in Google Colab.

## 0.1.0 — 2026-10-06

First public release.

**EPR spectra and equivalent dose**
- Readers: Bruker BES3T (`.DSC`/`.DTA`) and ESP/WinEPR (`.par`/`.spc`),
  `.dat`/`.par` pairs, column text files.
- Baseline, power/gain/mass normalisation, field alignment; pseudo-modulation
  and time-constant broadening of simulated line shapes; EPRAYA backend
  (optional).
- Intensity window (default 100 G around g = 2.0023, configurable);
  intensities by template fit, peak-to-peak, T1–B2 or double integral, with
  noise-injection errors and a detection test (`p_noise`).
- Weighted averaging of repeated spectra of an aliquot with a repeatability
  check.
- Dose-response fits (LIN, SSE, EXPLIN, DSE), weighting, maximum-dose test,
  Birge-scaled or bootstrap De.

**Sediment gamma spectrometry**
- ORTEC `.Spe`/`.Chn`, N42 and text files; Canberra `.cnf`, ORTEC `.spc` and
  IEC 61455 through becquerel (optional).
- Automatic energy and resolution calibration, comparative method against
  IAEA RGU-1/RGTh-1/RGK-1, 226Ra/238U equilibrium check.

**Dose rates and ages**
- Conversion factors of Adamiec & Aitken (1998), Guérin et al. (2011) and
  Liritzis et al. (2013); water correction; cosmic dose rate (Prescott &
  Hutton 1994).
- U-series ingrowth with radon loss and measured or initial 234U/238U.
- One-group beta attenuation per emitter and U-series segment in
  sediment/cementum/enamel/dentine layers; configurable material
  compositions; DATA's single chain factor as an option.
- Energy-dependent alpha efficiency (ROSY's option).
- Piecewise histories of sediment water, burial depth (cosmic) and gamma.
- EU, LU and US uptake; US-ESR and CSUS-ESR; Monte Carlo over every input,
  geometry included.

**Validation**
- ROSY 2.0: EU, LU and CU ages within −0.6 to +0.7 %.
- DATA: EU/LU ages within −2.6 to +1.6 % (82 runs); US-ESR within −1.4 to
  +0.7 % (29 cases); CS-US within DATA's rounding.
- 58 published ages from nine studies within −9.5 to +3.4 %, 56 within the
  published 1σ.
- Conversion factors and cosmic dose rate against the R package
  Luminescence; file readers against EasySpin and becquerel test files.

**Tools**
- Drivers for ROSY (Wine) and DATA (DOSBox-X), without the programs.
- Synthetic additive-dose series to test analysis choices and measurement
  designs (`tools/synthetic_dose_series.py`).
