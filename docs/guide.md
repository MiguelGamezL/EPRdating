# EPRdating user guide

From raw measurements to an ESR age of tooth enamel in three steps: the equivalent dose from
the EPR spectra, the sediment dose rate from gamma spectrometry, and the age
with its Monte Carlo uncertainty. Each step can be used on its own.
[Clays](#4-clays) have their own dose rate, and [several samples](#5-several-samples)
can be dated from a table and joined in one age.

```bash
pip install eprdating                # core (numpy, scipy)
pip install "eprdating[plot]"        # + matplotlib, for the figures
pip install "eprdating[spectra]"     # + EPRAYA, for simulated line shapes
pip install "eprdating[gamma-formats]"  # + Canberra .cnf, ORTEC .spc, IEC 61455 gamma files
pip install "eprdating[gui]"         # + ipywidgets, for the optional interface
```

Units everywhere: field in mT, frequency in GHz, dose in Gy, dose rate in
Gy/ka, age in ka, U and Th in µg/g (ppm), K in %. Any input can be a number,
a `(value, sigma)` tuple or a `Value`.

### Interface (optional, no code)

The rest of this guide uses the functions directly, which is all the package needs. For
Jupyter or Google Colab there is also an interface (extra `gui`) that calls the
same functions, in English or Spanish:

```python
%pip install "eprdating[gui]"
from eprdating.gui import app
a = app()        # app("es") in Spanish; the language can also be changed inside
a
```

![First screen of the interface](img/gui.png)

It starts by asking what is needed and then shows only those steps:

* **Only the equivalent dose.** Upload the spectra or give a folder, set the
  added dose of each file and give the same aliquot label to repeated
  measurements. Choose the intensity window (width and centre, the centre as
  a g value or a field) and the intensity; compute, untick points if needed,
  choose the model and the weights, and fit. *The same De with the four
  intensity methods* compares them side by side.
* **Only the sediment.** Upload the HPGe spectra, check what each file is
  (guessed from its name), give the masses and analyse.
* **Only the dose rate** of a tooth in its sediment, without a De.
* **The age, with data I already have.** Type De and the contents from a
  study made elsewhere, in µg/g and % or in Bq/kg, or directly the total dose
  rate. The uptake can be early, linear, with a given *p*, US-ESR, AU-ESR or CSUS-ESR.
* **Everything, from the spectra.** The three steps in order; the De and the
  sediment go into the last one.
* **The age of a clay** ([Clays](#4-clays)), with De in kGy and the age in Ma. With the
  doses of the equivalent-dose step in kGy, its De goes there.
* **Several samples at once.** Download the table, fill it in with a
  spreadsheet and upload it as CSV or Excel ([Several samples](#5-several-samples)).
* **Plan a dose series** before measuring it ([Planning](#planning-the-doses)).

The age steps also show where the uncertainty comes from. Every step ends
with *Create report* ([Reports](#reports-and-records)), and a report or a
saved sample can be opened again in the Age and Clay steps. The steps are also objects
(`a.de`, `a.gamma`, `a.age`, `a.clay`, `a.batch`, `a.plan`) that can be driven from code.

![The equivalent-dose step](img/gui_de.png)

---

## 1. Equivalent dose from EPR spectra

### Reading spectra

```python
from eprdating.spectra import read_epr
s = read_epr("S_3_19mW_4SCAN.dat")       # or .DSC/.DTA, .par/.spc, .csv
s.B, s.scans, s.y                        # field (mT), scans, scan average
s.freq_GHz, s.power_mW, s.gain, s.mod_amp_mT, s.time_constant_ms
```

| Files | Instrument / software |
|---|---|
| `.DSC` + `.DTA` | Bruker BES3T (Xepr: E500, E580, EMXplus, EMXmicro) |
| `.par` + `.spc` | Bruker ESP300 / WinEPR (EMX, ECS106) |
| `.dat` + `.par` | `KEY : value` parameters + five-column ASCII (UNAL X band) |
| `.xml` (or its `.csv` export) | Freiberg Instruments MS5000 (ESRStudio); a folder of runs `Name_1.xml` … `Name_n.xml` is read as the scans of one spectrum |
| no telling extension | JEOL JES-FA / JES-X3, recognised by the header; a `.2d` power or temperature series is read with `read_jeol_series` |
| `.txt` / `.csv` | a field column and one or more signal columns |

Bruker and JEOL readers follow EasySpin's `eprload` and are checked on its test files.
A JEOL file holds two lock-in channels; the first (first harmonic) is read. Its
field axis is the instrument's: if a Mn²⁺ marker was used, correct the axis
before centring the window on a g-value.
MS5000 spectra are read from the curves of the `.xml` file (field and
signal, both sampled in time), which also hold the microwave frequency; the
ESRStudio `.csv` export has no frequency and is read with the `.xml` next
to it when there is one. Runs of the same measurement have a point or two
more or less; they are combined on the field grid of the first. With a
12 mT sweep at ~9.39 GHz the default window (10 mT around g = 2.0023) does
not fit: use e.g. `IntensityWindow(4, "mT", center_g=2.000)`.
Anything else can be loaded by hand: `Spectrum(B=..., scans=y[None, :])`.

### Intensity window

Every intensity is computed inside an `IntensityWindow`. The default is
**10 mT centred on g = 2.0023**; the centre field is computed from each
spectrum's own microwave frequency (336.49 mT at 9.43 GHz), so the same window
works at any frequency. Width, unit and centre can be changed:

```python
from eprdating.spectra import IntensityWindow, DEFAULT_WINDOW

DEFAULT_WINDOW                                  # 10 mT around g = 2.0023
IntensityWindow(6, "mT")                        # 6 mT around g = 2.0023
IntensityWindow(8, "mT", center_g=2.0006)       # 8 mT around another g
IntensityWindow(8, "mT", center_mT=337.1)       # fixed centre field
IntensityWindow(80, "G", center_mT=337.1)       # the same, with the width in gauss
DEFAULT_WINDOW.describe(9.43)                   # '10 mT around g = 2.0023 (331.49-341.49 mT)'
```

The window should hold the whole dating signal plus a margin for the
baseline. The sweep **outside** the window is taken as signal-free: after a
polynomial baseline it gives the noise used for the errors, so it must be at
least as long as the window on one side (the UNAL 50 mT sweeps leave about
20 mT on each side). A wider window may take in other radicals (native
signal, CO3⁻, SO2⁻, methyl) that the intensity method does not describe; a
narrower one leaves few points for the baseline. `peak_to_peak` and
`double_integral` accept the same window (`window=DEFAULT_WINDOW, freq_GHz=...`).

### Intensities

Weak dating signals are best measured by fitting a line-shape template rather
than by peak-to-peak heights or double integrals of noisy spectra.

```python
from eprdating.spectra import intensity

r = intensity(s, template=(B_t, y_t), ref_power_mW=19.0)   # window=DEFAULT_WINDOW
r.value, r.sigma, r.window_mT, r.shift_mT
intensity(s, "peak_to_peak"), intensity(s, "t1_b2"), intensity(s, "double_integral")
```

* `template`: an empirical average of the strongest spectra
  (`aligned_average`), a simulation (`eprdating.spectra.epraya_backend`,
  broadened with `pseudo_modulation` and `time_constant_filter`), as a
  `(B, shape)` pair or a function of the field.
* `ref_power_mW` normalises to that microwave power (square-root law) and to
  unit receiver gain; `mass_mg=` divides by the aliquot mass.
* The template fit has a linear baseline (`baseline_order`) and searches a
  common field shift within `max_shift` (0.6 mT): tuning or frequency drift
  between measurements.
* Errors come from noise injection: independent noise realisations with the
  spectrum of the signal-free sweep are added to the fitted (or measured)
  spectrum and the intensity is recomputed. This accounts for the noise correlation of the
  time constant and for the shift search, for every method.
* `double_integral`: the derivative baseline is a line fitted to the
  signal-free sweep within one window width on each side of the window, and
  the absorption baseline a line through the outer 20 % of the window at
  each end. An error in the derivative baseline grows quadratically in the
  double integral, so a few end points are not enough: in synthetic weak-signal
  spectra this cuts the scatter of the double integral by about 40 % against
  lines through 10 % of the window at each end (it remains two to three
  times that of the template fit). The noise is injected over the window and both baseline
  regions. `double_integral(..., baseline="outside")` does the same on its
  own; its default (`"ends"`) keeps the end-point lines.

**Why the methods give different De.** Rescaling every intensity by the
same factor leaves De unchanged, but anything added to all of them shifts it
by that amount divided by the slope, and with a weak natural signal a small
offset is a large change in De. Peak-to-peak and T1-B2 take a maximum minus a
minimum, which is positive even for pure noise (an upward bias of weak
spectra); the double integral is sensitive to the baseline; other signals in
the window (native, CO3⁻, SO2⁻) weigh differently in each method; and a line
shape that changes with dose changes the slope differently. With a strong
signal alone in the window the methods agree; with weak signals they agree
only within their (large) errors. In the interface, *Compare methods*
computes De with the four methods with the same files, window, points and
model.

**Is there a signal at all?** A template fit that searches the field
position finds, in pure noise, the place where the noise looks most like the
signal, and returns a positive amplitude: for weak spectra the intensity is
inflated. `intensity` therefore also fits the template, with the same shift
search, to 1000 noise realisations with the spectrum of the signal-free sweep
(`n_null`), and reports `r.p_noise`, the probability that noise alone gives
at least the measured amplitude. `r.detected(0.01)` is False when the signal
is not detected at that level; such an aliquot measures mostly the noise.
In synthetic noise-only spectra, 5 % fall below `p_noise = 0.05`, as they
should.

Use `p_noise` as a flag, not as a rule to drop points from the dose
response. In synthetic series of weak signals (`tools/synthetic_dose_series.py`),
leaving out the aliquots not detected at 1 % biased De upwards (+15 to +60 %
for De = 20 Gy, up to +8 % for 50 Gy): the weak aliquots that survive are those whose noise
happened to be positive. Keeping every aliquot, or leaving out only the
natural, recovered De without bias, because a noisy weak point carries a
large error and little weight. In those series the natural came out above
the 20 Gy aliquot in about 40 % of the cases when it was measured with one
scan (16-27 % with four), so that alone is not a sign of a failed
measurement.

The lower-level `ComponentBasis` fits several components at once
(e.g. axial and orthorhombic CO2⁻, native signal) on any field grid.

### Repeated spectra of an aliquot

When an aliquot is measured more than once (several files, several scans
each), average the spectra and measure the average: weak signals gain
√N in signal-to-noise, and the template fit needs a visible signal.

```python
from eprdating.spectra import combined_intensity, combine_spectra

r = combined_intensity([read_epr("S_9_19mW.dat"), read_epr("S_9_19mW_4SCAN.dat")],
                       template=(B_t, y_t), ref_power_mW=19.0)
r.value, r.sigma, r.n_repeats, r.chi2_red, r.repeats
combine_spectra([...]).summary()    # weights, noise and rejected scans
```

* **Mean, not sum.** A sum would raise the intensity of aliquots measured
  more often and distort the dose-response curve.
* Every scan is normalised to the same power and gain, put on a common
  g-scale when the frequencies differ, and weighted by `1/σ²` with σ its noise
  outside the window.
* `reject_chi2=2` rejects scans that deviate from the others by more than
  their noise allows (spikes, jumps), worst first.
* `align=True` aligns each file to the others by cross-correlation. It is off
  by default: on weak signals the cross-correlation follows the noise and the
  average loses amplitude; use it for clear signals shifted by a sizeable
  fraction of the line width.
* **Repeatability.** Each file is also measured on its own; if the files
  scatter more than their errors (repositioning of the tube in the cavity,
  which matters for anisotropic enamel, or drift), the error of the combined
  intensity is multiplied by `√chi2_red`.
* No smoothing: it distorts the line shape and amplitude and correlates the
  noise; the template fit already acts as the matched filter.
* Only spectra with the same sweep are averaged (points, field step,
  modulation, time constant). Repeats with different sweeps (e.g. a wide
  survey sweep) are measured separately and combined with
  `combine_intensities`, a weighted mean with the same repeatability check.

### Enamel fragments (optional)

For fragments measured at several goniometer angles in up to three
orientations (the non-destructive protocol of Grün et al. 2008 and
Joannes-Boyau 2013), each irradiation step is measured on the average of its
angular spectra, the *merged spectrum*. Nothing here is used unless you call
it; powder analyses are unaffected.

```python
from eprdating import fit_dose_response
from eprdating.spectra import (IntensityWindow, XrayCalibration, angular_set, angular_profile,
                               fragment_intensity, read_epr)

window = IntensityWindow(4, "mT", center_mT=336.1)          # MS5000 .csv exports have no frequency
steps = {0: natural_files, 90: files_90s, 360: files_360s, ...}   # X-ray time (s): files
times, I, S = [], [], []
for t, files in steps.items():
    items = angular_set([read_epr(f) for f in files])   # orientation and angle from the names
    r = fragment_intensity(items, "peak_to_peak", window=window)
    times.append(t); I.append(r.value); S.append(r.sigma)
drc = fit_dose_response(times, I, "SSE", sigma=S)      # De in seconds
De, De_sigma = XrayCalibration(0.235, 0.012).De(drc.De, drc.De_sigma)   # Gy
angular_profile(items, window=window)                  # intensity per angle, per orientation
```

* Names such as `S_900s_X_gon_40dg_result.csv` give the orientation (X, Y,
  Z) and the angle; another naming is read with `parse_angular_name(name,
  pattern)` (a regular expression with groups `orientation` and `angle`) or
  by building `AngularSpectrum(spectrum, orientation, angle)` directly.
* `merge_angular` averages the angles of each orientation and then the
  orientations, so that each weighs the same even if an angle is missing
  (`balance=False` averages all spectra alike); spectra recorded at another
  frequency are put on a common g scale.
* The error is the noise of the merged spectrum. `orientation_scatter=True`
  adds the scatter between orientations; it describes the anisotropy of the
  fragment, which is largely the same at every step, so it is off by default.
* The X-ray dose rate (Gy/s, calibrated against a known gamma dose) is kept
  out of the fit: De is fitted in seconds and converted with the calibration
  error added.
* Not implemented: the separation of oriented and non-oriented CO2- radicals
  ("isotropic correction") that some laboratories apply to the merged
  spectrum before reading T1-B2.

### Dose-response and De

```python
from eprdating import fit_dose_response
drc = fit_dose_response(doses, amplitudes, "LIN", sigma=errors, De_min=-np.inf)
drc.De, drc.De_sigma, drc.chi2_red
```

Models `"LIN"`, `"SSE"`, `"EXPLIN"`, `"DSE"`; the doses may be in Gy or kGy. The error comes from the fit;
`bootstrap_De` gets it by resampling the points. With `sigma`, errors are
inflated by the Birge ratio when `chi2_red > 1` (scatter between aliquots).
`De_min=-np.inf` shows where the data really extrapolate.

```python
from eprdating import plot
plot.plot_spectra(spectra, ["0 Gy", "20 Gy", ...], window=(333, 341), fits=fit_results)
plot.plot_dose_response(drc, excluded=[(400, 31.0, 1.2)])
```

`examples/dose_series_dat.py` runs a complete series. All figures:
[Figures](plotting.md).

`f_test` compares a model with a richer one. A usual rule is to add the linear
term of EXPLIN only when it improves the fit (p < 0.1):

```python
from eprdating import f_test

f_test(fit_dose_response(D, I, "SSE", sigma=S), fit_dose_response(D, I, "EXPLIN", sigma=S))
```

### Planning the doses

`plan_series` looks for the added doses that measure De best with the
aliquots available, and says which error to expect, before anything is
irradiated:

```python
from eprdating import plan_series

p = plan_series(De=(150, 50), D0=1500, aliquots=12, scatter=0.03, noise=0.05)
print(p.summary())
p.doses                        # the added dose of every aliquot
p.error(aliquots=20)           # expected error of De (Gy) with twice as many
p.aliquots_for(0.04)           # aliquots for a 4 % error
plot.plot_series_plan(p)
```

![Plan of a dose series](img/plan.png)

De is what is to be measured, so it is given with how far off it may be, and
the series is the best on average over that range. `scatter` is the relative
scatter between aliquots (mass, position, dose given), which more scans do
not reduce; `noise` is the noise of one scan relative to the natural signal,
which falls with their square root. The errors come from the information that
the points give about the curve; `p.simulate()` checks them by fitting
simulated series. From `eprdating.plan`, `with_doses(p, doses)` compares your own doses,
`plan_from_pilot(fit)` takes De, D0, scatter and noise from a first series, and
`useful_De_error(sample.error_budget())` gives the error of De below which
measuring it better hardly improves the age.

---

## 2. Sediment U, Th, K from gamma spectrometry (HPGe)

The comparative method: sample and reference materials measured in the same
container and geometry.

```python
from eprdating.gamma import analyse_files, IAEA_RGU_1, IAEA_RGTH_1, IAEA_RGK_1

r = analyse_files(
    "soil.Spe", mass_g=600.0,
    references={"U": ("RGU1.Spe", IAEA_RGU_1),
                "Th": ("RGTh1.Spe", IAEA_RGTH_1),
                "K": ("RGK1.Spe", IAEA_RGK_1)},
    background="empty_container.Spe",
)
print(r.summary())
sediment = r.sediment(water=0.10)   # -> ToothSample(sediment=...)
```

* **Files**: ORTEC `.Spe`/`.Chn`, ANSI N42.42 (`.n42`, `.xml`), ASCII
  spectra with a `# key: value` header, plain columns
  (`read_gamma(path, live_time=...)`), and through becquerel Canberra
  `.cnf`, ORTEC `.spc` and IEC 61455.
* **Calibration**: automatic, on each spectrum's own natural lines; no first
  guess is needed and gain drift between measurements is absorbed. A
  quadratic term is kept only when the data need it.
* **Lines**: K from 40K; U from 214Pb/214Bi (226Ra, equilibrium assumed);
  Th from 228Ac, 212Pb, 208Tl. 234Th and 234mPa give 238U directly, and
  `r.activity_ratio_ra226_u238` tests the equilibrium (seal the containers
  for 3–4 weeks before measuring so that radon grows back). If it departs
  from 1, `r.sediment(water, equilibrium=False)` uses 238U for the top of
  the chain and 226Ra for the rest (`Sediment(U=..., U_ra226=...)`); the
  dose rates then follow each part of the chain.
* **Masses**: `mass_g` is the dry mass of the sample; references default to
  500 g (`Reference(..., mass_g=...)`). Only mass is corrected: keep the
  fill height and density close to those of the references.
* **Water**: `water_content(wet_mass, dry_mass)` gives the water/dry mass
  ratio used by `Sediment`.
* **Not supported**: scintillators (NaI, CsI, LaBr3) — the line-by-line
  method needs HPGe resolution, and `auto_calibrate` refuses such spectra.

Your own reference materials: `Reference("my-standard", {"U": (12.3, 0.4)}, mass_g=450)`.

```python
plot.plot_gamma_lines(r)          # content from every line, per group
```

`examples/norm_gamma.py` prints contents and infinite-matrix dose rates.

### Contents from another study

If the contents come from a study made elsewhere, there is nothing to analyse:
give them as they are, in µg/g and % or in Bq/kg of dry mass (the usual result
of a NORM study):

```python
from eprdating import Sediment

sediment = Sediment(U=(2.1, 0.1), Th=(7.5, 0.4), K=(1.1, 0.05), water=(0.15, 0.05))
sediment = Sediment.from_activity(Ra226=(25, 2), Th232=(38, 3), K40=(410, 20), water=(0.15, 0.05))
sediment.activities()                    # back in Bq/kg
```

With only `Ra226` or only `U238` the uranium chain is taken in equilibrium;
with both, each part of the chain follows its own.

---

## 3. Age

```python
from eprdating import ToothSample, ToothLayers, LinearUptake, cosmic_dose_rate

sample = ToothSample(
    De=(drc.De, drc.De_sigma),
    enamel_U=(0.8, 0.08), dentine_U=(15.0, 1.5),
    sediment=sediment,
    beta=ToothLayers(enamel_um=1100, strip_outer_um=50, strip_inner_um=50),
    cosmic=cosmic_dose_rate(depth_m=1.5, density=1.9, lat_deg=10.25, lon_deg=-73.4, altitude_m=150),
    uptake_enamel=LinearUptake(), uptake_dentine=LinearUptake(),
)
print(sample.age().summary())
mc = sample.age_mc(n=2000, seed=1)
print(mc.summary())

plot.plot_dose_rate(sample.age())
plot.plot_age_distribution(mc, reference=(0.56, 2.44))   # e.g. a radiocarbon range
```

The next sections go through the choices behind that age: how the uranium
entered, the conversion factors, the composition and shape of the layers, the
beta attenuation, and what changed during the burial.

### Uranium uptake

The dose from the uranium of a tissue depends on when it entered. Assumed
histories go in `uptake_enamel`, `uptake_dentine` and `uptake_cementum`:

| The uranium entered | Model |
|---|---|
| at the burial (EU) | `EarlyUptake()`, the default |
| steadily (LU) | `LinearUptake()` |
| as `(t/T)^(p+1)`, with a given *p* | `USModel(p)`; EU is p = −1 and LU p = 0 |
| at a rate that changes linearly and can become a loss | `AUModel(n)`, *n* in 1/ka |
| at once, some time ago (ka) | `DelayedUptake(t)` |

The EU and LU ages are the usual limits when nothing else is known. With the
230Th/234U and 234U/238U of the tissues the history is not assumed but solved
together with the age, in a `USESRSample`:

```python
from eprdating import USESRSample, UseriesData

us_sample = USESRSample(
    tooth=sample,                                        # its uptake models are not used
    enamel=UseriesData(th230_u234=(0.30, 0.02), u234_u238=(1.20, 0.02)),
    dentine=UseriesData(th230_u234=(0.25, 0.01), u234_u238=(1.18, 0.01)),
)
print(us_sample.age().summary())                         # US-ESR: the age and the p of each tissue
us_sample.age_mc(n=500, seed=1).summary()                # with the share of draws that have a solution
```

| `model=` | How each tissue took up its uranium |
|---|---|
| `"US"` (default) | *p* solved with the age (US-ESR, Grün et al. 1988) |
| `"US-AU"` | *p*, or *n* in the tissues that lost uranium |
| `"AU"` | *n* in every tissue (AU-ESR, Shao et al. 2012) |
| `"CSUS"` | at once, at its closed-system U-series age (CSUS-ESR, Grün 2000) |

**Tissues that lost uranium.** US-ESR has no solution when a tissue has more
230Th than its uranium can have produced, which happens when part of the
uranium left. The AU model describes that case: the uptake rate changes
linearly with time and can become negative.

```python
r = us_sample.age(model="US-AU")
print(r.summary())
# e.g. US-AU-ESR age = 100 ka   n(enamel) = -0.015 /ka, U leaving since 66.7 ka after burial; p(dentine) = -0.3
```

All the models work in `age_mc`, `error_budget`, `joint_age`, the reports, the
tables and the interface. A tooth with a US-ESR solution gets the same age with
`"US-AU"`.

To compare with ages from DATA (Grün 2009), note its conventions: water as
% of the wet mass (EPRdating uses the dry mass, `w_dry = w_wet / (1 − w_wet)`),
the 234U/238U entered is the initial ratio (`u234_u238_is="initial"`), radon
loss applies to the dentine only, and one beta attenuation factor covers the
whole U chain (`beta_by_segment=False`). The default, one factor per U-series
segment as in ROSY, gives up to ~40 % more dentine beta dose to young teeth.
DATA's US-ESR and CS-US ignore radon loss. EPRdating's `USESRSample`
reproduces them (`age()` and `age(model="CSUS")`) with these conventions.
In any US-ESR calculation it is worth checking that the age and p values give
back the 230Th/234U measured in each tissue (`eprdating.usesr.th230_u234`),
above all when the dentine took up its uranium much later than the enamel;
EPRdating's solutions do so by construction. See the validation notes.

### Conversion factors

`factors=` chooses the set that turns contents into dose rates, in teeth and
clays:

| Name | Source |
|---|---|
| `"guerin_2011"` (default) | Guérin et al. (2011) |
| `"adamiec_aitken_1998"` | Adamiec & Aitken (1998) |
| `"liritzis_2013"` | Liritzis et al. (2013) |
| `"cresswell_2018"` | Cresswell et al. (2018); its authors call it provisional |

They give ages within 1 % of each other. Their own uncertainties are not part of
the Monte Carlo. `available_factor_sets()` lists them and
`conversion_factors(name)` gives the values. The pieces of the dose rate can also
be used alone: `matrix_dose_rates(U, Th, K)`, `water_correction`,
`cosmic_dose_rate`, `USeries` for the ingrowth of the daughters of uranium,
`BetaGeometry` for a tooth with beta factors known from elsewhere, and
`solve_age` for the age of any set of dose-rate components.

### Alpha dose

`k_alpha` is constant by default, as in DATA. With
`ToothSample(..., alpha_efficiency="energy")` it follows the energy of each
alpha, as in ROSY.

**Alpha particles near the surfaces.** Alphas travel 14–42 µm in enamel.
Within that distance of a surface part of the enamel's own alpha dose
leaves, and alphas from the dentine, the sediment (or the cementum) enter.
Stripping 20–40 µm from each side removes both; for unstripped enamel
`ToothSample(..., alpha_escape=True)` accounts for them (needs a
`ToothLayers` geometry), emitter by emitter, averaged over the enamel left
after stripping. The incoming alphas appear as the components
`"dentine alpha"` and `"sediment alpha"` (or `"cementum alpha"`). It is off
by default, as in DATA; ROSY includes it.

### Composition of the layers

Enamel is hydroxyapatite, the sediment silica and the dentine 70 % mineral,
20 % collagen and 10 % water unless other compositions are given. They change
the one-group beta factors by a few per cent at most (a calcite sediment
lowers the sediment factor by 2 %):

```python
from eprdating import compound, dentine_material, sediment_material

geo = ToothLayers(
    enamel_um=1100,
    sediment=sediment_material(quartz=0.5, calcite=0.4, kaolinite=0.1),
    dentine=dentine_material(mineral=0.65, collagen=0.25, water=0.10),
)
gibbsite = compound("gibbsite", {"Al": 1, "O": 3, "H": 3})   # any formula
```

Each layer is a `Material` (mass fractions of its elements); `mixture` joins several.

The two compositions that matter most can be given with their uncertainty,
which then enters the Monte Carlo and the error budget:

```python
geo = ToothLayers(enamel_um=1100, dentine_mineral=(0.70, 0.05), sediment_calcite=(0.2, 0.1))
```

`dentine_mineral` is the mass fraction of mineral in the dentine (the rest,
collagen and water two to one) and `sediment_calcite` that of calcite in the
dry sediment. In a typical tooth an error of 0.05 in the first and of 0.2 in the
second change the age by less than 0.2 %.

### Beta attenuation: theory or simulation

By default the beta doses are attenuated with the one-group theory, as ROSY
does. `ToothLayers(..., transport="geant4")` takes curves simulated with Geant4 and the full beta
spectra instead:

```python
geo = ToothLayers(enamel_um=1100, dentine_um=2000, transport="geant4")   # default: "one-group"
```

It can also be changed in the interface (*Advanced options* of the tooth, *Beta
attenuation*) and in a table of samples (column `beta_transport`).

Compared with DosiVox, the theory gives 6–14 % more beta dose from U and Th in the
dentine and the sediment in a 1 mm enamel, and the curves agree within 2 %
([Validation](validation.md#beta-attenuation-dosivox-and-geant4)). The ages come out 2–5 % older with the
curves, more in thin enamel or with much uranium in the dentine. Say in a publication
which one was used; the reports do.

**Curved teeth.** The layers are plane by default. In a tooth of small radius the
betas of the dentine spread over more enamel and those of the sediment gather in
less; give the radius of the outer surface of the enamel, with its error:

```python
geo = ToothLayers(enamel_um=1000, radius_mm=(5, 1))
```

With 5 mm the dose from the dentine falls some 10 % and that from the sediment rises
as much, so the age hardly changes unless the dentine has much uranium (with
100 µg/g, 3 to 7 % older).

### Burial history

The sediment water, the burial depth and the gamma dose rate can change in
time. A `History` gives the values from today backwards, in ka before
present; the last value holds back to any age:

```python
from dataclasses import replace
from eprdating import History, Sediment, cosmic_history

site = dict(density=1.9, lat_deg=10.25, lon_deg=-73.4, altitude_m=150)

# 12 % water today and back to 15 ka, 30 % in the wetter period before
sediment = Sediment(U=(1.6, 0.1), Th=(5.2, 0.3), K=(0.9, 0.05),
                    water=History([(0.12, 0.03), (0.30, 0.08)], breaks=[15]))
# 1.5 m of sediment today, 0.4 m before an aggradation 8 ka ago
cosmic = cosmic_history(History([(1.5, 0.2), (0.4, 0.2)], breaks=[8]), **site)
changed = replace(sample, sediment=sediment, cosmic=cosmic)      # the same tooth with that past
print(changed.age().summary())
```

The sediment beta and gamma dose rates follow the water history (a measured
gamma dose rate is taken as today's and rescaled to the water of each
period), and the cosmic dose rate follows the depth. The tooth's own
components keep the present-day dentine, enamel and cementum water.

**Dates with an error.** `breaks=[(15, 3)]` is a change 15 ± 3 ka ago. Every
value and every date is sampled in the Monte Carlo and has its row in the error
budget. Two histories that change at the same date, with the same error, share
it: they are the effects of one event.

**Gradual changes.** With `gradual=True` each value is the one *at* its date,
and between dates the parameter goes in a straight line:

```python
# from 30 % water 15 ka ago down to today's 12 %, little by little
water = History([(0.12, 0.03), (0.30, 0.08)], breaks=[(15, 3)], gradual=True)
# buried steadily during the last 50 ka
cosmic = cosmic_history(History([(6.0, 0.3), 0.0], breaks=[50], gradual=True), **site)
```

**Radon that escaped more or less in the past.** `U_ra226` is the 226Ra (and what
follows it) in the sediment, as µg/g of U in equilibrium; a history of it
describes a radon loss that was not always today's. The contents `U`, `Th` and
`K` accept histories too:

```python
Sediment(U=2.0, Th=6.0, K=1.0, U_ra226=History([1.2, 2.0], breaks=[(10, 3)]))   # 40 % is lost, but only for 10 ka
```

The interface and the tables of samples have one change of water (*The water was
different in the past*; columns `past_water`, `past_water_date` and
`past_water_gradual`). The rest is for code.

### Only one part of the calculation

Every step runs on its own. The dose rate of a tooth does not need a De, only
a time, because the part from its own uranium grows as the daughters build up:

```python
from dataclasses import replace

tooth = replace(sample, De=None)
tooth.dose_at(50).summary()              # dose in 50 ka and the part of each component
tooth.dose_mc((50, 5), n=2000).summary() # with its uncertainty
```

With a De and a total dose rate obtained elsewhere (already attenuated and
corrected for water, constant in time):

```python
from eprdating import age_from_dose_rate

age_from_dose_rate((60, 3), (1.2, 0.1)).summary()
age_from_dose_rate((60, 3), {"beta": (0.2, 0.02), "gamma": (0.7, 0.05), "cosmic": (0.3, 0.03)})
```

### Where the uncertainty comes from

```python
budget = sample.error_budget()           # also for a USESRSample
print(budget.summary())
budget.if_halved("sed_water")            # age error if that uncertainty were halved
plot.plot_error_budget(budget)
```

Each input is moved by ±1σ and the age solved again. The table says what is
worth measuring better, and lists the inputs given without an uncertainty,
which are missing from the age error. It is a first-order calculation;
`age_mc` gives the error to report. The uptake model is a choice, not a
measurement: `budget.uptake_range` gives the EU and LU ages (for a clay, those
with half and twice today's uranium).

### Reports and records

```python
from eprdating import load_record, save_record, write_report

write_report("S1.html", sample, dose_response=drc, name="S1", site="…", lang="en")
save_record(sample, "S1.json")
sample = load_record("S1.html")          # or the .json: the same sample
```

The report is one HTML file with the result, the inputs with their
uncertainties, the conventions (water basis, 234U/238U, radon, beta
attenuation, conversion factors), the figures, the error budget and a
checklist of the data a publication should give for its age to be
recomputed. It opens in any browser, prints to PDF and holds the record of the
sample. `aliquots=` adds the table of EPR measurements
(`eprdating.report.Aliquot`) and `gamma=` the gamma lines. A De, a sediment
or a dose rate can be reported alone.

`eprdating.set_language("es")` puts the figures and the reports in Spanish
(`get_language()` tells the current one).

---

## 4. Clays

Kaolinite and other clays keep radiation defects that are stable over millions
of years (in kaolinite the A-centre, g∥ ≈ 2.049 and g⊥ ≈ 2.002). Their
crystals are thinner than the range of the alphas, so they take the whole
alpha dose of the rock, some nine tenths of the total:

```python
from eprdating import ClaySample, Sediment, fluence_to_dose

clay = ClaySample(
    De=(334e3, 47e3),                              # Gy
    sediment=Sediment(U=(11.5, 0.6), Th=(25.3, 1.3), K=0.02, water=(0.05, 0.02)),   # the whole rock
    quartz=(0.10, 0.02), quartz_radius_um=(80, 15),
    U_in_clay=1.0, Th_in_clay=(0.8, 0.1),          # the rest is inside coarse minerals
    radon=(0.9, 0.1),                              # activity of 222Rn over its parent's
)
print(clay.age().summary())                        # in Ma, doses in kGy
clay.age_mc(n=2000, seed=1), clay.error_budget()
fluence_to_dose(1e12)                              # Gy of 1e12 He+/cm2 of 1.5 MeV in 4 um
```

* **Dose response.** The aliquots are usually irradiated with He⁺ ions, and De
  comes from `fit_dose_response` as in enamel (SSE, or EXPLIN if the F-test asks
  for it). The De is then an alpha dose, so `k_alpha` is 1.
* **Quartz grains** have no uranium and only their outer 20 µm take alphas: they
  concentrate the alpha dose in the clay.
* **U and Th in coarse minerals** (zircon) and **radon** decide the dose rate
  more than the analytical errors. When they are not known, calculate the age
  with both ends.
* **Decay.** U, Th and K were more abundant when the clay formed; it matters
  beyond some tens of Ma (`decay=False` leaves it out).

**Uranium that came or went.** A clay is a closed system by default. What is
known about its past goes in the sediment as histories (dates in ka), and
uranium that entered little by little in `uptake`:

```python
from dataclasses import replace
from eprdating import History, LinearUptake

past = Sediment(U=History([11.5, 20], [(2000, 500)]), Th=25.3, K=0.02, water=History([0.05, 0.30], [2000]))
replace(clay, sediment=past).age()             # more uranium and water before 2 ± 0.5 Ma
replace(clay, uptake=LinearUptake()).age()     # uranium that entered steadily, from none to today's
clay.uranium_range()       # {0.5: 10309, 1.0: 6893, 2.0: 4146}: ages in ka if the mean uranium was 0.5, 1 or 2 times today's
```

Usually nothing in the clay fixes that history. `uranium_range` then shows how
much depends on it (in this example, 4.1 to 10.3 Ma around 6.9 Ma), and the
error budget and the report give it next to the age, never inside its error.
226Ra or 234U out of equilibrium say that something moved in the last million
years; equilibrium does not prove that nothing moved before.

Everything else (reports, records, tables, figures) works as with teeth. Checked against ten
published dose rates and ages: [Validation](validation.md#clays-published-dose-rates-and-ages).

---

## 5. Several samples

### From a table

```python
from eprdating import run_batch, write_batch_report, write_template

write_template("samples.csv", kind="tooth")  # or "clay", "both"; sep=";" for decimal commas; or samples.xlsx
ages = run_batch("samples.csv")              # CSV, or .xlsx with openpyxl installed
print(ages.summary())
ages["T1"].sample                            # the ToothSample of that row
ages.to_csv("ages.csv")
write_batch_report("ages.html", ages)        # ages, error sources, joint age of each level, inputs
```

One row per sample. The error of a quantity goes in the column ending in
`_err`, or in the same cell (`60 ± 3`). Only the columns that are needed have
to be there; a wrong or misspelt column is reported, never ignored, and a row
with a problem does not stop the others. A row can be a tooth, a clay, a
US-ESR, AU-ESR or CSUS-ESR tooth (`model`), or just De and a total dose rate.
The template has every column with its explanation and unit
(`eprdating.batch.COLUMNS`). The errors come from the error budget unless `n=`
asks for a Monte Carlo. From a terminal:
`python -m eprdating samples.csv -o ages.csv --joint`.

### Joint age

Teeth of one level share the sediment, the water, the cosmic dose rate and
the alpha efficiency. An error in them moves all the ages together and does
not average out:

```python
from eprdating import joint_age

j = joint_age({"T1": tooth1, "T2": tooth2, "T3": tooth3}, dose_calibration=0.02)
print(j.summary())
j.sigma_own, j.sigma_common      # what falls with more teeth, and what does not
plot.plot_ages(j)
```

![Joint age](img/joint.png)

The thick bars are the errors of each tooth's own data, the thin ones the
total. Inputs of the environment with the same value and error in every
sample are taken as one measurement (`common=` chooses them by hand). If the ages scatter more
than their own errors explain, the summary says so and the extra
scatter goes into the error; a large one means that the teeth may not be of
the same age. `combine_ages` joins ages calculated elsewhere. In a table,
samples with the same text in `level` are joined with `ages.joint()`.

Every function and its options: [API reference](api/index.md).
What has been validated: [Validation](validation.md).

---

## Validation data

The tests under `tests/validation` that need external files are skipped
unless these variables point to them:

| Variable | Data |
|---|---|
| `EPRDATING_NORM_DATA` | UNAL NORM spectra (corte 0, IAEA references) |
| `EPRDATING_BQ_SAMPLES` | `tests/samples` of [becquerel](https://github.com/lbl-anp/becquerel) (HPGe from other laboratories) |
| `EPRDATING_EASYSPIN_FILES` | `tests/eprfiles` of [EasySpin](https://github.com/StollLab/EasySpin) (Bruker files) |
