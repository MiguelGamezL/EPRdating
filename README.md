<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/MiguelGamezL/EPRdating/main/docs/img/logo/eprdating_logo_dark.png">
    <img src="https://raw.githubusercontent.com/MiguelGamezL/EPRdating/main/docs/img/logo/eprdating_logo.png" alt="EPRdating" width="560">
  </picture>
</p>

# EPRdating

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23192194.svg)](https://doi.org/10.5281/zenodo.23192194)
[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/MiguelGamezL/EPRdating/blob/main/examples/quickstart.ipynb)

Open ESR (EPR) dating of tooth enamel and clays in Python, from raw
measurements to an age with its uncertainty:

```
EPR spectra ──► intensities ──► dose response ──► De ──────┐
                                                           ├──► age: EU, LU, US, US-ESR, AU-ESR, CSUS-ESR (Monte Carlo)
HPGe spectra ─► sediment U, Th, K ─► dose rate ────────────┘
                                         ▲
tooth U-series data ─► uptake model ─────┘
```

- **EPR spectra:** Bruker (BES3T, ESP/WinEPR), Freiberg MS5000 and text files; baseline,
  power/gain/mass normalisation, template fits (empirical or simulated with
  EPRAYA) with noise-injection errors; SSE, EXP+LIN, DSE and linear dose
  response with bootstrap De.
- **Sediment:** HPGe gamma spectra (ORTEC, Canberra, N42, text) by the
  comparative method against IAEA RGU-1/RGTh-1/RGK-1, with automatic energy
  calibration and a 226Ra/238U equilibrium check.
- **Dose rate:** conversion factors (Adamiec & Aitken 1998, Guérin et al.
  2011, Liritzis et al. 2013, Cresswell et al. 2018), water, cosmic, U-series
  ingrowth with radon loss, beta attenuation per U-series segment in plane or
  curved sediment/cementum/enamel/dentine layers (one-group theory, or curves
  simulated with Geant4), energy-dependent alpha efficiency, alphas that cross
  the surfaces; water, contents, radon and depth that changed during burial.
- **Age:** EU, LU and US uptake, combined U-series/ESR (US-ESR), AU-ESR for
  tissues that lost uranium, and CSUS-ESR; Monte Carlo over every measured
  input, geometry included, and an error budget.
- **Clays:** kaolinite and others, with the alpha dose of the rock, quartz
  grains, radon, the decay of the parents and uranium that came or went; ages
  in Ma.
- **Several samples:** ages from a table (CSV or Excel), joint age that keeps
  own and shared errors apart, and a planner for the dose series.
- **Reports and interface:** one HTML file with the inputs, the conventions and
  the result, which can be opened again; optional interface for Jupyter and
  Colab. Both in English and Spanish.
- **Reproducibility:** every validation case and every recomputed published
  study is stored as JSON with the provenance of each value.

Inspired by ROSY (Brennan et al. 1997, 1999) and DATA (Grün 2009), written as
an independent, open implementation from the published equations, and
validated against both programs run as black boxes.

> **Version 0.5.0** (see `CHANGELOG.md`). Validation (details in
> `tests/validation/`):
>
> | Against | Agreement |
> |---|---|
> | ROSY 2.0: EU, LU and CU ages, incl. the six teeth of Brennan et al. (1997) | −0.7 to +0.6 % (`ROSY_FINDINGS.md`) |
> | DATA: EU and LU ages, one beta factor for the U chain as DATA | −2.6 to +1.6 % (`DATA_FINDINGS.md`) |
> | Real dose series: Calio P4 enamel (Hakim et al. 2025, public MS5000 spectra), SSE De | 2259 ± 142 Gy vs published 2267 ± 99 Gy (`docs/validation.md`) |
> | DATA: US-ESR and CS-US ages | −1.4 to +0.7 %; CS-US within DATA's 1 ka rounding |
> | DosiVox and Geant4: beta attenuation in a plane tooth | one-group theory +6 to +14 % for U and Th outside the enamel (K some +20 %) and −2 to −7 % inside; optional Geant4 curves within 3 % (`GEANT4_FINDINGS.md`) |
> | Geant4: curved teeth and alphas at the surface of the enamel | correction for the curvature within 3 % down to 5 mm of radius; alphas that enter, within 4 % (`GEANT4_FINDINGS.md`) |
> | Clays: ten published dose rates and ages (Allard et al. 2018, 2025) | within 3 % (`CLAY_FINDINGS.md`) |
> | 58 published ages from nine studies (DATA, USESR, ROSY) | −9.5 to +3.4 %, 56 within the published 1σ (`PUBLISHED_FINDINGS.md`) |
> | AU-ESR: teeth that lost uranium, Arago cave and four Italian sites (Falguères et al. 2015; Bahain et al. 2021) | *n* reproduced in 24 of 25 tissues; six ages −6 to −1 %, all within the published 1σ (`PUBLISHED_FINDINGS.md`) |
>
> An article describing the library is in preparation. See *Known
> limitations*.

## Install

```bash
pip install eprdating              # core: numpy + scipy
pip install "eprdating[plot]"      # + matplotlib, for the figures
pip install "eprdating[gui]"       # + ipywidgets, for the optional interface
```

Python 3.10–3.13.

The development version: `pip install "eprdating @ git+https://github.com/MiguelGamezL/EPRdating"`.

From a clone of the repository:

```bash
pip install -e .                 # core: numpy + scipy only
pip install -e '.[plot]'         # + matplotlib, for the figures
pip install -e '.[gui]'          # + ipywidgets and openpyxl, for the interface
pip install -e '.[spectra]'      # + EPRAYA backend for simulated component shapes
pip install -e '.[gamma-formats]'  # + becquerel: Canberra .cnf, ORTEC .spc, IEC 61455
pip install -e '.[dev]'          # + pytest, ruff
```

EPRAYA (Física Aplicada group, Universidad Nacional de Colombia) is optional
because it pulls JAX, numba, ipywidgets and tkinter.

## Quick start

EPRdating can be used in two ways that run the same code: calling its
functions from any Python script or notebook, or through an optional
interface for Jupyter and Google Colab. The interface is a convenience
layer; everything it does is available as functions.

### With code

From spectra to De: read the spectra of each aliquot (repeated
measurements are averaged), measure the intensity in a field window and fit
the dose response.

```python
from eprdating import fit_dose_response
from eprdating.spectra import IntensityWindow, combined_intensity, read_epr

window = IntensityWindow(10, "mT", center_g=2.0023)   # the default; or center_mT=336.5
aliquots = {                                     # added dose (Gy): files of that aliquot
    0: ["nat_rot1.DSC", "nat_rot2.DSC"],
    100: ["100Gy_rot1.DSC", "100Gy_rot2.DSC"],
    300: ["300Gy_rot1.DSC", "300Gy_rot2.DSC"],
    1000: ["1000Gy_rot1.DSC", "1000Gy_rot2.DSC"],
}
doses, I, S = [], [], []
for dose, files in aliquots.items():
    r = combined_intensity([read_epr(f) for f in files], "peak_to_peak", window=window)
    doses.append(dose); I.append(r.value); S.append(r.sigma)

drc = fit_dose_response(doses, I, model="SSE", sigma=S)
print(drc.De, drc.De_sigma)
```

`read_epr` reads Bruker, Freiberg MS5000, `.dat`/`.par` and text files. The
intensity can also be `"t1_b2"`, `"double_integral"` or `"template"` (a
line-shape fit; `empirical_template` builds the template from the strongest
spectra). `tests/validation/calio_ms5000.py` is a complete example on a
public dose series.

From De to age:

```python
from eprdating import ToothSample, ToothLayers, Sediment, LinearUptake, cosmic_dose_rate

sample = ToothSample(
    De=(drc.De, drc.De_sigma),
    enamel_U=(0.8, 0.08), dentine_U=(15.0, 1.5),
    sediment=Sediment(U=(2.1, 0.1), Th=(7.5, 0.4), K=(1.1, 0.05), water=(0.15, 0.05)),
    beta=ToothLayers(enamel_um=1100, dentine_um=2000, strip_outer_um=50, strip_inner_um=50),
    cosmic=cosmic_dose_rate(depth_m=1.5, density=1.9, lat_deg=4.6, lon_deg=-74.1, altitude_m=2600),
    uptake_enamel=LinearUptake(), uptake_dentine=LinearUptake(),
    u234_u238_dentine=(1.25, 0.02), radon_loss_dentine=(0.3, 0.1),
)
print(sample.age().summary())
print(sample.age_mc(n=2000, seed=42).summary())
```

Every input accepts a number, a `(value, sigma)` tuple or a `Value`. The beta
doses are attenuated with the one-group theory; `ToothLayers(...,
transport="geant4")` changes it to curves simulated with Geant4
([guide](https://github.com/MiguelGamezL/EPRdating/blob/main/docs/guide.md#beta-attenuation-theory-or-simulation)).

Each part also works on its own, and the result can be kept as a report:

```python
from eprdating import age_from_dose_rate, write_report

sample.error_budget().summary()                    # what the uncertainty comes from
write_report("S1.html", sample, dose_response=drc) # inputs, conventions, figures and result
age_from_dose_rate((60, 3), (1.2, 0.1))            # De and dose rate obtained elsewhere
Sediment.from_activity(Ra226=(25, 2), Th232=(38, 3), K40=(410, 20))   # contents in Bq/kg
```

Clays, several samples and the plan of a series
([guide](https://github.com/MiguelGamezL/EPRdating/blob/main/docs/guide.md#4-clays)):

```python
from eprdating import ClaySample, joint_age, plan_series, run_batch, write_template

ClaySample(De=(334e3, 47e3), sediment=Sediment(U=(11.5, 0.6), Th=(25.3, 1.3), K=0.02)).age()
write_template("samples.csv"); run_batch("samples.csv").summary()
joint_age([tooth1, tooth2, tooth3]).summary()
plan_series(De=(150, 50), D0=1500, aliquots=12).doses
```

Teeth with U-series data, also those that lost uranium, and conditions that
changed during the burial
([guide](https://github.com/MiguelGamezL/EPRdating/blob/main/docs/guide.md#uranium-uptake)):

```python
from eprdating import History, USESRSample, UseriesData

us = USESRSample(tooth=sample, enamel=UseriesData((0.30, 0.02), (1.20, 0.02)),   # 230Th/234U, 234U/238U
                 dentine=UseriesData((0.25, 0.01), (1.18, 0.01)))
us.age().summary()                 # US-ESR
us.age(model="US-AU").summary()    # with AU-ESR in the tissues that lost uranium
Sediment(U=2.1, Th=7.5, K=1.1, water=History([(0.15, 0.05), (0.30, 0.05)], breaks=[(12, 2)]))  # wetter before 12 ± 2 ka
```

### Interface (optional)

For Jupyter and Google Colab, an interface in English and Spanish runs the
same calculations without code. It asks first what is needed and shows only
those steps: only the equivalent dose, only the sediment, only the dose rate,
the age from data already at hand (De and contents in µg/g or Bq/kg, or the
total dose rate), everything from the spectra, the age of a clay, several
samples from a table, or the plan of a dose series. Each step ends with a
report. It needs the `gui` extra; the rest of the package does not.

```python
%pip install "eprdating[gui]"
from eprdating.gui import app
app()        # app("es") in Spanish
```

[![Open the interface in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/MiguelGamezL/EPRdating/blob/main/examples/interface.ipynb)

<img src="https://raw.githubusercontent.com/MiguelGamezL/EPRdating/main/docs/img/gui.png" alt="EPRdating interface: what do you need to compute?" width="640">

The steps are also objects that can be driven from code (`a = app()`, then
`a.de.load(files)`, `a.de.compute()`, `a.de.fit()`, `a.de.compare_methods()`).

Units: Gy, Gy/ka, ka (clays: kGy, Ma), ppm (U, Th), % (K), mT, GHz.

**Documentation:** [overview](https://github.com/MiguelGamezL/EPRdating/blob/main/docs/index.md) · [user guide](https://github.com/MiguelGamezL/EPRdating/blob/main/docs/guide.md) ·
[figures](https://github.com/MiguelGamezL/EPRdating/blob/main/docs/plotting.md) · [API reference](https://github.com/MiguelGamezL/EPRdating/blob/main/docs/api/index.md) ·
[validation](https://github.com/MiguelGamezL/EPRdating/blob/main/docs/validation.md). Build the site locally with
`pip install -e '.[docs]' && mkdocs serve`.

See also
`examples/quickstart.py` and `examples/deconvolution_epraya.py`.

`examples/dose_series_dat.py` runs an additive-dose series from raw
spectra to De: it reads `.dat`/`.par` files listed in a design table (file,
dose, aliquot), builds the CO2- template (the
field-aligned average of the strong spectra, or the orthorhombic CO2- radical
simulated with EPRAYA and broadened by the time constant), averages the
repeated spectra of each aliquot, fits the amplitude inside the intensity
window (10 mT around g = 2.0023 by default, `--window-mT`, `--center-g`) with a
field-shift search and noise-injection errors, and fits the dose-response
line.

`examples/norm_gamma.py` goes from HPGe spectra of a sediment and the IAEA
reference materials to U, Th, K and the infinite-matrix dose rates.

## Modules

| module | content |
|---|---|
| `doseresponse` | additive-dose fits (SSE, EXPLIN, DSE, LIN), weighting, Dmax cut, covariance and bootstrap De |
| `dose_rate` | conversion factors (Adamiec & Aitken 1998, Guérin et al. 2011, Liritzis et al. 2013, Cresswell et al. 2018), water correction, alpha efficiency, cosmic dose rate (Prescott & Hutton 1994), content of the sediment (`Sediment`) |
| `uptake` | US model `U(t) = U_m (t/T)^(p+1)`; EU (p = −1), LU (p = 0); AU model, with uranium that can leave the tissue (Shao et al. 2012) |
| `series` | U-series ingrowth after uptake (234U, 230Th, 231Pa), radon loss, measured or initial 234U/238U |
| `onegroup` | layers of the tooth (`ToothLayers`), their composition and curvature; one-group (double-P0) beta transport (O'Brien et al. 1964; Brennan et al. 1997), per emitter and per U-series segment |
| `betakernel` | beta attenuation curves simulated with Geant4, `ToothLayers(transport="geant4")` |
| `beta` | fixed beta geometry factors, as an alternative to `onegroup` |
| `alpha` | ranges of the alphas (ICRU Report 49), alphas that cross the surfaces of the enamel, energy-dependent alpha efficiency, k ∝ R(E)/E (ROSY's "varies with energy" option) |
| `usesr` | combined U-series/ESR (US-ESR): solves the age and the uptake parameter *p* of each tissue from its 230Th/234U and 234U/238U (Grün et al. 1988; Shao et al. 2015); AU-ESR (Shao et al. 2012) with `model="AU"`, or `"US-AU"` to use it only where uranium was lost; CSUS-ESR (Grün 2000) with `model="CSUS"`; Monte Carlo with the fraction of draws that solve |
| `gamma` | HPGe gamma spectrometry of sediments: ORTEC `.Spe`/`.Chn`, N42, ASCII and column files (`.cnf`/`.spc`/IEC through becquerel); automatic energy/resolution calibration per spectrum (no first guess, absorbs gain drift), peak areas, comparative method against IAEA RGU-1/RGTh-1/RGK-1, 226Ra/238U equilibrium check, output as `Sediment` |
| `history` | parameters that changed during burial: periods or gradual changes, with uncertain dates |
| `clay` | dose rate and age of clays, uranium that came or went, He⁺ fluence to dose |
| `batch` | ages of the samples of a table (`python -m eprdating`) |
| `joint` | joint age of several samples, with own and shared errors |
| `plan` | doses, aliquots and scans of a series, and the error of De to expect |
| `budget` | error budget: the part of every input in the age error |
| `report`, `record` | report of a calculation as one HTML file; samples saved to a file and read back |
| `plot` | figures: stacked spectra with fits, dose-response with De, dose-rate budget, age distribution, error budget, gamma spectra and per-line contents |
| `gui` | the optional interface for Jupyter and Colab (`app()`) |
| `i18n` | language of figures, reports and interface: English or Spanish (`set_language`) |
| `age` | generic solver `∫₀ᵀ Ḋ(t) dt = De` and the `ToothSample` model with Monte Carlo; `beta_by_segment=False` applies one beta factor to the whole U chain, as DATA and USESR do |
| `spectra` | reading Bruker BES3T (`.DSC`/`.DTA`) and ESP/WinEPR (`.par`/`.spc`), Freiberg MS5000 (`.xml`), JEOL JES-FA/JES-X3, `.dat`/`.par` and column files (`read_epr`); baseline, power/gain/mass normalisation, field alignment, pseudo-modulation and time-constant broadening of simulated shapes; intensity window (default 10 mT around g = 2.0023, configurable); intensities by template fit, peak-to-peak, T1–B2 or double integral, all with noise-injection errors; weighted average of repeated spectra of an aliquot with a repeatability check; optional fragment protocol (angular spectra, merged spectrum, X-ray calibration); template/component fits with field shift; EPRAYA backend |

## Known limitations

1. **Beta attenuation.** The one-group theory, the default, gives more beta
   dose from the dentine and the sediment than Monte Carlo transport (6–14 %
   for U and Th and some 20 % for K, with 1 mm of enamel). With it, the
   published ages calculated with DATA and USESR come out 3–4 % younger on
   average; with `ToothLayers(transport="geant4")` the mean difference is below
   1 % (`GEANT4_FINDINGS.md`). The layers are plane by default;
   `ToothLayers(radius_mm=...)` corrects for a curved tooth, which matters below
   some 5 mm of radius with much uranium in the dentine.
2. **US-ESR near the closed-system bound.** Those samples may have no nominal
   solution. The Monte Carlo then gives the fraction of draws that solve, and
   the age is flagged as *marginal* below 80 %. `model="US-AU"` dates them with
   the AU model, which assumes one continuous history: an uptake rate that
   changes linearly with time, with the uranium leaving at the 234U/238U it
   came in with. A sudden loss is not described by it.
3. **Compositions.** Enamel is hydroxyapatite, sediment silica and dentine
   70 % mineral, 20 % collagen, 10 % water by default; any composition can be
   given (`compound`, `mixture`, `sediment_material`, `dentine_material`). The
   mineral of the dentine and the calcite of the sediment accept an uncertainty;
   both together change an age by less than 0.2 %. The Geant4 curves were
   simulated for silica and the default dentine, and take other compositions
   only through their stopping power and attenuation.
4. **Burial histories** (`History`) follow the water, contents and radon of the
   sediment, the depth and the gamma dose rate. The water of the dental tissues
   and the beta factors of the dentine and enamel keep their present-day values.
5. **Alpha escape at layer surfaces** is optional (`alpha_escape=True`,
   needs a `ToothLayers` geometry; off by default). It matters only for enamel
   not stripped beyond the alpha range (14–42 µm): ~1 % of the enamel alpha
   dose for 300 µm, plus the alphas entering from dentine and sediment. Checked
   with Geant4 (within 4 % for the alphas that enter).
6. **Radon loss from the sediment** is entered as a 226Ra deficit
   (`Sediment(U_ra226=...)`, constant or a `History`) and lowers only the
   226Ra-onward part of the U chain (about 58 % of its beta dose).
7. **Reference data.** The uncertainties of the conversion factors, of the beta
   factors and of the half-lives are not in the Monte Carlo; the four sets of
   factors give ages within 1 % of each other. Under less than ~1.5 hg/cm² of
   cover (about 0.8 m of sediment) the two published fits of the soft cosmic
   component differ by up to 7 %.
8. **Dentine thickness.** When it is unknown the default is 2000 µm; the beta
   dose it gives to the enamel is within 1–2 % of that of an infinitely thick
   dentine.
9. **Clays.** Uranium, thorium and water can change in time, but nothing in the
   clay itself usually says how: `uranium_range` gives the ages between two
   extremes, which are often further apart than the error. Uranium that entered
   later is taken in equilibrium with its daughters. The correction for quartz
   grains has been checked with one published sample, and De from clay spectra has
   not been compared with another laboratory (`CLAY_FINDINGS.md`).

## Roadmap

- Isotropic correction for enamel fragments.
- Article in *Quaternary Geochronology* (in preparation).

What each release contains: `CHANGELOG.md`.

## Validation against ROSY

`tools/rosy_harness` batch-runs the original ROSY 2.0 under Wine (bring your
own copy). Reference inputs and outputs live in
`tests/validation/rosy_reference/`; `tests/validation/test_rosy_reference.py`
locks in the agreement for gamma, cosmic, U-series ingrowth and end-to-end
ages, and `ROSY_FINDINGS.md` summarises the campaign, including the beta
geometry factors that the one-group solver has to reproduce.

## Validation against DATA

`tools/data_harness` batch-runs the original DATA (DOS) in DOSBox-X (bring
your own copy). Reference inputs, parsed outputs and raw printouts live in
`tests/validation/data_reference/`; `test_data_reference.py` checks gamma,
cosmic, internal and beta dose rates, DATA's printed beta factors and all 82
EU/LU ages. `DATA_FINDINGS.md` documents DATA's input conventions and the
one real difference: DATA attenuates the beta dose with ingrowth by one
chain factor, whereas EPRdating by default uses one factor per U-series
segment (`ToothSample(beta_by_segment=False)` reproduces DATA).
`run_useries.py` drives DATA's U-series/ESR screen (<F6>);
`test_data_useries.py` checks US-ESR ages and p values and CS-US ages, and
records the configurations where the two programs are not directly comparable
(dentine uptake much later than the enamel's, solutions near the
closed-system bound).

## Published ages

`tests/validation/published/` holds the inputs and published results of 18
studies, transcribed from the papers with the provenance of every value and
checked independently. `published_cases.py` recomputes the nine complete
ones with the conventions of the program each study used.
`test_published_ages.py` locks the agreement in, and
`tools/plot_published_ages.py` draws the figure.

## Testing

```bash
pytest                      # unit tests
pytest -m validation -rs    # published cases; skips list what data is missing
pytest -m epraya            # EPRAYA integration (needs the extra)
```

## References

- Brennan B.J. et al. (1997) Beta doses in tooth enamel by "one-group" theory and the ROSY ESR dating software. *Radiation Measurements* 27, 307–314.
- Grün R. (2009) The DATA program for the calculation of ESR age estimates on tooth enamel. *Quaternary Geochronology* 4, 231–232.
- O'Brien K., Samson S., Sanna R., McLaughlin J.E. (1964) The application of "one-group" transport theory to β-ray dosimetry. *Nuclear Science and Engineering* 18, 90–96.
- Prestwich W.V., Chan G.H. (2000) Beta dose scaling and the one group theory. *Radiation Physics and Chemistry* 59, 221–227.
- Grün R., Schwarcz H.P., Chadam J. (1988) ESR dating of tooth enamel: coupled correction for U-uptake and U-series disequilibrium. *Nuclear Tracks and Radiation Measurements* 14, 237–241.
- Durcan J.A., King G.E., Duller G.A.T. (2015) DRAC: Dose Rate and Age Calculator for trapped charge dating. *Quaternary Geochronology* 28, 54–61.
- Prescott J.R., Hutton J.T. (1994) Cosmic ray contributions to dose rates for luminescence and ESR dating. *Radiation Measurements* 23, 497–500.
- Adamiec G., Aitken M. (1998) Dose-rate conversion factors: update. *Ancient TL* 16, 37–50. doi:10.26034/la.atl.1998.292
- Guérin G., Mercier N., Adamiec G. (2011) Dose-rate conversion factors: update. *Ancient TL* 29, 5–8. doi:10.26034/la.atl.2011.443
- Cresswell A.J., Carter J., Sanderson D.C.W. (2018) Dose rate conversion parameters: Assessment of nuclear data. *Radiation Measurements* 120, 195–201. doi:10.1016/j.radmeas.2018.02.007
- Brennan B.J., Rink W.J., Rule E.M., Schwarcz H.P., Prestwich W.V. (1999) The ROSY ESR dating program. *Ancient TL* 17, 45–53. doi:10.26034/la.atl.1999.307
- Grün R. (2000) An alternative model for open system U-series/ESR age calculations: (closed system U-series)-ESR, CSUS-ESR. *Ancient TL* 18, 1–4. doi:10.26034/la.atl.2000.313
- Shao Q., Bahain J.-J., Falguères C., Dolo J.-M., Garcia T. (2012) A new U-uptake model for combined ESR/U-series dating of tooth enamel. *Quaternary Geochronology* 10, 406–411.
- Shao Q., Bahain J.-J., Dolo J.-M., Falguères C. (2014) Monte Carlo approach to calculate US-ESR age and age uncertainty for tooth enamel. *Quaternary Geochronology* 22, 99–106.
- Shao Q., Chadam J., Grün R., Falguères C., Dolo J.-M., Bahain J.-J. (2015) The mathematical basis for the US-ESR dating method. *Quaternary Geochronology* 30, 1–8.
- Carvajal E., Montes L., Almanza O.A. (2011) Quaternary dating by electron spin resonance (ESR) applied to human tooth enamel. *Earth Sciences Research Journal* 15(2), 115–120. https://revistas.unal.edu.co/index.php/esrj/article/view/27715

## Logo

The logo is the CO2- spectrum of tooth enamel, the largest of an
additive-dose series, drawn without smoothing; its double minimum recalls a
molar. The mark of the Grupo de Física Aplicada (Universidad Nacional de
Colombia) sits in the corner. `tools/logo/make_logo.py` redraws it (Barlow
font, SIL Open Font License, `tools/logo/OFL.txt`).

## Authors

Miguel Enrique Gámez López ([ORCID](https://orcid.org/0000-0001-7831-3291)), Carol Jiseth Ospina Umaña,
Juan Sebastián Castro Millán and Ovidio Amado Almanza Montero —
Grupo de Física Aplicada, Departamento de Física, Universidad Nacional de
Colombia, Sede Bogotá. Contact: megamezl@unal.edu.co

## How to cite

An article describing the library is in preparation. Until then, cite the
software (GitHub's "Cite this repository" gives the same from `CITATION.cff`):

> Gámez López M.E., Ospina Umaña C.J., Castro Millán J.S., Almanza Montero O.A.
> (2026) EPRdating: open ESR dating of tooth enamel in Python, version 0.5.0.
> Zenodo. https://doi.org/10.5281/zenodo.23192194

That DOI stands for all the versions and opens the latest one. Its page lists
the DOI of each version: cite that of the one you used (e.g. 0.4.0:
10.5281/zenodo.25675285).

## License

MIT (see `LICENSE`).
