# Validation

What has been checked, against what, and where the details are. The tests
under `tests/validation` lock the agreement in; those that need external
files are skipped unless the files are available (see the end of this page).

## Dose rates and ages: ROSY 2.0

The original ROSY 2.0 program (Brennan et al. 1999) was run as a black box on
reference cases. Details: [`tests/validation/ROSY_FINDINGS.md`](../tests/validation/ROSY_FINDINGS.md).

| Piece | Agreement |
|---|---|
| Conversion factors (Adamiec & Aitken 1998), water correction | < 0.1 % |
| Cosmic dose rate | within 1 % |
| U-series ingrowth, radon loss | effective alpha efficiency predicted within −0.4 to +2.2 % |
| One-group beta attenuation (O'Brien et al. 1964, no fitted parameter) | dentine factors to three decimals; self-dose 1–2.5 %; sediment 2–5 % |
| Full ages, EU/LU/CU, 20–330 ka, incl. the six real teeth of Brennan et al. (1997) | **−0.7 to +0.6 %** |
| Monte Carlo uncertainties vs ROSY's errors | within 25 % (geometry sampled) |
| Alpha escape at the enamel surfaces (`alpha_escape=True`, unstripped enamel 300–3000 µm) | ages within 0.6 % (enamel U), 2.6 % (dentine U only), 2 % (sediment U only); without it up to 5 % and 8 % |

## Dose rates and ages: DATA

The original DATA program (Grün 2009) was run as a black box in DOSBox-X on
41 cases (82 EU/LU runs, 4 ka – 2.4 Ma). Details:
[`tests/validation/DATA_FINDINGS.md`](../tests/validation/DATA_FINDINGS.md).

| Piece | Agreement |
|---|---|
| Gamma + cosmic | −0.3 to +0.1 % |
| Internal dose rate | within ±2.7 % |
| Dentine beta factors | DATA's printed factors to the third decimal (±3 % at the extremes) |
| Dentine beta dose, one factor for the chain as in DATA | −1.4 to +5.7 % |
| Sediment beta dose | +7 to +13 % (mostly 40K; different attenuation factors) |
| Ages with DATA's convention (`beta_by_segment=False`) | **−2.6 to +1.6 %**, mean −0.1 % |
| Ages with EPRdating's default (beta attenuated per U-series segment) | −7.5 to +1.1 %, mean −1.3 % |

DATA's U-series/ESR part was run on 40 more cases (230Th/234U 0.05–0.95,
ages 9 ka – 1.5 Ma):

| Piece | Agreement |
|---|---|
| US-ESR ages (29 cases) | −1.4 to +0.7 %, mean 0.0 % |
| Uptake parameter p, enamel and dentine | within 0.05 (2 % above p = 2), p from −0.8 to 16.7 |
| CS-US ages (Grün 2000) | within DATA's rounding to 1 ka plus 1 % |
| Monte Carlo uncertainties | within 5 % of DATA's errors |

DATA's own (age, p) reproduce the measured ratios in EPRdating's U-series
equations, so both programs use the same model. The other 11 cases are not
part of the table:

- In four, the dentine took up its U much later than the enamel. The dentine
  p of DATA does not give back the measured dentine 230Th/234U, and the
  US-ESR age is 1–7 % younger than the one that fits the measured ratios; the
  enamel p and the CS-US ages agree. In any US-ESR calculation it is worth
  checking that the age and p values reproduce the measured ratios.
- Seven allow no direct comparison: dentine without uranium, or solutions
  with p close to −1, near the closed-system bound.

DATA's input conventions: water as % of the wet mass, 234U/238U of the
incoming U, radon loss in the dentine only and not in US-ESR or CS-US. By default EPRdating attenuates
the beta dose of each U-series segment separately, as ROSY does. For young
teeth this gives up to 40 % more dentine beta dose than DATA's single chain
factor; at 2 Ma the two agree. The campaign also exposed a bug, now fixed:
with sediment on both sides of the enamel, only one side was counted.

## Beta attenuation: DosiVox and Geant4

The beta dose that the enamel receives from its own uranium, the dentine and
the sediment was compared with simulations of the same plane tooth: the
original DosiVox program (Martin et al. 2015) and Geant4 11.3 directly. Details:
[`tests/validation/GEANT4_FINDINGS.md`](../tests/validation/GEANT4_FINDINGS.md).

![Beta dose in the enamel: theory and simulations](img/beta_check.png)

Dose over the infinite-matrix dose of the source, 1000 µm of enamel and
2000 µm of dentine:

| Source | DosiVox | One-group theory (default) | Curves from Geant4 |
|---|---|---|---|
| U in the enamel | 0.718 | 0.702 (−2 %) | 0.722 (+1 %) |
| U in the dentine | 0.132 | 0.140 (+6 %) | 0.131 (−1 %) |
| U in the sediment | 0.136 | 0.149 (+9 %) | 0.138 (+1 %) |
| Th in the dentine | 0.116 | 0.129 (+11 %) | 0.116 (0 %) |
| Th in the sediment | 0.120 | 0.137 (+14 %) | 0.120 (−1 %) |

- The one-group theory, used by ROSY and by EPRdating by default, replaces
  the spectrum of each emitter by electrons of its mean energy. From outside
  the enamel it gives 6–18 % more dose for U and Th and some 20 % more for K; from
  inside, 2–12 % less, the more the thinner the enamel. That makes the ages 2–5 % younger, mostly.
- `ToothLayers(transport="geant4")` uses curves simulated with the full
  spectra instead. They follow the simulations of whole teeth within 3 %.
- With those curves the mean difference with the 58 published ages of the next
  section goes from −3.2 % to −0.3 %.
- **Curved teeth.** Simulated as cylinders, with 5 mm of outer radius the enamel
  gets 12 % less beta dose from the dentine and 10 % more from the sediment.
  `ToothLayers(radius_mm=5)` applies the geometric rule that gives it. Most ages move
  by less than 2 %; with 100 µg/g of U in the dentine, by 3 to 7 %.
- **Alphas.** The exchange of alphas at the surface of the enamel (`alpha_escape`)
  agrees with Geant4 within 4 % for those that enter, with the ranges of ICRU
  Report 49 used since version 0.5.
- The defaults have not changed, so ages calculated with earlier versions stay the same.

## Published ages from nine studies

Following DRAC's validation, 58 published tooth ages from nine studies were
recomputed from their published inputs. The studies used DATA, USESR or ROSY
and cover sites in South Africa, Thailand, Indonesia, France, Italy and
Colombia, with ages from 3 ka to 720 ka. Details:
[`tests/validation/PUBLISHED_FINDINGS.md`](../tests/validation/PUBLISHED_FINDINGS.md).

![EPRdating vs published ages](img/published_ages.png)

| | |
|---|---|
| EPRdating − published | −9.5 to +3.4 %, mean −3.2 % |
| Within 5 % | 44 of 58 |
| Within the published 1σ | 56 of 58 |

- The small systematic offset comes from the beta doses: EPRdating's are a
  few % higher than DATA's and USESR's. Internal and gamma doses agree.
- Some ages were not included because their published inputs do not allow an
  unambiguous recomputation: a Tourville sample whose dentine U does not give
  its beta dose rate, the Khok Sung US-ESR ages with late dentine uptake, and
  a Tourville sample without a solution at its nominal inputs.
- Nine of the 18 studies collected give all the inputs needed; the others
  mostly lack the enamel thickness.

## Clays: published dose rates and ages

Ten cases of three clays from Allard et al. (2018, 2025), with closed and open
systems, thorium in the clay or in coarse minerals, and quartz grains: dose
rates within 3 % and ages from 1 to 45 Ma within 3 %. Details:
[`tests/validation/CLAY_FINDINGS.md`](../tests/validation/CLAY_FINDINGS.md).

## US-ESR: published ages

Shao et al. (2015) and Yu et al. (2026, De Nadale cave). Details:
[`tests/validation/USESR_FINDINGS.md`](../tests/validation/USESR_FINDINGS.md).

- The uptake parameter *p* at the published age is reproduced within 0.015
  (Shao) and 0.03 (De Nadale, ages rounded to 1 ka).
- Ages agree within the published 1σ; the remaining differences come from
  the beta attenuation of the USESR program, which differs from the
  one-group method.
- A sample at the closed-system U-series bound (CN-55) is flagged as
  marginal by the Monte Carlo instead of being given a spurious age.
- The AU-ESR model (Shao et al. 2012) gives back the *n* published for Arago
  cave (Falguères et al. 2015) and four Italian sites (Bahain et al. 2021) in
  24 of 25 tissues, from their isotope ratios and at their age. In the teeth
  whose dose rates are complete, 15 ages (6 AU-ESR and 9 US-ESR) agree within
  the published 1σ, with a mean of −3 %. The four AU-ESR ages of Fumane
  (Falguères et al. 2025) come out 6 % younger, as the US-ESR ages of that study
  ([`PUBLISHED_FINDINGS.md`](../tests/validation/PUBLISHED_FINDINGS.md)).
- The alternative CSUS-ESR model (Grün 2000) passes a synthetic round trip
  and gives ages 3–4 % older than US-ESR for the De Nadale teeth.

## Reference data

Checked in `tests/test_reference_data.py`:

- **Conversion factors.** Adamiec & Aitken (1998), Guérin et al. (2011) and
  Liritzis et al. (2013) match the papers and the independent transcription
  of the R package Luminescence; Cresswell et al. (2018) matches the tables of
  the paper. The four sets agree within 3 %, except for the beta dose of 40K
  (7 %), and give ages within 1 %. Guérin et al. give no uncertainties; the
  relative ones of Adamiec & Aitken are carried, as in DRAC.
- **Cosmic dose rate** against `calc_CosmicDoseRate` of Luminescence, an
  implementation of Prescott & Hutton (1994) independent of DRAC. Under more
  than 1.7 hg/cm² of cover the two agree to 10⁻⁴; under thinner cover their
  fits of the soft component differ by up to 7 %. The geomagnetic latitude
  is identical, the F, J, H factors agree within 5 % (two readings of the
  same graph) and the dose rate at the site within 2.5 %.

## Gamma spectrometry

- **Independent analysis of the same spectra** (UNAL, HPGe 40 %, sediment
  and IAEA RGU-1/RGTh-1/RGK-1): K, U and Th within 1 %.
- **Spectra from other laboratories** (becquerel project: ORTEC PopTop in a
  lead cave and with a Marinelli beaker; Canberra Falcon 5000 and ORTEC
  Trans-SPEC in the field): the automatic calibration, without any first
  guess, places the 352, 1461 and 2615 keV peaks within 0.5 keV.
  Scintillator spectra (NaI, CsI) are rejected with a clear message.

## File readers

- **Bruker** files from EasySpin's test collection: the same measurement
  stored in two formats (BES3T and ESP; ESP and WinEPR; big and little
  endian) gives the same spectrum.
- **Gamma**: ORTEC `.Spe`, Canberra `.cnf`, ORTEC `.spc` and IEC 61455 files
  read identically to becquerel; N42 files from Sandia's SpecUtils are read
  with their counts, times and calibration.
- ORTEC `.Chn` is tested on files written to the ORTEC specification only.

## EPR intensities

- Template-fit errors by noise injection reproduce the scatter of repeated
  simulated measurements, including time-constant correlated noise and the
  field-shift search on weak signals.
- Pseudo-modulation reproduces the optimum modulation amplitude of a
  Lorentzian line (3.5 ΔBpp).

## A public MS5000 dose series: Calio (Sulawesi)

Hakim et al. (2025, *Nature*, doi:10.1038/s41586-025-09348-6) published the
spectra of a fossil *Celebochoerus* P4 enamel powder (Zenodo 15515771,
CC-BY 4.0): natural and nine gamma doses (50-15 000 Gy), each aliquot
measured in three rotations (120°) on a Freiberg MS5000 (2 mW, 0.1 mT, 12 mT
sweep). Their De, from T1-B2 peak-to-peak amplitudes and an SSE fit, is
2267 ± 99 Gy.

Read with `read_epr` (the `_result.xml` of each rotation, or the folder of
runs when there is none), intensities as the peak-to-peak amplitude in a
4 mT window around g = 2.000, rotations averaged as repeats:

| dose (Gy) | 0 | 50 | 100 | 250 | 600 | 1200 | 2400 | 4000 | 8000 | 15000 |
|---|---|---|---|---|---|---|---|---|---|---|
| I (×10³) | 13.03 | 12.79 | 13.28 | 13.98 | 15.45 | 18.11 | 23.47 | 26.85 | **42.53** | **34.29** |

The 8000 Gy aliquot is 24 % *above* the 15 000 Gy one, which a saturating
dose response cannot give. With the two labels as published, SSE gives
1743 ± 389 Gy (1/I² weights, relative scatter 8.6 %) and neither aliquot can be dropped
to recover the published value (2943 Gy without 15 000 Gy, 1793 Gy without
8000 Gy). With the two labels exchanged, SSE gives **2259 ± 142 Gy** (1/I²,
relative scatter 2.4 %) or 2349 ± 139 Gy (errors from the data and the rotations), and
the template, T1-B2 and double-integral intensities give 2110-2234 Gy:
the published 2267 ± 99 Gy is reproduced. The archive most likely has the
8000 and 15 000 Gy folders swapped (the published analysis evidently used
the right doses). The spectra used are in `tests/data/calio_p4` (CC-BY 4.0,
with attribution; see its README), `tests/test_calio.py` checks the result
on every run of the tests, and `python tests/validation/calio_ms5000.py`
prints the full comparison.

![Calio P4 dose response](img/calio_drc.png)

## Running the validation tests

```bash
pytest -m validation -rs
```

| Variable | Data |
|---|---|
| `EPRDATING_NORM_DATA` | UNAL NORM spectra (not public) |
| `EPRDATING_BQ_SAMPLES` | `tests/samples` of [becquerel](https://github.com/lbl-anp/becquerel) |
| `EPRDATING_EASYSPIN_FILES` | `tests/eprfiles` of [EasySpin](https://github.com/StollLab/EasySpin) |

The ROSY, DATA, US-ESR and published-study reference data are in the repository.
