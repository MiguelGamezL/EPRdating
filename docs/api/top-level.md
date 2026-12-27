# Top level

`eprdating`

Everything most scripts need, importable as `from eprdating import ...`.

**Contents:** [`AUModel`](#aumodel), [`AgeMC`](#agemc), [`AgeResult`](#ageresult), [`BetaGeometry`](#betageometry), [`ClaySample`](#claysample), [`DelayedUptake`](#delayeduptake), [`DoseMC`](#dosemc), [`DoseRateComponent`](#doseratecomponent), [`DoseResponseResult`](#doseresponseresult), [`EarlyUptake`](#earlyuptake), [`ErrorBudget`](#errorbudget), [`History`](#history), [`JointAge`](#jointage), [`LinearUptake`](#linearuptake), [`Material`](#material), [`Sediment`](#sediment), [`ToothLayers`](#toothlayers), [`ToothSample`](#toothsample), [`USESRSample`](#usesrsample), [`USModel`](#usmodel), [`USeries`](#useries), [`UseriesData`](#useriesdata), [`Value`](#value), [`age_from_dose_rate`](#age_from_dose_rate), [`available_factor_sets`](#available_factor_sets), [`bootstrap_De`](#bootstrap_de), [`combine_ages`](#combine_ages), [`compound`](#compound), [`conversion_factors`](#conversion_factors), [`cosmic_dose_rate`](#cosmic_dose_rate), [`cosmic_history`](#cosmic_history), [`dentine_material`](#dentine_material), [`error_budget`](#error_budget), [`f_test`](#f_test), [`fit_dose_response`](#fit_dose_response), [`fluence_to_dose`](#fluence_to_dose), [`get_language`](#get_language), [`joint_age`](#joint_age), [`language`](#language), [`load_record`](#load_record), [`matrix_dose_rates`](#matrix_dose_rates), [`mixture`](#mixture), [`plan_series`](#plan_series), [`run_batch`](#run_batch), [`save_record`](#save_record), [`sediment_material`](#sediment_material), [`set_language`](#set_language), [`solve_age`](#solve_age), [`water_correction`](#water_correction), [`write_batch_report`](#write_batch_report), [`write_report`](#write_report), [`write_template`](#write_template)

### `AUModel`

*dataclass* `AUModel(n: float = 0.0)`

Accelerating uptake (Shao et al. 2012): the uptake rate changes
linearly with time, `dU/dt = f (1 + n t)`, with t in ka since burial, so

    U(t) = U_m (t + n t²/2) / (T + n T²/2),       n > -2 / T

`n` (1/ka) is the acceleration over the initial rate. `n = 0` is linear
uptake and `n = -1/T` an uptake that has just stopped. Below it the
uranium leaves the tissue from `t = -1/n` on, and leaves its 230Th
behind.

**Members**

- `accumulated(self, T: float, G = None) -> float` — Dose accumulated over `T` per unit present-day dose rate; see
`accumulated`.
- `fraction(self, t, T: float)` — U(t)/U_m at time `t` after burial for a sample of age `T`.
- `leaching_from` *(property)* — Time after burial (ka) at which uranium starts to leave the tissue.
- `mean(self, f, T: float) -> float` — Average of `f(τ)` over the uranium that came in, less that which left.
- `mean_decay(self, lam: float, T: float) -> float` — `mean` of `exp(-lam τ)`, in closed form.

### `AgeMC`

*dataclass* `AgeMC(samples: np.ndarray, nominal: AgeResult, n_failed: int = 0)`

Monte Carlo age distribution.

**Members**

- `interval(self, level: float = 0.68) -> tuple`
- `mean` *(property)*
- `std` *(property)*
- `summary(self) -> str`

### `AgeResult`

*dataclass* `AgeResult(age: float, De: float, components: dict[str, float], accumulated: dict[str, float], unit: str = 'ka')`

An age and the part of each component in the dose; `summary` writes it.

**Members**

- `mean_dose_rate` *(property)* — Time-averaged dose rate De / T (Gy/ka).
- `summary(self) -> str`

### `BetaGeometry`

*dataclass* `BetaGeometry(internal: ValueLike, dentine: ValueLike, external: ValueLike)`

Fractions of infinite-matrix beta dose rate reaching the dated enamel.

- `internal`: enamel self-dose (U inside the enamel layer).
- `dentine`: from U in the adjacent dentine.
- `external`: from the sediment (or cement) on the outer side.

**Members**

- `values(self) -> dict`

### `ClaySample`

*dataclass* `ClaySample(De: ValueLike | None, sediment: Sediment, quartz: ValueLike = 0.0, quartz_radius_um: ValueLike = 0.0, clay: ValueLike | None = None, U_in_clay: ValueLike = 1.0, Th_in_clay: ValueLike = 1.0, radon: ValueLike = 1.0, thoron: ValueLike = 1.0, cosmic: ValueLike = 0.0, gamma: ValueLike | None = None, k_alpha: ValueLike = 1.0, alpha_range_um: float = 20.0, uptake: USModel | None = None, decay: bool = True, factors: str = 'guerin_2011')`

Dating of a clay by its radiation-induced defects.

- `De`: equivalent dose (paleodose), Gy. `None` for the dose rates alone.
- `sediment`: U, Th, K and water of the rock around the clay (`Sediment`; `U_ra226` if ²²⁶Ra was measured apart). Any of them may be a `History`, with dates in ka.
- `quartz`, `quartz_radius_um`: mass fraction of quartz (or other grains without uranium) and mean radius of the grains. With a radius of 0 the grains are taken as fine as the clay and change nothing.
- `clay`: mass fraction of clay; by default all that is not quartz.
- `U_in_clay`, `Th_in_clay`: fraction of the U and Th whose alphas reach the clay.
- `radon`, `thoron`: activity of ²²²Rn and ²²⁰Rn relative to their parents.
- `cosmic`: cosmic dose rate, Gy/ka (negligible for most clays).
- `gamma`: external gamma dose rate, Gy/ka, if measured.
- `k_alpha`: efficiency of the natural alphas relative to the radiation used to measure De; 1 for He⁺ ions. For gamma-irradiated aliquots give a measured value.
- `uptake`: how the uranium of the rock entered (`USModel`, e.g. `LinearUptake()`); `None` if it was there when the clay formed. Its daughters are taken in equilibrium.
- `decay`: the parents were more abundant in the past (see the module).
- `factors`: name of the conversion-factor set.

**Members**

- `age(self) -> AgeResult` — Nominal age, with the central value of every input.
- `age_mc(self, n: int = 5000, seed: int | None = None) -> AgeMC` — Monte Carlo age: every input is sampled from its Gaussian uncertainty.
- `alpha_concentration(self, v: dict[str, float] | None = None) -> float` — Alpha dose rate of the clay over that of the whole rock.
- `components(self, v: dict[str, float] | None = None) -> list[DoseRateComponent]` — Dose rates received by the clay today, and how they were in the past.
- `dose_at(self, T: float) -> AgeResult` — Dose accumulated in `T` ka and the part of each component, without
using De.
- `dose_mc(self, T: ValueLike, n: int = 5000, seed: int | None = None) -> DoseMC` — Monte Carlo of `dose_at`: every input and `T` are sampled.
- `dose_rate(self) -> float` — Total dose rate today, Gy/ka.
- `error_budget(self)` — Share of every input in the uncertainty of the age
(`error_budget`).
- `uranium_range(self, mean: tuple[float, ...] = (0.5, 1.0, 2.0)) -> dict[float, float]` — Ages (ka) if the uranium of the rock had been, on average since the
clay formed, `mean` times that of today.

### `DelayedUptake`

*dataclass* `DelayedUptake(t_uptake: float)`

All U taken up at once `t_uptake` ka before present (none before).

Used by the CSUS-ESR model (Grün 2000), where `t_uptake` is the
closed-system U-series age of the tissue. For a sample older than
`t_uptake` the tissue delivers dose only during its last `t_uptake`.

**Members**

- `accumulated(self, T: float, G = None) -> float`
- `fraction(self, t, T: float)` — U(t)/U_m at time `t` after burial for a sample of age `T`.

### `DoseMC`

*dataclass* `DoseMC(samples: np.ndarray, nominal: AgeResult)`

Monte Carlo distribution of the dose accumulated in a given time.

**Members**

- `interval(self, level: float = 0.68) -> tuple`
- `mean` *(property)*
- `std` *(property)*
- `summary(self) -> str`

### `DoseRateComponent`

*dataclass* `DoseRateComponent(name: str, rate: float, uptake: USModel | None = None, G: Callable[[float], float] | None = None, profile: tuple[Sequence[float], Sequence[float]] | None = None, dose: Callable[[float], float] | None = None)`

One contribution to the total dose rate (Gy/ka).

- `rate`: present-day dose rate the source would deliver in secular equilibrium with its present U content.
- `uptake`: None for a constant source, else a `USModel`.
- `G`: time-integrated activity ratio of incorporated U (`tau -> ∫ D/D_eq`); None means secular equilibrium.
- `profile`: for a constant source whose rate changed in the past, `(breaks, rates)`: piecewise-constant rates in ka before present (see `History`); `rate` is then today's.
- `dose`: the accumulated dose as a function of time (Gy, ka), when none of the above describes it; `rate` is then only informative.

**Members**

- `accumulated(self, T: float) -> float` — Dose (Gy) delivered by this component over `T` ka.

### `DoseResponseResult`

*dataclass* `DoseResponseResult(model: str, params: dict[str, float], errors: dict[str, float], covariance: np.ndarray, dose: np.ndarray, intensity: np.ndarray, sigma: np.ndarray | None, chi2_red: float, r2: float, De_min: float = 0.0)`

Outcome of `fit_dose_response`.

**Members**

- `De` *(property)* — Equivalent dose (same units as the input doses, usually Gy).
- `De_samples(self, n: int, rng: np.random.Generator | None = None) -> np.ndarray` — Draw De from the fit's multivariate-normal parameter distribution.
- `De_sigma` *(property)*
- `predict(self, dose) -> np.ndarray` — Evaluate the fitted curve at the given added doses.
- `residuals(self) -> np.ndarray`
- `summary(self) -> str`

### `EarlyUptake`

`EarlyUptake() -> USModel`

All the uranium in the tissue since the burial (EU, p = -1).

### `ErrorBudget`

*dataclass* `ErrorBudget(age: float, rows: list[BudgetRow], without_sigma: list[str] = <factory>, uptake_range: dict[str, float] | None = None, unit: str = 'ka')`

Result of `error_budget`; `rows` go from the largest share down.

**Members**

- `if_halved(self, *keys: str) -> float` — Age error (ka) if the uncertainty of these inputs were halved.
- `row(self, key: str) -> BudgetRow`
- `scale` *(property)* — From ka to `unit`.
- `sigma` *(property)* — Age error from all the inputs, added in quadrature (ka).
- `summary(self) -> str`
- `uptake_note(self) -> str` — What the ages of `uptake_range` mean, in the current language.
- `uptake_text(self) -> str` — The ages of `uptake_range`, written.

### `History`

*dataclass* `History(values: Sequence[ValueLike], breaks: Sequence[ValueLike] = (), *, gradual: bool = False, break_errors: Sequence[float] | None = None, mid_ratio: Sequence[float] | None = None)`

History of a parameter, in ka before present.

`values[0]` is today's. By default the parameter is constant between
two changes, so `values[0]` holds back to `breaks[0]`, `values[i]` between
`breaks[i-1]` and `breaks[i]`, and the last value before the last
break. With `gradual=True` it goes in a straight line from one value to
the next: `values[i]` is the value at `breaks[i-1]`, and the last one
holds before.

- `breaks`: dates (ka before present), each a number or `(date, error)`.
- `mid_ratio`: for a gradual history that is not straight, the value half-way through each change over the mean of its two ends.

**Members**

- `at(self, t: float) -> float` — Nominal value at `t` ka before present.
- `mean(self, T: float) -> float` — Time-weighted nominal mean over the last `T` ka.
- `nominal(self) -> list[float]`
- `sample(self, rng: np.random.Generator, n: int) -> list[np.ndarray]` — `n` draws of every value, sampled independently.

### `JointAge`

*dataclass* `JointAge(age: float, sigma: float, sigma_own: float, sigma_common: float, names: list[str], ages: np.ndarray, own: np.ndarray, shared: np.ndarray, weights: np.ndarray, chi2: float, p_value: float, extra_scatter: float, common: list[str] = <factory>, unit: str = 'ka')`

Result of `joint_age`. Ages and errors in ka.

**Members**

- `consistent` *(property)* — Whether the own errors explain the scatter (p >= 0.05).
- `departures(self) -> np.ndarray` — Distance of each age from the joint age of the *others*, in units
of their own errors; beyond about 3 the sample deserves a look.
- `dof` *(property)*
- `summary(self) -> str`
- `total` *(property)* — Error of each age, own and shared.

### `LinearUptake`

`LinearUptake() -> USModel`

Uranium that entered steadily, from none to today's (LU, p = 0).

### `Material`

*dataclass* `Material(name: str, fractions: dict)`

Mass fractions of elements (normalised on construction).

**Members**

- `coefficients(self, E: float, scatter_factor: float = 1.0) -> tuple[float, float]` — (μa, μs) in cm²/g at energy E (MeV).
- `key` *(property)* — Identity by composition (two materials with the same name but
different compositions never share cached coefficients).
- `with_water(self, water: float) -> Material` — Add `water` grams of water per gram of dry material.

### `Sediment`

*dataclass* `Sediment(U: ValueLike | History = 0.0, Th: ValueLike | History = 0.0, K: ValueLike | History = 0.0, water: ValueLike | History = 0.0, U_ra226: ValueLike | History | None = None)`

Radionuclide content of a sediment or soil (U, Th in ppm, K in %).

`U_ra226`: 226Ra and its daughters as ppm of U in equilibrium, when it
differs from the 238U content `U` (e.g. from gamma spectrometry, 214Pb
and 214Bi lines vs 234Th and 234mPa). `None` means equilibrium.
`water` (mass of water / dry mass), the contents and `U_ra226` may be a
`History` when they changed during burial; its
first value is the present-day one. `U_ra226=History(...)` describes a
radon loss that was not always the same.

**Members**

- `activities(self) -> dict[str, Value]` — Specific activities (Bq/kg of dry mass) of 238U, 226Ra, 232Th and 40K, today.
- `dose_rate(self, radiation: str, factors: ConversionFactors | None = None, values = None) -> float` — Wet dose rate for one radiation type, with the present-day water and contents.
`values` overrides the inputs (used by the Monte Carlo engine).

### `ToothLayers`

*dataclass* `ToothLayers(enamel_um: ValueLike, dentine_um: ValueLike = 2000.0, cementum_um: ValueLike = 0.0, strip_outer_um: ValueLike = 0.0, strip_inner_um: ValueLike = 0.0, enamel_density: ValueLike = 3.0, dentine_density: ValueLike = 2.82, cementum_density: ValueLike = 2.54, sediment_density: ValueLike = 2.0, sediment_water: float = 0.0, dentine_water: float = 0.0, cementum_water: float = 0.0, enamel: Material = Material(name='hydroxyapatite', fractions={'Ca': 0.39893929409703627, 'P': 0.1849904540450362, 'O': 0.41406351096042854, 'H': 0.0020067408974989397}), dentine: Material = Material(name='dentine', fractions={'Ca': 0.2792575058679254, 'P': 0.12949331783152535, 'O': 0.4306537832343316, 'H': 0.026595393066217624, 'C': 0.10000000000000002, 'N': 0.03400000000000001}), cementum: Material = Material(name='dentine', fractions={'Ca': 0.2792575058679254, 'P': 0.12949331783152535, 'O': 0.4306537832343316, 'H': 0.026595393066217624, 'C': 0.10000000000000002, 'N': 0.03400000000000001}), sediment: Material = Material(name='silica', fractions={'Si': 0.46743671254764246, 'O': 0.5325632874523576}), scatter_factor: float = 1.0, transport: str = 'one-group', radius_mm: ValueLike | None = None, dentine_mineral: ValueLike | None = None, sediment_calcite: ValueLike | None = None)`

Planar tooth geometry for one-group beta attenuation.

Thicknesses in µm, densities in g/cm³, water in g per g of dry material.
The layers are, in order, outer sediment | cementum | enamel | dentine |
inner sediment.
Geometric inputs accept a number, a `(value, sigma)` tuple or a
`Value`; the uncertainties are sampled by
`age_mc`.

- `radius_mm`: radius of curvature of the outer surface of the enamel, for a tooth like a cylinder around the dentine; `None` for plane layers. The betas from the dentine then spread over more enamel and those from the sediment gather in less: their dose changes by the radius of the surface they cross over the mean radius of the enamel. It agrees with Geant4 within 3 % down to 5 mm of radius and within 6 % at 3 mm.
- `dentine_mineral`: mass fraction of mineral in the dentine and cementum (0.7 by default); the rest is collagen and water, two to one.
- `sediment_calcite`: mass fraction of calcite in the dry sediment; the rest is `sediment` (silica by default). Both are for giving the composition with its uncertainty; `dentine`, `cementum` and `sediment` accept any other `Material`.
- `transport`: "one-group" (the theory of ROSY, default) or "geant4", curves simulated with the full beta spectra (`betakernel`). They give a smaller beta dose from dentine and sediment, by some 5-20 %, and a larger one from the enamel's own uranium.

**Members**

- `at(self, **values) -> ToothLayers` — Copy with the given fields set (floats), e.g. one Monte Carlo draw.
- `chain_fraction(self, source: str, chain: str) -> float` — Energy-weighted fraction for a whole decay chain or segment.
- `curvature(self, source: str) -> float` — Factor of the beta dose of `source` for enamel around a cylinder:
radius of the surface that its betas cross over the mean radius of the
dated enamel (1 for plane layers).
- `fraction(self, source: str, E: float) -> float` — Mean dose in the dated enamel per unit infinite-matrix dose of
`source` ('enamel', 'dentine', 'cementum', 'sediment' — both sides —,
'sediment_outer', 'sediment_inner') for energy E, with the one-group method.
- `inputs(self) -> tuple[str, ...]` — Names of the inputs that may carry an uncertainty: the geometry, and
the radius and the composition of the layers where they were given.
- `materials(self) -> dict[str, Material]` — Dry composition of each layer.
- `nominal_values(self) -> dict`

### `ToothSample`

*dataclass* `ToothSample(De: ValueLike | None, enamel_U: ValueLike, dentine_U: ValueLike, sediment: Sediment, beta: BetaGeometry | ToothLayers, cosmic: ValueLike | History, gamma: ValueLike | History | None = None, k_alpha: ValueLike = 0.13 ± 0.02, dentine_water: ValueLike = 0.0, uptake_enamel: USModel = <factory>, uptake_dentine: USModel = <factory>, u234_u238_enamel: ValueLike = 1.0, u234_u238_dentine: ValueLike = 1.0, radon_loss_enamel: ValueLike = 0.0, radon_loss_dentine: ValueLike = 0.0, enamel_water: ValueLike = 0.0, cementum_U: ValueLike = 0.0, cementum_water: ValueLike = 0.0, uptake_cementum: USModel = <factory>, u234_u238_cementum: ValueLike = 1.0, radon_loss_cementum: ValueLike = 0.0, ingrowth: bool = True, partition: dict | None = None, factors: str = 'guerin_2011', sample_geometry: bool = True, alpha_efficiency: str = 'constant', u234_u238_is: str = 'present', alpha_eref: float = 5.3, beta_by_segment: bool = True, alpha_escape: bool = False)`

ESR dating of tooth enamel with the classical component model.

U contents in ppm, doses in Gy, dose rates in Gy/ka and ages in ka.

**Parameters**

- `De`: equivalent dose of the enamel. `None` when only dose rates are wanted: `dose_at` and `dose_mc` work without it.
- `enamel_U`, `dentine_U`: present-day U in each tissue.
- `sediment`: U, Th, K and water content of the surrounding sediment. The water, the contents and the 226Ra may be a `History` (wetter or drier periods, radon that escaped more or less); the sediment beta and gamma dose rates then follow it, and the present-day value is used elsewhere.
- `beta`: either fixed geometry factors (`BetaGeometry`) or a layered geometry (`ToothLayers`), in which case beta attenuation is computed with one-group theory for each emitter and U-series segment (as ROSY does). Uncertainties on the layer thicknesses, stripping and densities are sampled in `age_mc` together with the water contents.
- `gamma`: external gamma dose rate. If None, computed from `sediment` as an infinite matrix (use in-situ measurements when available). A measured value is taken as today's; with a history of the sediment it is rescaled to the water and contents of each period. A `History` is used as given.
- `cosmic`: cosmic dose rate (see `cosmic_dose_rate`), or a `History` of it, e.g. from a burial depth history with `cosmic_history`.
- `k_alpha`: alpha efficiency of enamel. With `alpha_efficiency="energy"` it is the value at `alpha_eref` MeV.
- `alpha_efficiency`: `"constant"` (default, as in DATA) or `"energy"` (as in ROSY): k varies with alpha energy as R(E)/E, so each U-series segment gets its own efficiency (see `alpha`).
- `alpha_eref`: reference alpha energy for `k_alpha` in MeV (ROSY: 5.3).
- `alpha_escape`: account for alpha particles crossing the enamel surfaces (needs a `ToothLayers` geometry; default False, as DATA). Alphas born within their range (14-42 µm) of a surface partly leave the enamel, and those of the dentine, the sediment (or cementum) partly enter it; both are averaged over the enamel left after stripping, emitter by emitter (see `escape_fractions`). The incoming alphas appear as the components "dentine alpha" and "sediment alpha" (or "cementum alpha"). With 20-40 µm stripped on each side the effect vanishes; without stripping it is about R/(8T) per surface (~1 % for 300 µm of enamel).
- `dentine_water`: water content used for the dentine beta contribution.
- `enamel_water`: water content of the enamel (corrects the internal alpha and beta dose rates, Zimmerman coefficients).
cementum_U, cementum_water, uptake_cementum, u234_u238_cementum,
- `radon_loss_cementum`: the same for a cementum layer on the outer side of the enamel (needs a `ToothLayers` geometry with `cementum_um > 0`).
- `uptake_enamel`, `uptake_dentine`: uptake models (EU, LU, US with p).
- `u234_u238_enamel`, `u234_u238_dentine`: 234U/238U activity ratio of each tissue, measured today (`u234_u238_is="present"`, default) or of the incoming uranium (`"initial"`, used by `usesr`).
- `radon_loss_enamel`, `radon_loss_dentine`: fraction of 222Rn escaping each tissue (0 to 1).
- `ingrowth`: model U-series daughter ingrowth after uptake (default). With `False` the tissues are taken in secular equilibrium (warns).
- `partition`: optional custom U-series segment table (see `series`).
- `factors`: name of the conversion-factor set.
- `sample_geometry`: with a `ToothLayers` geometry, recompute the one-group factors for every Monte Carlo draw (default). With `False` they are kept at their nominal values.
- `beta_by_segment`: with a `ToothLayers` geometry, attenuate the beta dose of each U-series segment with its own factor (default, as ROSY). `False` applies one factor for the whole chain to the dose with ingrowth, as the DATA program (Grün 2009) does; for young teeth this lowers the dentine beta dose by up to ~40 % because the hard 234mPa betas dominate before 226Ra grows in.

**Members**

- `age(self) -> AgeResult` — Nominal age with the central value of every input.
- `age_mc(self, n: int = 2000, seed: int | None = None) -> AgeMC` — Monte Carlo age: every input is sampled from its Gaussian uncertainty.
- `components(self, v: dict[str, float] | None = None, uptake_enamel: USModel | None = None, uptake_dentine: USModel | None = None, uptake_cementum: USModel | None = None) -> list[DoseRateComponent]` — Dose-rate components for the input values `v` (nominal if None).
- `dose_at(self, T: float) -> AgeResult` — Dose accumulated in `T` ka and the part of each component,
without using De: the dose rates of a tooth on their own, or the dose
to expect for a known age (e.g. to plan the added doses).
- `dose_mc(self, T: ValueLike, n: int = 2000, seed: int | None = None) -> DoseMC` — Monte Carlo of `dose_at`: every input and `T` are sampled.
- `error_budget(self)` — Share of every input in the uncertainty of the age
(`error_budget`).

### `USESRSample`

*dataclass* `USESRSample(tooth: ToothSample, enamel: UseriesData | None = None, dentine: UseriesData | None = None, cementum: UseriesData | None = None)`

A tooth for US-ESR dating.

`tooth` carries everything except the uptake history (its uptake models
and 234U/238U fields are ignored for tissues with U-series data).

**Members**

- `age(self, model: str = 'US') -> USESRResult` — Nominal age. `model="US"`: US-ESR (uptake parameter p of each
tissue solved with the age, Grün et al. 1988). `model="AU"`: AU-ESR
(Shao et al. 2012), for tissues that lost uranium; `model="US-AU"`
uses it only where no p fits. `model="CSUS"`: CSUS-ESR (Grün 2000), U taken up at once at each tissue's
closed-system U-series age; comparing both shows how much the age
depends on the uptake model.
- `age_mc(self, n: int = 1000, seed: int | None = None, marginal_below: float = 0.8, model: str = 'US') -> USESRMC` — Monte Carlo over all inputs, U-series ratios included.
- `error_budget(self, model: str = 'US')` — Share of every input in the uncertainty of the age
(`error_budget`).

### `USModel`

*dataclass* `USModel(p: float = 0.0)`

Uptake following `(t/T)**(p+1)`; `p=-1` is EU (`EarlyUptake`),
`p=0` is LU (`LinearUptake`).

**Members**

- `accumulated(self, T: float, G = None) -> float` — Dose accumulated over `T` per unit present-day dose rate.
- `fraction(self, t, T: float)` — U(t)/U_m at time `t` after burial for a sample of age `T`.
- `is_early` *(property)*

### `USeries`

*dataclass* `USeries(ratio: float = 1.0, ratio_is: str = 'present', radon_loss: float = 0.0, partition: dict[str, dict[str, float]] | None = None)`

Time-integrated dose of U incorporated in a tissue, per unit of its
equilibrium dose rate, accounting for daughter ingrowth.

**Parameters**

- `ratio`: 234U/238U activity ratio.
- `ratio_is`: `"present"` (measured today, default) or `"initial"`.
- `radon_loss`: fraction of 222Rn escaping the tissue (0 to 1).
- `partition`: segment fractions; default is the bundled table.

`G(radiation)(tau)` returns ∫_0^tau (D(s)/D_eq) ds for U that has been
in the tissue for `tau` ka.

**Members**

- `G(self, radiation: str, weights: dict[str, float] | None = None)` — Time-integrated dose function for one radiation type.
- `initial_ratio(self, tau: float) -> float` — Initial 234U/238U of a U parcel incorporated `tau` ka ago.

### `UseriesData`

*dataclass* `UseriesData(th230_u234: ValueLike, u234_u238: ValueLike)`

Measured U-series activity ratios of one dental tissue.

### `Value`

*dataclass* `Value(value: float, sigma: float = 0.0)`

A measured quantity with a 1-sigma (Gaussian) uncertainty.

**Members**

- `rel` *(property)* — Relative uncertainty sigma/|value| (`inf` if value is 0).
- `sample(self, rng: np.random.Generator, n: int) -> np.ndarray` — Draw `n` Gaussian samples (constant array if `sigma == 0`).

### `age_from_dose_rate`

`age_from_dose_rate(De: ValueLike, dose_rate: ValueLike | Mapping[str, ValueLike], n: int = 5000, seed: int | None = None) -> AgeMC`

Age from a De and a dose rate obtained elsewhere, constant in time.

- `dose_rate`: total dose rate to the enamel (Gy/ka), or its known parts by name, e.g. `{"beta": (0.12, 0.01), "gamma": (0.55, 0.03), "cosmic": (0.21, 0.02)}`. The rates are taken as they are: already attenuated and corrected for water.

The dose rate of a tooth with uranium in its tissues changes with time;
use `ToothSample` for that.

### `available_factor_sets`

`available_factor_sets() -> list`

Names of the sets of conversion factors, for `factors=`.

### `bootstrap_De`

`bootstrap_De(result: DoseResponseResult, n: int = 1000, seed: int | None = None) -> np.ndarray`

Residual bootstrap of De. Returns the array of resampled De values.

### `combine_ages`

`combine_ages(ages: Sequence[ValueLike] | Mapping[str, ValueLike], common_error: float = 0.0) -> JointAge`

Joint age from ages already calculated, e.g. published ones.

- `ages`: `(age, error)` pairs in ka (or `{name: (age, error)}`), each error without the part shared with the others.
- `common_error`: relative error shared by all the ages (0.05 for 5 %).

### `compound`

`compound(name: str, formula: dict) -> Material`

A material from its chemical formula, e.g. `compound("calcite", {"Ca": 1, "C": 1, "O": 3})`.

Elements available: `ELEMENTS` (H, C, N, O, Na, Mg, Al, Si, P, K, Ca, Fe).

### `conversion_factors`

`conversion_factors(key: str = 'guerin_2011') -> ConversionFactors`

Load a published set of conversion factors (see `available_factor_sets`).

### `cosmic_dose_rate`

`cosmic_dose_rate(depth_m: float, density: float, lat_deg: float, lon_deg: float, altitude_m: float, rel_sigma: float = 0.1) -> Value`

Cosmic dose rate after Prescott & Hutton (1994), Gy/ka.

Corrected for altitude and geomagnetic latitude with the F, J, H
factors of Prescott & Stefan (1982). A 10 % relative uncertainty is
assigned by default, as is common practice.

### `cosmic_history`

`cosmic_history(depth_m: History, density: float, lat_deg: float, lon_deg: float, altitude_m: float, rel_sigma: float = 0.1) -> History`

Cosmic dose-rate history from a burial-depth history (m, ka before present).

Each segment gets `cosmic_dose_rate` at its depth, with the
`rel_sigma` uncertainty combined in quadrature with that of the depth
(propagated through the local slope of the depth curve). A gradual burial
(`History(..., gradual=True)`) gives a gradual cosmic history with the
mean dose rate of the depths crossed in each interval.

### `dentine_material`

`dentine_material(mineral: float = 0.7, collagen: float = 0.2, water: float = 0.1, name: str = 'dentine') -> Material`

Dentine (or cementum) as hydroxyapatite + collagen + water by mass.

### `error_budget`

`error_budget(sample, *, model: str = 'US') -> ErrorBudget`

Error budget of a `ToothSample`, a
`ClaySample` or a `USESRSample`
(`model` "US", "AU", "US-AU" or "CSUS").

### `f_test`

`f_test(simple: DoseResponseResult, richer: DoseResponseResult) -> float`

p-value of the F-test between two fits of the same points, `richer`
having more parameters (e.g. "SSE" and "EXPLIN"). A small value (below 0.1
is usual) means that the extra parameters are worth it; otherwise keep the
simple model.

### `fit_dose_response`

`fit_dose_response(dose: Sequence[float], intensity: Sequence[float], model: str = 'SSE', sigma: Sequence[float] | None = None, weighting: str = 'none', p0: Sequence[float] | None = None, max_dose: float | None = None, De_min: float = 0.0, scale_errors: bool = True) -> DoseResponseResult`

Fit an additive-dose curve and return De with its uncertainty.

**Parameters**

- `dose`, `intensity`: Added laboratory dose (0 for the natural aliquot) and ESR intensity.
- `model`: One of `"SSE"`, `"EXPLIN"`, `"DSE"`, `"LIN"`.
- `sigma`: Per-point 1-sigma uncertainty of the intensity. Overrides `weighting`.
- `weighting`: `"none"` (equal weights) or `"1/I^2"` (relative errors, sigma ∝ I), the latter being common practice in ESR dating.
- `p0`: Optional initial guess, in the order of `PARAM_NAMES[model]`.
- `max_dose`: Discard points with added dose above this value (Dmax test).
- `De_min`: Lower bound of De (default 0). Use `-np.inf` to see where the data really extrapolate: a negative De flags an inconsistent series (e.g. weak low-dose points measured too low), which a bound at 0 would hide.
- `scale_errors`: With explicit `sigma`, inflate the covariance by `chi2_red` when it exceeds 1 (Birge ratio), so scatter not explained by the per-point errors (aliquot inhomogeneity, positioning in the cavity) reaches the De uncertainty.

### `fluence_to_dose`

`fluence_to_dose(fluence, energy_MeV: float = 1.5, thickness_um: float = 4.0, density: float = 2.6)`

Dose (Gy) given by an ion beam of `fluence` (ions/cm²) that stops in a
thin deposit: the energy over the mass it crosses.

With the defaults, He⁺ of 1.5 MeV on 4 µm of kaolinite, 10¹² ions/cm²
are 231 kGy.

### `get_language`

`get_language() -> str`

Current language of figures, reports and interface: `"en"` or `"es"`.

### `joint_age`

`joint_age(samples: Sequence | Mapping[str, object], *, common: Collection[str] | None = None, dose_calibration: float = 0.0, model: str | Sequence[str] = 'US', names: Sequence[str] | None = None) -> JointAge`

Joint age of samples of the same event.

- `samples`: `ToothSample`, `USESRSample` or `ClaySample` objects, or `{name: sample}`.
- `common`: keys of the inputs shared by all the samples (see `LABELS`; a prefix such as `"sed_"` takes all that start with it); by default those of the environment that are identical in every sample.
- `dose_calibration`: relative error of the irradiation source used for all the samples (e.g. 0.03), when the errors of De do not include it.
- `model`: "US", "AU", "US-AU" or "CSUS", for US-ESR samples; or one for each sample.

### `language`

`language(lang: str | None) -> Iterator[None]`

Use a language inside a `with` block (`None`: leave it as it is).

### `load_record`

`load_record(path: str | Path)`

Read a sample back from a record (`.json`) or a report (`.html`).

### `matrix_dose_rates`

`matrix_dose_rates(U: float = 0.0, Th: float = 0.0, K: float = 0.0, factors: ConversionFactors | None = None, U_ra226: float | None = None) -> dict[str, float]`

Dry infinite-matrix alpha/beta/gamma dose rates (Gy/ka).

`U` and `Th` in ppm, `K` in %. The Th chain is taken in secular
equilibrium; so is the U chain unless `U_ra226` (226Ra and daughters
expressed as ppm of U in equilibrium, as measured by gamma spectrometry
through 214Pb/214Bi) differs from `U` (238U).

### `mixture`

`mixture(name: str, parts: list[tuple[Material, float]]) -> Material`

Mix materials by mass fraction: `[(material, mass_fraction), ...]`
(fractions are normalised).

### `plan_series`

`plan_series(De: ValueLike, D0: float | None = None, *, model: str = 'SSE', aliquots: int = 10, scatter: float = 0.03, noise: float = 0.0, scans: int = 1, max_dose: float | None = None, linear: float = 0.0, round_doses: bool = True, unit: str = 'Gy') -> SeriesPlan`

Best practical dose series for a De that is only roughly known.

- `De`: the De expected, with its uncertainty: `(150, 50)`.
- `D0`: saturation dose of the material, in the same unit (not for "LIN").
- `aliquots`: number of aliquots, the natural ones included.
- `scatter`: relative scatter between aliquots (0.03: 3 %).
- `noise`: noise of the intensity with one scan over the intensity of the natural aliquot (0.2: the natural has a signal-to-noise of 5).
- `scans`: scans per spectrum.
- `max_dose`: largest dose that can be given; by default 20 times De or three times D0, whichever is smaller.
- `linear`: for "EXPLIN", slope of the linear part over the initial slope of the exponential.
- `unit`: only for the texts (e.g. "kGy" for clays).

### `run_batch`

`run_batch(source: str | Path | Mapping[str, object] | Sequence[Mapping[str, str]], *, n: int = 0, seed: int = 1, progress: Callable[[int, int, str], None] | None = None) -> BatchResult`

Age of every sample of a table.

- `source`: CSV file (or its text), rows as dictionaries, or `{name: sample}`.
- `n`: Monte Carlo draws for the errors. The default, 0, takes the error from the error budget (first order), which takes a tenth of a second per tooth and agrees with the Monte Carlo when the errors are not large.
- `progress`: called as `progress(done, total, name)` before every sample.

### `save_record`

`save_record(sample, path: str | Path, **extra) -> Path`

Write the record of `sample` as JSON.

### `sediment_material`

`sediment_material(quartz: float = 1.0, calcite: float = 0.0, dolomite: float = 0.0, kaolinite: float = 0.0, illite: float = 0.0, feldspar: float = 0.0, iron_oxide: float = 0.0, name: str = 'sediment') -> Material`

Dry sediment from its mineral mass fractions (normalised), e.g.
`sediment_material(quartz=0.6, calcite=0.3, kaolinite=0.1)`; water is
added separately (`ToothLayers.sediment_water`).

### `set_language`

`set_language(lang: str)`

Language of what is drawn or written from now on: "en" or "es".

### `solve_age`

`solve_age(De: float, components: Sequence[DoseRateComponent], t_max: float = 100000.0) -> AgeResult`

Find the age T (ka) such that the accumulated dose equals `De` (Gy).

### `water_correction`

`water_correction(rate: float, water: float, radiation: str) -> float`

Correct a dry dose rate for water content.

`water` is the ratio mass of water / mass of dry material (e.g. 0.15).

### `write_batch_report`

`write_batch_report(path: str | Path, batch, **kw) -> Path`

Report of a table of samples (`run_batch`) as one HTML
- `file`: ages, what their errors come from, the joint age of every level
(`joint=False` leaves it out; a `{level: JointAge}` mapping uses those
given) and the inputs of all the samples, which
`load_records` reads back.

### `write_report`

`write_report(path: str | Path, sample = None, **kw) -> Path`

Write the report of a calculation as one HTML file.

- `sample`: a `ToothSample`, a `USESRSample`, a `ClaySample` or a `Sediment`. With a tooth that has no `De`, give `time`: the report is then of the dose rate.
- `De`, `dose_rate`: instead of a sample, a De and a total dose rate (or its parts by name) obtained elsewhere (`age_from_dose_rate`).
- `time`: burial time (ka) for the dose rates of a tooth without De.
- `dose_response`: the fit that gave De (`fit_dose_response`).
- `aliquots`: `Aliquot` list with the intensity and spectra of each point, for the table of EPR measurements.
- `gamma`: the `GammaResult` of the sediment.
- `mc`: a Monte Carlo result already computed; otherwise `n` draws are made (`n=0`: no Monte Carlo) with `seed`.
- `budget`: an `ErrorBudget`, or `True` / `False` to compute it or leave it out.
- `model`: "US", "AU", "US-AU" or "CSUS", for a `USESRSample`.
- `name`, `site`, `laboratory`, `author`, `notes`: free text for the heading.
- `dose_unit`: unit of the added doses of `dose_response` and `aliquots`: "Gy", or "kGy", the default for clays.
- `lang`: "en" or "es"; by default the current language (`set_language`).

### `write_template`

`write_template(path: str | Path, kind: str = 'both', sep: str = ',') -> Path`

Write `template` to a file.
