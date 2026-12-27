# Ages

`eprdating.age`

Age calculation: solve ∫_0^T Ḋ(t) dt = De for the age T.

**Generic layer**

`DoseRateComponent` is one contribution to the dose rate with its
present-day (equilibrium) value, an optional uptake model and an optional
U-series ingrowth function. `solve_age` combines any list of them.

**Tooth-enamel layer**

`ToothSample` assembles the usual components of ESR dating of
enamel (internal alpha and beta, beta from dentine and sediment, gamma,
cosmic) and provides a Monte Carlo age with `age_mc`.

**Contents:** [`AgeMC`](#agemc), [`AgeResult`](#ageresult), [`DoseMC`](#dosemc), [`DoseRateComponent`](#doseratecomponent), [`ToothSample`](#toothsample), [`age_from_dose_rate`](#age_from_dose_rate), [`age_result`](#age_result), [`solve_age`](#solve_age)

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

AgeResult(age: 'float', De: 'float', components: 'dict[str, float]', accumulated: 'dict[str, float]', unit: 'str' = 'ka')

**Members**

- `mean_dose_rate` *(property)* — Time-averaged dose rate De / T (Gy/ka).
- `summary(self) -> str`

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

### `ToothSample`

*dataclass* `ToothSample(De: ValueLike | None, enamel_U: ValueLike, dentine_U: ValueLike, sediment: Sediment, beta: BetaGeometry | ToothLayers, cosmic: ValueLike | History, gamma: ValueLike | History | None = None, k_alpha: ValueLike = 0.13 ± 0.02, dentine_water: ValueLike = 0.0, uptake_enamel: USModel = <factory>, uptake_dentine: USModel = <factory>, u234_u238_enamel: ValueLike = 1.0, u234_u238_dentine: ValueLike = 1.0, radon_loss_enamel: ValueLike = 0.0, radon_loss_dentine: ValueLike = 0.0, enamel_water: ValueLike = 0.0, cementum_U: ValueLike = 0.0, cementum_water: ValueLike = 0.0, uptake_cementum: USModel = <factory>, u234_u238_cementum: ValueLike = 1.0, radon_loss_cementum: ValueLike = 0.0, ingrowth: bool = True, partition: dict | None = None, factors: str = 'guerin_2011', sample_geometry: bool = True, alpha_efficiency: str = 'constant', u234_u238_is: str = 'present', alpha_eref: float = 5.3, beta_by_segment: bool = True, alpha_escape: bool = False)`

ESR dating of tooth enamel with the classical component model.

- `Concentrations`: U in ppm. Dose in Gy, dose rates in Gy/ka, ages in ka.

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
- `alpha_escape`: account for alpha particles crossing the enamel surfaces (needs a `ToothLayers` geometry; default False, as DATA). Alphas born within their range (12-40 µm) of a surface partly leave the enamel, and those of the dentine, the sediment (or cementum) partly enter it; both are averaged over the enamel left after stripping, emitter by emitter (see `escape_fractions`). The incoming alphas appear as the components "dentine alpha" and "sediment alpha" (or "cementum alpha"). With 20-40 µm stripped on each side the effect vanishes; without stripping it is about R/(8T) per surface (~1 % for 300 µm of enamel).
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

### `age_from_dose_rate`

`age_from_dose_rate(De: ValueLike, dose_rate: ValueLike | Mapping[str, ValueLike], n: int = 5000, seed: int | None = None) -> AgeMC`

Age from a De and a dose rate obtained elsewhere, constant in time.

- `dose_rate`: total dose rate to the enamel (Gy/ka), or its known parts by name, e.g. `{"beta": (0.12, 0.01), "gamma": (0.55, 0.03), "cosmic": (0.21, 0.02)}`. The rates are taken as they are: already attenuated and corrected for water.

The dose rate of a tooth with uranium in its tissues changes with time;
use `ToothSample` for that.

### `age_result`

`age_result(T: float, De: float, components: Sequence[DoseRateComponent]) -> AgeResult`

Result for an age `T` already found, with the share of each component.

### `solve_age`

`solve_age(De: float, components: Sequence[DoseRateComponent], t_max: float = 100000.0) -> AgeResult`

Find the age T (ka) such that the accumulated dose equals `De` (Gy).
