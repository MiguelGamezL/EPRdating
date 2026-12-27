# Clays

`eprdating.clay`

EPR dating of clays (kaolinite, dickite, illite).

    from eprdating import ClaySample, Sediment

    clay = ClaySample(De=(334e3, 47e3),                    # Gy
                      sediment=Sediment(U=(11.5, 0.6), Th=(25.3, 1.3), K=0.02))
    print(clay.age().summary())                            # in Ma

Clays keep defects made by natural radiation (in kaolinite the A-centre, g∥ ≈
2.049 and g⊥ ≈ 2.002, stable over geological times), and their age is the
equivalent dose over the dose rate, as for enamel. What changes:

* **The dose is mostly alpha.** The crystals are thinner than the alpha range
  (some 20 µm), so they receive the whole alpha dose of the rock: about nine
  tenths of the total. The aliquots are usually irradiated with He⁺ ions of
  1.5 MeV (`fluence_to_dose`), so the dose is measured directly in
  alpha dose and the alpha efficiency is 1.
* **Quartz grains concentrate the alpha dose.** They bring no uranium, and
  alphas only enter their outer 20 µm: what the rock emits is absorbed by
  the clay and that shell (Allard et al. 2025, appendix 1).
* **Where uranium and thorium are matters.** Those inside grains larger than
  the alpha range (zircon) give no alpha dose to the clay: `U_in_clay` and
  `Th_in_clay` are the fractions that do.
* **Radon.** `radon` is the activity of ²²²Rn (and what follows) relative to
  its parents: 1 in equilibrium, 0 if all of it escapes, above 1 if it
  accumulates. `thoron` is the same for ²²⁰Rn in the thorium chain.
* **Ages are of millions of years.** The parents were more abundant in the past;
  with `decay=True` (default) their decay is taken into account. It is
  negligible for a few Ma and lowers an age of 500 Ma by some 4-15 %.

* **Uranium gained or lost, and water that changed.** By default the rock is a
  closed system. Known changes go in the `Sediment` as
  histories (`Sediment(U=History(...), water=History(...))`, contents as they
  would be measured today); uranium that entered little by little, in
  `uptake`. When nothing fixes that history, `uranium_range`
  gives the ages between two extremes.

Contents are of the whole rock around the clay, per dry mass. Ages are in ka
inside the package and written in Ma.

- `References`: Balan et al. (2005) Geochim. Cosmochim. Acta 69, 2193; Allard et
al. (2018) Chem. Geol. 479, 136; Allard et al. (2025) Am. J. Sci.

**Contents:** [`ALPHA_RANGE_UM`](#alpha_range_um), [`ClaySample`](#claysample), [`fluence_to_dose`](#fluence_to_dose), [`shell_fraction`](#shell_fraction)

### `ALPHA_RANGE_UM`

```python
ALPHA_RANGE_UM = 20.0
```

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

### `fluence_to_dose`

`fluence_to_dose(fluence, energy_MeV: float = 1.5, thickness_um: float = 4.0, density: float = 2.6)`

Dose (Gy) given by an ion beam of `fluence` (ions/cm²) that stops in a
thin deposit: the energy over the mass it crosses.

With the defaults, He⁺ of 1.5 MeV on 4 µm of kaolinite, 10¹² ions/cm²
are 231 kGy.

### `shell_fraction`

`shell_fraction(radius_um: float, range_um: float = 20.0) -> float`

Volume of a sphere within `range_um` of its surface, as a fraction.
