# Uranium uptake

`eprdating.uptake`

Uranium-uptake models for dental tissues.

The US model (Grün et al. 1988) describes the U content of a tissue at time
`t` after burial (`0 <= t <= T`, with `T` the age) as

    U(t) = U_m * (t / T) ** (p + 1),       p >= -1

where `U_m` is the U concentration measured today. Special cases:

* `p = -1`  early uptake (EU): all U present since burial.
* `p =  0`  linear uptake (LU).
* `p >  0`  increasingly recent uptake.

The AU model (`AUModel`, Shao et al. 2012) also admits uranium that
leaves the tissue.

Uptake only affects the *U-derived* dose-rate contributions of the tissue
(alpha and beta of enamel, beta of dentine); sediment gamma and cosmic
contributions are taken as constant.

**Contents:** [`AUModel`](#aumodel), [`DelayedUptake`](#delayeduptake), [`EarlyUptake`](#earlyuptake), [`LinearUptake`](#linearuptake), [`USModel`](#usmodel)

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

### `DelayedUptake`

*dataclass* `DelayedUptake(t_uptake: float)`

All U taken up at once `t_uptake` ka before present (none before).

Used by the CSUS-ESR model (Grün 2000), where `t_uptake` is the
closed-system U-series age of the tissue. For a sample older than
`t_uptake` the tissue delivers dose only during its last `t_uptake`.

**Members**

- `accumulated(self, T: float, G = None) -> float`
- `fraction(self, t, T: float)` — U(t)/U_m at time `t` after burial for a sample of age `T`.

### `EarlyUptake`

`EarlyUptake() -> USModel`

All the uranium in the tissue since the burial (EU, p = -1).

### `LinearUptake`

`LinearUptake() -> USModel`

Uranium that entered steadily, from none to today's (LU, p = 0).

### `USModel`

*dataclass* `USModel(p: float = 0.0)`

Uptake following `(t/T)**(p+1)`; `p=-1` is EU (`EarlyUptake`),
`p=0` is LU (`LinearUptake`).

**Members**

- `accumulated(self, T: float, G = None) -> float` — Dose accumulated over `T` per unit present-day dose rate.
- `fraction(self, t, T: float)` — U(t)/U_m at time `t` after burial for a sample of age `T`.
- `is_early` *(property)*
