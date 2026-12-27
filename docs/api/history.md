# Environmental histories

`eprdating.history`

Histories of environmental parameters: values that changed during burial.

The burial environment of a sample need not stay as it is today: a wetter
period raises the sediment water and lowers the external dose rate, erosion
or deposition changes the overburden and so the cosmic dose rate, and radon
escapes more or less. A `History` gives one parameter from the present
backwards in time, in ka before present:

```
# 10 % water today and back to 12 ± 2 ka, 25 % from there to 60 ka, 15 % before
water = History([(0.10, 0.03), (0.25, 0.05), (0.15, 0.05)], breaks=[(12, 2), 60])

# 10 % today, rising steadily to 25 % at 12 ka and falling to 15 % at 60 ka
water = History([(0.10, 0.03), (0.25, 0.05), (0.15, 0.05)], breaks=[(12, 2), 60], gradual=True)
```

The last value holds back to any age. In the Monte Carlo every value and every
date with an error is sampled independently; two histories that change at the
same date (same value and error) share it, as the effects of one event do.

Histories are accepted for the contents and water of the
`Sediment`, its 226Ra (`U_ra226`: radon that escaped more
or less in the past) and the cosmic and gamma dose rates of a
`ToothSample`, and for the sediment of a
`ClaySample`. `cosmic_history`
turns a burial-depth history into a cosmic dose-rate history. The dental
tissues keep their present-day water.

**Contents:** [`Environment`](#environment), [`History`](#history), [`integrate`](#integrate)

### `Environment`

*class* `Environment(inputs: Mapping[str, ValueLike | History | None])`

Inputs of a sample that may be histories, by key.

In the value dicts of a sample a history of key `k` gives `k#i` for
each of its values, `k` for today's, and `change#j` for the dates.

**Members**

- `nominal(self) -> dict[str, float]`
- `profile(self, v: Mapping[str, float], keys: Sequence[str], rate: Callable[[dict[str, float]], float]) -> tuple[tuple[float, ...], list[float]]` — `(breaks, rates)` of a dose rate that depends on the inputs
`keys`, following their histories. `rate` gets the values of
`keys` at one moment.
- `sample(self, rng: np.random.Generator, n: int) -> dict[str, np.ndarray]`
- `sigmas(self) -> dict[str, float]`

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

### `integrate`

`integrate(breaks: Sequence[float], rates: Sequence[float], T: float, G: Callable[[float], float] | None = None) -> float`

∫_0^T of a piecewise-constant function (`rates` between `breaks`),
weighted in time by the derivative of `G` if given.
