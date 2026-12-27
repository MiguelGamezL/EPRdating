# Joint age

`eprdating.joint`

Joint age of several samples of the same event.

    from eprdating import joint_age

    j = joint_age([tooth1, tooth2, tooth3])
    print(j.summary())

Averaging ages as if they were independent makes the error too small: teeth
of one level share the sediment analysis, the water content, the cosmic dose
rate or the alpha efficiency, and an error in them moves all the ages
together. Here the error of every age is split with its error budget
(`budget`) into the part that is its own and the part shared
with the others:

* the ages are weighted by their own errors;
* the shared inputs are added to the error of the mean without being
  divided by the number of samples;
* the scatter of the ages is compared with their own errors (chi-square).
  When it is larger than they explain (p < 0.05) the samples may not be of
  the same age, or some error is missing: the extra scatter is estimated and
  added to every age, as in a random-effects (central age) model.

An input is taken as shared when it belongs to the environment or is a
constant of the method (sediment, water, gamma, cosmic, alpha efficiency) and
has the same value and error in every sample: the same measurement. `common`
chooses the inputs by hand.

**Contents:** [`JointAge`](#jointage), [`combine_ages`](#combine_ages), [`joint_age`](#joint_age)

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

### `combine_ages`

`combine_ages(ages: Sequence[ValueLike] | Mapping[str, ValueLike], common_error: float = 0.0) -> JointAge`

Joint age from ages already calculated, e.g. published ones.

- `ages`: `(age, error)` pairs in ka (or `{name: (age, error)}`), each error without the part shared with the others.
- `common_error`: relative error shared by all the ages (0.05 for 5 %).

### `joint_age`

`joint_age(samples: Sequence | Mapping[str, object], *, common: Collection[str] | None = None, dose_calibration: float = 0.0, model: str | Sequence[str] = 'US', names: Sequence[str] | None = None) -> JointAge`

Joint age of samples of the same event.

- `samples`: `ToothSample`, `USESRSample` or `ClaySample` objects, or `{name: sample}`.
- `common`: keys of the inputs shared by all the samples (see `LABELS`; a prefix such as `"sed_"` takes all that start with it); by default those of the environment that are identical in every sample.
- `dose_calibration`: relative error of the irradiation source used for all the samples (e.g. 0.03), when the errors of De do not include it.
- `model`: "US", "AU", "US-AU" or "CSUS", for US-ESR samples; or one for each sample.
