# Plan of a dose series

`eprdating.plan`

Planning a dose series: which doses, how many aliquots, how many scans.

    from eprdating import plan_series

    p = plan_series(De=(150, 50), D0=1500, aliquots=12)
    print(p.summary())
    p.doses                        # added dose of every aliquot

The error of De that a series would give is calculated before measuring it,
from the Fisher information of the dose-response fit (the smallest error an
unbiased fit can have with those points). Two things make a point uncertain:

* `scatter`: the relative scatter between aliquots (mass, filling, position
  in the cavity, the dose given), which more scans do not reduce;
* `noise`: the noise of the spectrum with one scan, relative to the intensity
  of the natural aliquot, which falls with the square root of the scans.

The doses are searched among practical series (some repeats of the natural
aliquot, the rest spread up to a maximum dose) and the best one is compared
with the theoretical optimum. De is not known before measuring, so it is given
with its uncertainty and the series is the best on average over that range.
`simulate` checks a plan by fitting simulated series.

**Contents:** [`SeriesPlan`](#seriesplan), [`expected_De_error`](#expected_de_error), [`plan_from_pilot`](#plan_from_pilot), [`plan_series`](#plan_series), [`useful_De_error`](#useful_de_error), [`with_doses`](#with_doses)

### `SeriesPlan`

*dataclass* `SeriesPlan(doses: np.ndarray, De: float, De_sigma: float, De_range: tuple[float, float], worst: float, D0: float | None, model: str, scatter: float, noise: float, scans: int, linear: float = 0.0, optimum: float = nan, unit: str = 'Gy', alternatives: list[dict] = <factory>)`

A dose series and the error of De expected from it.

**Members**

- `aliquots_for(self, target: float) -> int` — Aliquots needed for a relative error `target` of De.
- `error(self, *, aliquots: int | None = None, scans: int | None = None, scatter: float | None = None) -> float` — Expected error of De with more aliquots (the same doses, repeated in
proportion), other scans or another scatter.
- `levels` *(property)* — `(added dose, aliquots with it)`.
- `limited_by` *(property)* — "noise" or "scatter": what the error of De comes from mostly.
- `relative` *(property)*
- `simulate(self, n: int = 300, seed: int | None = None) -> dict[str, float]` — Fit `n` simulated series: mean and scatter of De, and the share of
series in which the fit failed or gave a De of 0 or more than ten times the true one.
- `summary(self) -> str`

### `expected_De_error`

`expected_De_error(doses: Sequence[float], De: float, D0: float | None = None, *, model: str = 'SSE', scatter: float = 0.03, noise: float = 0.0, scans: int = 1, linear: float = 0.0) -> float`

1-sigma error of De expected from a series with these added doses
(`inf` when the doses cannot fix all the parameters).

### `plan_from_pilot`

`plan_from_pilot(fit: DoseResponseResult, *, aliquots: int = 10, scans: int = 1, pilot_scans: int = 1, **kw) -> SeriesPlan`

Plan the next series from a first one: De, D0, noise and scatter are
taken from its fit. Without the measured errors of the points (`sigma`)
noise and scatter cannot be told apart, and all of it is taken as scatter.

- `pilot_scans`: scans of the pilot spectra; scans : scans planned.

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

### `useful_De_error`

`useful_De_error(budget, share: float = 0.2) -> float`

Error of De (Gy) below which measuring it better hardly improves the age:
the one that makes `share` (20 %) of the variance of the age, the rest
being that of the other inputs. `budget`: `sample.error_budget()`.

### `with_doses`

`with_doses(plan: SeriesPlan, doses: Sequence[float]) -> SeriesPlan`

The same assumptions with another series, to compare your own doses.
