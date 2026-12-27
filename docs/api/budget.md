# Error budget

`eprdating.budget`

Error budget: how much each input contributes to the uncertainty of an age.

Every input with an uncertainty is moved by ±1σ, one at a time, and the age
is solved again. Half the difference is the age error that input alone
causes, and the errors add in quadrature. The share of an input is its part
of the sum of squares: it says what is worth measuring better.

    budget = tooth.error_budget()
    print(budget.summary())
    budget.if_halved("dentine_U")     # age error if that uncertainty were halved

This is the first-order propagation. It agrees with the Monte Carlo error
when the age responds almost linearly to each input; `age_mc`
remains the error to report. Two things are not in the budget: inputs given
without an uncertainty (listed in `without_sigma`) and the uptake model,
which is a choice, not a measurement (`uptake_range` gives the EU and LU
ages; for clays, those with a mean uranium of half and twice today's).

**Contents:** [`LABELS`](#labels), [`BudgetRow`](#budgetrow), [`ErrorBudget`](#errorbudget), [`error_budget`](#error_budget), [`label_of`](#label_of)

### `LABELS`

```python
LABELS = {'De': ('Equivalent dose', 'Gy'), 'enamel_U': ('Enamel U', 'µg/g'), 'dentine_U': ('Dentine U', 'µg/g'), 'cementum_U': ('Cementum U', 'µg/g'), 'k_alpha': ('Alpha efficiency k', ''), 'enamel_water': ('Enamel water', ''), 'dentine_water': ('Dentine water', ''), 'cementum_water': ('Cementum water', ''), …
```

### `BudgetRow`

*dataclass* `BudgetRow(key: str, value: float, sigma: float, effect: float, share: float, one_sided: bool = False)`

One input: its value ± sigma and the age error it causes (ka).

**Members**

- `label` *(property)*
- `unit` *(property)*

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

### `error_budget`

`error_budget(sample, *, model: str = 'US') -> ErrorBudget`

Error budget of a `ToothSample`, a
`ClaySample` or a `USESRSample`
(`model` "US", "AU", "US-AU" or "CSUS").

### `label_of`

`label_of(key: str) -> tuple[str, str]`

Label and unit of an input key, in the current language
(`sed_water#1` is the second value of a history).
