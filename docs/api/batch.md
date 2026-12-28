# Tables of samples

`eprdating.batch`

Many samples at once, from a table.

    from eprdating import run_batch, write_template

    write_template("samples.csv")            # a table to fill in, with one example
    r = run_batch("samples.csv")
    print(r.summary())
    r.to_csv("ages.csv")

or from a terminal:

```
python -m eprdating samples.csv -o ages.csv
```

The table is a CSV file with one sample per row and the column names of
`COLUMNS`; the error of a quantity goes in a column with `_err` after
its name. Commas, semicolons or tabs separate the columns, and decimal commas
are understood when the columns are not separated by commas, as spreadsheets in
Spanish save them. Rows that start with `#` are comments. An empty cell takes
the default value of `ToothSample` or
`ClaySample`.

A row with a problem does not stop the others: it is reported in the result.
Samples with the same `level` can be combined with
`joint`.

**Contents:** [`COLUMNS`](#columns), [`BatchResult`](#batchresult), [`BatchRow`](#batchrow), [`read_table`](#read_table), [`run_batch`](#run_batch), [`sample_from_row`](#sample_from_row), [`template`](#template), [`write_template`](#write_template)

### `COLUMNS`

```python
COLUMNS = {'sample': ('name of the sample', '', 'T1', 'K1'), 'level': ('samples of the same level have the same text', '', 'A', ''), 'material': ('tooth (default) or clay', '', 'tooth', 'clay'), 'De': ('equivalent dose', 'Gy', '60', '334000'), 'dose_rate': ('total dose rate, if it is already known', 'Gy/ka',  …
```

### `BatchResult`

*dataclass* `BatchResult(rows: list[BatchRow] = <factory>, method: str = 'budget')`

Result of `run_batch`; iterate over it to get the rows.

**Members**

- `dated` *(property)*
- `joint(self, **kw) -> dict[str, JointAge]` — Joint age of every level with two or more dated samples
(`joint_age`, to which `kw` go).
- `problems` *(property)*
- `summary(self) -> str`
- `table(self) -> list[dict]` — Rows as plain data; ages in ka for every material.
- `to_csv(self, path: str | Path | None = None, sep: str = ',') -> str` — The table as CSV text, also written to `path` (CSV or .xlsx). `sep=";"` uses
decimal commas, for spreadsheets in Spanish.

### `BatchRow`

*dataclass* `BatchRow(name: str, level: str = '', sample: object = None, model: str = 'US', De: Value | None = None, age: float = nan, sigma: float = nan, low: float = nan, high: float = nan, dose_rate: float = nan, main_key: str = '', main_share: float = nan, unit: str = 'ka', problem: str = '')`

Result of one sample. Ages in ka.

**Members**

- `main_source` *(property)* — Name of the input that contributes most to the error.
- `ok` *(property)*

### `read_table`

`read_table(source: str | Path) -> list[dict[str, str]]`

Rows of a CSV file (or of its text, if it has line breaks), as text.

### `run_batch`

`run_batch(source: str | Path | Mapping[str, object] | Sequence[Mapping[str, str]], *, n: int = 0, seed: int = 1, progress: Callable[[int, int, str], None] | None = None) -> BatchResult`

Age of every sample of a table.

- `source`: CSV file (or its text), rows as dictionaries, or `{name: sample}`.
- `n`: Monte Carlo draws for the errors. The default, 0, takes the error from the error budget (first order), which takes a tenth of a second per tooth and agrees with the Monte Carlo when the errors are not large.
- `progress`: called as `progress(done, total, name)` before every sample.

### `sample_from_row`

`sample_from_row(row: Mapping[str, str] | _Row)`

Sample described by a row: a `ToothSample`,
`USESRSample` or `ClaySample`, or
`(De, dose_rate)` when the total dose rate is given.

### `template`

`template(kind: str = 'both', sep: str = ',') -> str`

Text of a table to fill in: the usual columns with one example of a
`"tooth"`, of a `"clay"` or of `"both"`, and their meaning in
comments. `sep=";"` uses decimal commas.

### `write_template`

`write_template(path: str | Path, kind: str = 'both', sep: str = ',') -> Path`

Write `template` to a CSV or Excel (.xlsx) file.
