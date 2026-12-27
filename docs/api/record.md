# Records

`eprdating.record`

- `Records`: every input of a calculation in a file that can be read back.

    from eprdating import load_record, save_record

    save_record(tooth, "S1.json")          # or a USESRSample, a Sediment…
    load_record("S1.json").age()           # the same sample, the same age

The reports of `report` carry the same record, so
`load_record("report.html")` also gives the sample back. All fields are
written, defaults included: a record keeps its meaning if a default changes
in a later version. Records hold data only; reading one runs no code.

**Contents:** [`from_record`](#from_record), [`load_record`](#load_record), [`load_records`](#load_records), [`save_record`](#save_record), [`to_record`](#to_record)

### `from_record`

`from_record(record: dict)`

The object stored by `to_record`.

### `load_record`

`load_record(path: str | Path)`

Read a sample back from a record (`.json`) or a report (`.html`).

### `load_records`

`load_records(path: str | Path) -> dict[str, object]`

All the samples of a report made with
`write_batch_report`, by name.

### `save_record`

`save_record(sample, path: str | Path, **extra) -> Path`

Write the record of `sample` as JSON.

### `to_record`

`to_record(sample, **extra) -> dict`

`sample` as plain data (JSON types); `extra` entries are added.
