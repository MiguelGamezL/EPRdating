# EPR spectra: JEOL files

`eprdating.spectra.jeol`

JEOL JES-FA / JES-X3 spectra.

One binary file per measurement, often without an extension (`.0`, `.1.2d`
or nothing), little-endian: a header (sizes, field axis), general and
spectrometer parameters as fixed-length strings, accumulation, processing
parameters and the data as 32-bit floats. The layout follows EasySpin's
`eprload_jeol` (S. Stoll, MIT licence), written from JEOL's description.

Each spectrum holds the two lock-in channels. Channel 1 (first harmonic) is
the first-derivative spectrum and the one read by default. A number and its
power of ten are stored apart: a modulation `md2.0` `md-1` is 0.2 mT, an
amplitude `am6.00` `am+3` a gain of 6000.

Files with several spectra (`.2d`: a power or temperature series) are read
with `read_jeol_series`; `read_jeol` takes one of them with
`trace`. The field axis is the one of the file; when a Mn2+ marker was used
to calibrate it, correct the axis before giving the window a g-value.

Checked on the JES-FA200 files of EasySpin's collection
(`tests/validation/test_epr_files_easyspin.py`).

**Contents:** [`is_jeol`](#is_jeol), [`read_jeol`](#read_jeol), [`read_jeol_series`](#read_jeol_series)

### `is_jeol`

`is_jeol(path: str | Path) -> bool`

Whether `path` is a JEOL JES-FA / JES-X3 file (from its header).

### `read_jeol`

`read_jeol(path: str | Path, trace: int | None = None, channel: int = 1) -> Spectrum`

Read one spectrum of a JEOL JES-FA / JES-X3 file.

- `trace`: which spectrum of a series file (from 0); not needed when the file holds one spectrum.
- `channel`: lock-in channel; 1 is the first-derivative spectrum.

### `read_jeol_series`

`read_jeol_series(path: str | Path, channel: int = 1) -> list[Spectrum]`

Every spectrum of a JEOL file (one, or a `.2d` series in which the
microwave power or the temperature changes: `params["series_value"]`,
in `params["series_unit"]`). `channel`: lock-in channel, 1 or 2.
