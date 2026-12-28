"""Columns of numbers in a text file."""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np


def numbers(path: Path, delimiter: str | None = None, skiprows: int = 0) -> np.ndarray:
    """The rows of a text file that are only numbers, headings and ``#`` lines
    left out. Without ``delimiter`` it is found from the file: commas,
    semicolons, tabs or spaces; with the last three the numbers may have a
    decimal comma."""
    raw = path.read_bytes()
    try:
        text = raw.decode("utf-8-sig")
    except UnicodeDecodeError:
        text = raw.decode("latin-1")
    lines = [x for x in (line.partition("#")[0].strip() for line in text.splitlines()[skiprows:]) if x]
    if delimiter is None:
        body = [x for x in lines if x[0] in "+-.0123456789"]  # without the headings
        spaced = [x for x in body if re.search(r"[\d.]\s+[-+.\d]", x)]
        delimiter = next((d for d in ";\t" if any(d in x for x in body)), None)
        if delimiter is None and any("," in x for x in body) and len(spaced) < len(body):
            delimiter = ","
        if delimiter != "," and not any("." in x for x in body):
            lines = [x.replace(",", ".") for x in lines]
    rows = []
    for line in lines:
        try:
            rows.append([float(x) for x in line.split(delimiter) if x.strip()])
        except ValueError:
            continue
    width = max((len(r) for r in rows), default=0)
    rows = [r for r in rows if len(r) == width]
    a = np.array(rows, float).reshape(len(rows), width)
    return a[np.isfinite(a).all(axis=1)]
