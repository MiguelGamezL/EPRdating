"""Language of the figures, the reports and the interface.

    import eprdating
    eprdating.set_language("es")          # from here on, in Spanish

    with eprdating.language("es"):        # or only here
        plot.plot_dose_rate(tooth.age())

English is the default. The texts are written in the code in English and
looked up in :mod:`eprdating._es`; a text without a translation is shown in
English. Results, option values and files keep the same names and format in
every language, so a script does not depend on it.
"""

from __future__ import annotations

from collections.abc import Iterator
from contextlib import contextmanager

from ._es import ES

LANGUAGES = {"en": "English", "es": "Español"}
_TABLES: dict[str, dict[str, str]] = {"en": {}, "es": ES}
_current = "en"


def set_language(lang: str) -> None:
    """Language of what is drawn or written from now on: "en" or "es"."""
    global _current
    if lang not in LANGUAGES:
        raise ValueError(f"unknown language {lang!r}; available: {', '.join(LANGUAGES)}")
    _current = lang


def get_language() -> str:
    """Current language of figures, reports and interface: ``"en"`` or ``"es"``."""
    return _current


@contextmanager
def language(lang: str | None) -> Iterator[None]:
    """Use a language inside a ``with`` block (``None``: leave it as it is)."""
    before = _current
    if lang is not None:
        set_language(lang)
    try:
        yield
    finally:
        set_language(before)


def tr(text: str, /, **values) -> str:
    """``text`` in the current language, with ``{name}`` fields filled in."""
    out = _TABLES[_current].get(text, text)
    return out.format(**values) if values else out


__all__ = ["LANGUAGES", "get_language", "language", "set_language", "tr"]
