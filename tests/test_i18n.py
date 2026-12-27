"""Every text shown has a Spanish translation with the same fields."""

import ast
import importlib.util
import re
from pathlib import Path

import pytest

import eprdating
from eprdating import language
from eprdating._es import ES
from eprdating.batch import COLUMNS
from eprdating.budget import LABELS
from eprdating.i18n import tr
from eprdating.report import METHOD_NAMES

SRC = Path(eprdating.__file__).parent
#: functions that show their first text argument
SHOWN = {"tr", "T", "html", "field", "value_field", "card", "hint", "button", "checkbox", "More", "v", "_uptake_field",
         "_pair"}


def _texts():
    """Literal texts given to those functions in the source."""
    for path in sorted(SRC.rglob("*.py")):
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if isinstance(node, ast.Call) and getattr(node.func, "id", getattr(node.func, "attr", "")) in SHOWN:
                text = next((a.value for a in node.args if isinstance(a, ast.Constant) and isinstance(a.value, str)),
                            None)
                if text and not text.startswith("<"):
                    yield path.name, text


def test_all_texts_are_translated():
    missing = sorted({f"{f}: {t}" for f, t in _texts() if t not in ES})
    tables = [t for t, _ in LABELS.values()] + list(METHOD_NAMES.values()) + [c[0] for c in COLUMNS.values()]
    if importlib.util.find_spec("ipywidgets"):
        from eprdating.gui.de import METHOD_LABELS, MODEL_NAMES
        from eprdating.gui.gamma import REFERENCE_LABELS

        tables += [*METHOD_LABELS.values(), *MODEL_NAMES.values(), *REFERENCE_LABELS.values()]
    missing += [t for t in tables if t not in ES]
    assert not missing, "\n".join(missing)


@pytest.mark.parametrize("text", sorted(ES))
def test_fields_agree(text):
    fields = lambda s: sorted(re.findall(r"{(\w+)", s))
    assert fields(text) == fields(ES[text])


def test_unknown_text_is_shown_as_it_is():
    with language("es"):
        assert tr("not in the table") == "not in the table"
        assert tr("{n} others", n=3) == "otros 3"
    assert tr("{n} others", n=3) == "3 others"
