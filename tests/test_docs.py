"""The documentation says what the package does: its code runs, nothing public is
missing from it and the version is the same everywhere."""

import re
import warnings
from pathlib import Path

import numpy as np
import pytest

import eprdating
from eprdating import plot

ROOT = Path(__file__).resolve().parents[1]
README, GUIDE, FIGURES = (ROOT / f for f in ("README.md", "docs/guide.md", "docs/plotting.md"))
pytestmark = pytest.mark.skipif(not GUIDE.exists(), reason="the documentation is not here")

#: blocks that need files, a notebook or an extra
NOT_RUN = ("...", "%pip", "app(", "read_epr", "files", "fits", "template=", "spectra,", "spectrum", "analyse_files",
           "plot_gamma_lines", "intensity(")


def blocks(path):
    return re.findall(r"```python\n(.*?)```", path.read_text(encoding="utf-8"), re.DOTALL)


@pytest.fixture
def names(monkeypatch, tmp_path):
    """What the examples take as given: a dose series, three teeth and a folder to write in."""
    from eprdating import LinearUptake, Sediment, ToothLayers, ToothSample, fit_dose_response

    monkeypatch.chdir(tmp_path)
    warnings.simplefilter("ignore")
    D = np.array([0, 25, 50, 100, 200, 400, 800, 1600.0])
    I = 100 * (1 - np.exp(-(D + 60) / 1200)) * np.array([1.01, 0.99, 1, 1.01, 0.99, 1, 1.005, 0.995])
    drc = fit_dose_response(D, I, "SSE", sigma=0.01 * I)
    teeth = [ToothSample(De=(d, 3), enamel_U=(0.5, 0.05), dentine_U=(20, 2), cosmic=(0.15, 0.01),
                         sediment=Sediment(U=(2, 0.1), Th=(6, 0.3), K=(1, 0.05), water=(0.1, 0.03)),
                         beta=ToothLayers((1000, 50)), uptake_enamel=LinearUptake(), uptake_dentine=LinearUptake())
             for d in (58, 61, 63)]
    return {"np": np, "plot": plot, "drc": drc, "doses": D, "amplitudes": I, "errors": 0.01 * I, "D": D, "I": I,
            "S": 0.01 * I, "sample": teeth[0], "tooth1": teeth[0], "tooth2": teeth[1], "tooth3": teeth[2]}


@pytest.mark.parametrize("path", [README, GUIDE, FIGURES], ids=lambda p: p.stem)
def test_the_examples_run(path, names, capsys):
    pytest.importorskip("matplotlib").use("Agg")
    if path is FIGURES:
        names |= {n: getattr(eprdating, n) for n in eprdating.__all__}  # the guide has the imports
    ran = 0
    for code in blocks(path):
        if any(x in code for x in NOT_RUN):
            continue
        code = re.sub(r"\bn=(\d{3,})", "n=60", code)  # fewer draws
        if "run_batch(" in code and "write_template" not in code:
            continue
        try:
            exec(compile(code, path.name, "exec"), names)  # noqa: S102
        except Exception as e:
            raise AssertionError(f"{path.name}: {e!r} in\n{code}") from e
        ran += 1
    assert ran >= {"README": 4, "guide": 15, "plotting": 3}[path.stem]
    import matplotlib.pyplot as plt

    plt.close("all")


def test_every_public_name_is_explained():
    text = "".join(p.read_text(encoding="utf-8") for p in (README, GUIDE, FIGURES))
    results = {"AgeMC", "AgeResult", "DoseMC", "DoseRateComponent", "DoseResponseResult", "ErrorBudget", "JointAge"}
    missing = [n for n in eprdating.__all__ if n not in results and not re.search(rf"\b{n}\b", text)]
    assert not missing
    assert not [n for n in plot.__all__ if n.startswith("plot_") and n not in FIGURES.read_text(encoding="utf-8")]


def test_every_module_is_in_the_readme_and_in_the_reference():
    src, readme = ROOT / "src" / "eprdating", README.read_text(encoding="utf-8")
    modules = [f.stem for f in src.glob("*.py") if not f.stem.startswith("_")]
    modules += [f.parent.name for f in src.glob("*/__init__.py") if f.parent.name != "data"]
    assert not [m for m in modules if f"`{m}`" not in readme]
    api = {f.stem for f in (ROOT / "docs" / "api").glob("*.md")}
    nav = (ROOT / "mkdocs.yml").read_text(encoding="utf-8")
    assert not [m for m in modules if m not in ("spectra", "gamma") and m not in api]
    assert not [a for a in api if f"api/{a}.md" not in nav]


def test_every_set_of_factors_is_in_the_guide():
    guide = GUIDE.read_text(encoding="utf-8")
    assert not [k for k in eprdating.available_factor_sets() if f'"{k}"' not in guide]


def test_the_version_is_the_same_everywhere():
    version = re.sub(r"\.dev\d+$", "", eprdating.__version__)
    assert f"**Version {version}**" in README.read_text(encoding="utf-8")
    assert f"in Python, version {version}." in README.read_text(encoding="utf-8")
    assert f"\nversion: {version}\n" in (ROOT / "CITATION.cff").read_text(encoding="utf-8")
    first = re.search(r"^## (\S+)", (ROOT / "CHANGELOG.md").read_text(encoding="utf-8"), re.MULTILINE).group(1)
    assert first == version


def test_links_of_the_documentation():
    """Files and sections that the pages point to exist."""
    def slug(title):
        return re.sub(r"[^\w\- ]", "", title.strip().lower()).replace(" ", "-")

    broken = []
    for page in [README, *(ROOT / "docs").glob("*.md")]:
        for target in re.findall(r"\]\(([^)\s]+)\)", page.read_text(encoding="utf-8")):
            target = target.replace("https://github.com/MiguelGamezL/EPRdating/blob/main/", f"{ROOT}/")
            if target.startswith("http"):
                continue
            name, _, section = target.partition("#")
            file = page if not name else (page.parent / name).resolve()
            if not file.exists():
                broken.append((page.name, target))
            elif section and file.suffix == ".md":
                heads = re.findall(r"^#+ (.*)$", file.read_text(encoding="utf-8"), re.MULTILINE)
                if section not in map(slug, heads):
                    broken.append((page.name, target))
    assert not broken


def test_every_public_function_has_a_docstring():
    import sys
    from dataclasses import is_dataclass
    from importlib import import_module
    from inspect import isclass, isfunction

    sys.path.insert(0, str(ROOT / "tools"))
    pages = import_module("gen_api_docs").PAGES
    missing = []
    for module in (import_module(name) for name, *_ in pages if name != "eprdating.gui"):
        for n in getattr(module, "__all__", []):
            x = getattr(module, n)
            if (isclass(x) or isfunction(x)) and (
                    not x.__doc__ or (is_dataclass(x) and x.__doc__.startswith(f"{n}("))):
                missing.append(f"{module.__name__}.{n}")
    assert not missing
