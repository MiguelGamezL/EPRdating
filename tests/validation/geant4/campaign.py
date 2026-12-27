"""Simulations of the beta attenuation and of the alphas: how they were run and collected.

    python campaign.py decays WORK         # electrons of each emitter
    python campaign.py boundaries WORK     # enamel beside silica and dentine
    python campaign.py teeth WORK          # whole teeth, electrons of one energy
    python campaign.py dosivox WORK        # whole teeth with the DosiVox program
    python campaign.py curved WORK         # teeth that are cylinders instead of planes
    python campaign.py alphas WORK         # alphas in enamel beside enamel, dentine and silica
    python campaign.py collect WORK        # -> results.json

``GEANT4_BUILD`` is the folder where ``CMakeLists.txt`` was compiled and
``DOSIVOX`` a copy of https://github.com/crp2a/DosiVox (GPL-3) whose program
runs. Neither DosiVox nor its spectra are part of this repository. A run that
is already in WORK is not repeated. ``tools/beta_kernels.py WORK/boundaries
WORK/decays`` turns the first two into the curves of the package.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "tools"))

EMITTERS = {  # Z, A, excitation (keV)
    "U-238": (92, 238, 0), "Th-234": (90, 234, 0), "Pa-234m": (91, 234, 73.92), "Pa-234": (91, 234, 0),
    "U-234": (92, 234, 0), "Th-230": (90, 230, 0), "Ra-226": (88, 226, 0), "Pb-214": (82, 214, 0),
    "Bi-214": (83, 214, 0), "Pb-210": (82, 210, 0), "Bi-210": (83, 210, 0), "U-235": (92, 235, 0),
    "Th-231": (90, 231, 0), "Pa-231": (91, 231, 0), "Th-227": (90, 227, 0), "Fr-223": (87, 223, 0),
    "Ra-223": (88, 223, 0), "Rn-219": (86, 219, 0), "Pb-211": (82, 211, 0), "Bi-211": (83, 211, 0),
    "Tl-207": (81, 207, 0), "Ra-228": (88, 228, 0), "Ac-228": (89, 228, 0), "Th-228": (90, 228, 0),
    "Ra-224": (88, 224, 0), "Pb-212": (82, 212, 0), "Bi-212": (83, 212, 0), "Tl-208": (81, 208, 0),
    "K-40": (19, 40, 0)}
E_BOUNDARY = (0.01, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.3)
E_TOOTH = (0.01, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5,
           2.75, 3.0, 3.3)
#: enamel um, dentine um, water of the sediment, sources, electrons per energy
TEETH = [(1000, 2000, 0, "enamel dentine sediment", 100000), (500, 2000, 0, "enamel dentine sediment", 100000),
         (300, 2000, 0, "enamel dentine", 100000), (1000, 500, 0, "dentine sediment", 30000),
         (1000, 2000, 0.2, "sediment", 30000), (2000, 2000, 0, "enamel dentine sediment", 30000)]
RADII = (50, 10, 5, 3)  # mm, outer surface of 1000 um of enamel around a core of dentine; 50 stands for a plane
E_CURVED = (0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1.0, 1.25, 1.5, 2.0, 2.5, 3.3)
E_ALPHA = (4.2, 4.8, 5.3, 5.9, 6.5, 7.7, 8.8)
DOSIVOX_TEETH = (1000, 500)  # enamel um, with 2000 um of dentine
SEGMENTS = ("U238", "U234", "Th230", "Rn222", "U235", "Pa231", "Th", "K")


def program(name: str) -> str:
    return str(Path(os.environ["GEANT4_BUILD"]) / name)


def dentine_file(folder: Path) -> None:
    from eprdating.onegroup import DENTINE

    folder.mkdir(parents=True, exist_ok=True)
    (folder / "dentine.txt").write_text("\n".join(f"{k} {v:.6f}" for k, v in DENTINE.fractions.items()))


def decays(work: Path) -> None:
    out = work / "decays"
    out.mkdir(parents=True, exist_ok=True)
    for name, (z, a, x) in EMITTERS.items():
        if not (out / f"{name}.csv").exists():
            subprocess.run([program("decay_electrons"), str(out / f"{name}.csv"), str(z), str(a), str(x), "200000", "7"],
                           check=True, stdout=subprocess.DEVNULL)


def boundaries(work: Path) -> None:
    out = work / "boundaries"
    dentine_file(out)
    for i, E in enumerate(E_BOUNDARY):
        env = {**os.environ, "STEP": "0.02", **({"FINE": "0.05"} if E <= 0.2 else {})}
        for medium in ("silica", "dentine"):
            for source in ("outside", "enamel"):
                f = out / f"{medium}_{source}_{E}.csv"
                if not f.exists():
                    subprocess.run([program("interface"), "tmp.csv", medium, source, "100000", str(100 + i), str(E)],
                                   check=True, cwd=out, env=env, stdout=subprocess.DEVNULL)
                    (out / "tmp.csv").rename(f)


def teeth(work: Path) -> None:
    out = work / "teeth"
    dentine_file(out)
    for en, de, water, sources, n in TEETH:
        for i, source in enumerate(sources.split()):
            f = out / f"{source}_{en}_{de}_{water}.csv"
            if not f.exists():
                subprocess.run([program("tooth_layers"), "tmp.csv", str(en), str(de), str(water), str(n),
                                str(en + de + i), source, *map(str, E_TOOTH)], check=True, cwd=out,
                               stdout=subprocess.DEVNULL)
                (out / "tmp.csv").rename(f)


def curved(work: Path) -> None:
    out = work / "curved"
    dentine_file(out)
    for r in RADII:
        for source in ("sediment", "dentine", "enamel"):
            f = out / f"{source}_{r}.csv"
            if not f.exists():
                subprocess.run([program("curved_tooth"), "tmp.csv", "1000", str(r), "60000", str(300 + r), source,
                                *map(str, E_CURVED)], check=True, cwd=out, stdout=subprocess.DEVNULL)
                (out / "tmp.csv").rename(f)


def alphas(work: Path) -> None:
    out = work / "alphas"
    dentine_file(out)
    for i, (name, medium, source) in enumerate((("enamel", "apatite", "enamel"), ("silica", "silica", "outside"),
                                                ("dentine", "dentine", "outside"))):
        if not (out / f"{name}.csv").exists():
            subprocess.run([program("alpha_interface"), "tmp.csv", medium, source, "100000", str(11 + i),
                            *map(str, E_ALPHA)], check=True, cwd=out, stdout=subprocess.DEVNULL)
            (out / "tmp.csv").rename(out / f"{name}.csv")


# --------------------------------------------------------------------- DosiVox


def pilot_file(name: str, enamel_um: int, source: str, chain: str, thousands: int) -> str:
    """DosiVox input for sediment | enamel | dentine (2 mm) | sediment: one column of voxels of 200 x 200 mm,
    with the probe of 186 mm of diameter in the middle. Same densities and compositions as ToothLayers."""
    h = min(enamel_um / 1000, 1.0)
    front, live = round(8 / h), round(5 / h)  # 8 mm of sediment on each side, active in the 5 mm next to the tooth
    enamel, dentine = round(enamel_um / 1000 / h), round(2 / h)
    material = [0] * front + [1] * enamel + [2] * dentine + [0] * front
    n = len(material)
    active = []
    for i, m in enumerate(material):
        near = i >= front - live if i < front else i < n - front + live
        active.append(int(m == {"sediment": 0, "enamel": 1, "dentine": 2}[source] and (m != 0 or near)))

    def block(i, label, density, parts):
        return (f"{i}   # material index\n{label}    # material name\n{density}    # dry density (g/cm3)\n"
                f"0   # water content, % of dry mass\n{len(parts)}   # number of components\n"
                f"{' '.join(f'{a} {b}' for a, b in parts)}    # component index, % of dry mass\n### granulometry ###\n"
                "0 0 0 0   # grains\n### diameter in mm, volumetric fraction (%) ###\n\n")

    return (f"{name}        #result file name\n\n{thousands}. 10.  # ( x 1000 ) emitted particles, clock value (%)\n"
            "2 0 0 0  # beta, random directions\n"
            f"{['U', 'Th', 'K'].index(chain) + 1} 0.01   # emitter, cut in range (mm)\n0 0 -1 0  # probe only\n"
            f"{10 * n} 186.  50. 50.  # probe cells, diameter (mm), offset\n1   # new components\n3   # materials\n\n"
            "18 Organic 1.2 4 C 343 N 100 O 363 H 1030\n\n"
            + block(0, "Sediment", 2.0, [(1, 100)]) + block(1, "Enamel", 3.0, [(8, 100)])
            + block(2, "Dentine", 2.82, [(8, 70), (18, 30)])
            + f"1      1      {n}  # voxels\n200.      200.      {h}   # voxel size (mm)\n\n### materials ###\n\n"
            + "".join(f"{m} \n\n" for m in material) + "### activity ###\n\n" + "".join(f"{a}\n\n" for a in active))


def dosivox(work: Path) -> None:
    home = Path(os.environ["DOSIVOX"]).resolve()
    for en in DOSIVOX_TEETH:
        for chain in ("U", "Th", "K"):
            for source, thousands in (("dentine", 1500), ("sediment", 3000), ("enamel", 600)):
                name = f"{source[:3]}_{chain}_{en}"
                run = work / "dosivox" / name
                if (run / "results" / f"{name}_Probe").exists():
                    continue
                (run / "results" / "DoseMapping").mkdir(parents=True, exist_ok=True)
                shutil.copytree(home / "data" / "spectra", run / "data" / "spectra", dirs_exist_ok=True)
                shutil.copy(home / "data" / "Basic_Materials_List.txt", run / "data")
                for m in home.glob("*.mac"):
                    shutil.copy(m, run)
                (run / "data" / name).write_text(pilot_file(name, en, source, chain, thousands))
                subprocess.run([str(home / "build" / "DosiVox")], input=name + "\n", text=True, cwd=run, check=True,
                               stdout=subprocess.DEVNULL)


# --------------------------------------------------------------------- results


def alpha_exchange(work: Path) -> list[dict]:
    """Alpha dose lost by the enamel through a surface, or received from beyond it, integrated over the depth: um of
    enamel at the full dose of the source. By the length of the tracks and by the energy."""
    out = []
    for source in ("enamel", "silica", "dentine"):
        rows = [ln.split(",") for ln in (work / "alphas" / f"{source}.csv").read_text().splitlines()]
        for E in E_ALPHA:
            row = {"energy_MeV": E, "source": source}
            for r in rows:
                if float(r[1]) == E:
                    y = np.array([float(x) for x in r[4:]])
                    row["range_um"] = float(f"{float(r[2]):.4g}")
                    if source == "enamel":  # what is missing to the dose deep inside
                        y = 1 - y / y[int(2 * float(r[2])) + 4:].mean()
                    row[f"{r[0]}_um"] = float(f"{0.5 * y.sum():.3g}")
            out.append(row)
    return out


def tooth_fractions(work: Path, spec: tuple, source: str) -> dict:
    en, de, water, _, _ = spec
    return fractions_of(work, np.loadtxt(work / "teeth" / f"{source}_{en}_{de}_{water}.csv", delimiter=",", skiprows=1),
                        en, source)


def fractions_of(work: Path, r: np.ndarray, en: float, source: str, radius: float | None = None) -> dict:
    """Mean dose in the enamel over the infinite-matrix dose, for every segment and for 0 and 50 um removed on each side."""
    from beta_kernels import fold, spectrum

    from eprdating.onegroup import K40_EMITTERS, TH232_EMITTERS, U235_EMITTERS, U238_EMITTERS

    E, z = np.unique(r[:, 0]), np.unique(r[:, 1])
    dose = r[:, 2].reshape(E.size, z.size)
    out = {}
    for strip in (0, 50):
        inside = (z > strip) & (z < en - strip)
        volume = np.ones(z.size) if radius is None else radius - z  # of each layer, z from the outer surface
        F = (dose * volume)[:, inside].sum(axis=1) / volume[inside].sum()
        at0 = 1.0 if source == "enamel" else 0.0
        response = lambda e, x, F=F, at0=at0: np.interp(e, np.r_[0, E], np.r_[at0, F])
        out[str(strip)] = {}
        for seg, emitters in {**U238_EMITTERS, **U235_EMITTERS, "Th": TH232_EMITTERS, "K": K40_EMITTERS}.items():
            total = sum(e.weight for e in emitters)
            f = sum(e.weight * fold(response, spectrum(work / "decays", e), None) for e in emitters) / total
            out[str(strip)][seg] = float(f"{f:.4g}")
    return out


def dosivox_fraction(work: Path, name: str) -> float:
    rows = [ln.split() for ln in (work / "dosivox" / name / "results" / f"{name}_Probe").read_text().splitlines()[1:]]
    layer = {"den": "Dentine", "sed": "Sediment", "ena": "Enamel"}[name[:3]]
    emitted = np.mean([float(r[-2]) for r in rows if r[2] == layer and float(r[-2]) > 0])
    return float(f"{np.mean([float(r[-1]) for r in rows if r[2] == 'Enamel']) / emitted:.4g}")


def collect(work: Path) -> None:
    out = {
        "about": "Mean beta dose in the enamel over the infinite-matrix dose of the source. teeth: Geant4 11.3.2 "
                 "(option 4 of the standard electromagnetic physics) with its decay data; removed: um taken off each "
                 "side. dosivox: the DosiVox program (Geant4 10.1) with its own beta spectra, 2000 um of dentine.",
        "curved": "the same, for cylinders: 1000 um of enamel around a core of dentine; radius of the outer surface.",
        "alphas": "um of enamel at the full alpha dose of the source that are lost through a surface (source: enamel) "
                  "or received from beyond it, by the length of the tracks and by the energy."}
    tables = {"teeth": [], "dosivox": [], "curved_teeth": [], "alpha_exchange": []}
    for spec in TEETH:
        for source in spec[3].split():
            if (work / "teeth" / f"{source}_{spec[0]}_{spec[1]}_{spec[2]}.csv").exists():
                for strip, f in tooth_fractions(work, spec, source).items():
                    tables["teeth"].append({"enamel_um": spec[0], "dentine_um": spec[1], "sediment_water": spec[2],
                                         "removed_um": int(strip), "source": source, "fraction": f})
    for en in DOSIVOX_TEETH:
        for s in ("enamel", "dentine", "sediment"):
            f = {c: dosivox_fraction(work, f"{s[:3]}_{c}_{en}") for c in ("U", "Th", "K")
                 if (work / "dosivox" / f"{s[:3]}_{c}_{en}" / "results" / f"{s[:3]}_{c}_{en}_Probe").exists()}
            if f:
                tables["dosivox"].append({"enamel_um": en, "source": s, "fraction": f})
    for r in RADII:
        for source in ("enamel", "dentine", "sediment"):
            data = np.loadtxt(work / "curved" / f"{source}_{r}.csv", delimiter=",", skiprows=1)
            for strip, f in fractions_of(work, data, 1000, source, 1000.0 * r).items():
                tables["curved_teeth"].append({"radius_mm": r, "removed_um": int(strip), "source": source, "fraction": f})
    tables["alpha_exchange"] = alpha_exchange(work)
    text = ",\n".join([f' "{k}": {json.dumps(v)}' for k, v in out.items()]
                      + [f' "{k}": [\n' + ",\n".join("  " + json.dumps(r) for r in v) + "\n ]" for k, v in tables.items()])
    (HERE / "results.json").write_text("{\n" + text + "\n}\n", encoding="utf-8")
    print({k: len(v) for k, v in tables.items()})


if __name__ == "__main__":
    {"decays": decays, "boundaries": boundaries, "teeth": teeth, "dosivox": dosivox, "curved": curved,
     "alphas": alphas, "collect": collect}[sys.argv[1]](
        Path(sys.argv[2]).resolve())
