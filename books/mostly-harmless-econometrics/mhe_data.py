"""Load the datasets of *Mostly Harmless Econometrics* from the authors' archives.

Angrist posts the book's data in two places on economics.mit.edu: the
`MHE Data Archive <https://economics.mit.edu/people/faculty/josh-angrist/mhe-data-archive>`_
(data from other authors' papers) and the
`Angrist Data Archive <https://economics.mit.edu/people/faculty/josh-angrist/angrist-data-archive>`_
(his own papers). Autor (2003) is in David Autor's archive.
``read_data("webstar.dta")`` downloads the file (or the zip that holds it)
once, keeps a copy under ``~/.cache/mhe-data`` (override with ``MHE_CACHE``)
and returns it as a DataFrame. Value labels and dates are not converted.

The text files are read with the variable names of the authors' programs:
``asciiqob.txt`` (Angrist and Krueger 1991), ``public.dat`` (Card and Krueger
1994), ``tn8992.dat`` (Card 1992) and ``jtpa.raw`` (Abadie, Angrist and
Imbens 2002).

Run ``python mhe_data.py`` once before the Stata do-files: it puts every
file in the cache, where ``stata/*.do`` look for them, together with the
``moulton``/``brl`` ado files and ``mmoulton_post.do`` that the authors'
code calls, and the simulated data of Figures 6.1.1 and Table 8.1.1 (drawn
once with a fixed seed, so that both programs use the same numbers).
"""

from __future__ import annotations

import os
import time
import urllib.request
import zipfile
from pathlib import Path

import pandas as pd

MIT = "https://economics.mit.edu/sites/default/files/"
CACHE = Path(os.environ.get("MHE_CACHE", Path.home() / ".cache" / "mhe-data"))

# file -> (url, member of the zip or None when the url is the file itself)
SOURCES = {
    # MHE Data Archive
    "nhis_13.dta": (MIT + "inline-files/nhis_13.dta", None),
    "webstar.dta": (MIT + "inline-files/webstar.dta", None),
    "nswre74.dta": (MIT + "inline-files/nswre74.dta", None),
    "cps1re74.dta": (MIT + "inline-files/cps1re74.dta", None),
    "cps3re74.dta": (MIT + "inline-files/cps3re74.dta", None),
    "graderep.dta": (MIT + "inline-files/graderep.dta", None),
    "public.dat": (MIT + "inline-files/njmin.zip", "public.dat"),
    "tn8992.dat": (MIT + "inline-files/chapt4.zip", "tn8992.dat"),
    "individ_final.dta": (MIT + "inline-files/Lee2008%20%281%29.zip", "Lee2008/individ_final.dta"),
    "moulton.ado": (MIT + "inline-files/BRL_Moulton.zip", "moulton.ado"),
    "brl.ado": (MIT + "inline-files/BRL_Moulton.zip", "brl.ado"),
    # Angrist Data Archive
    "asciiqob.txt": (MIT + "publications/asciiqob.zip", "asciiqob.txt"),
    "final4.dta": (MIT + "inline-files/final4.dta", None),
    "final5.dta": (MIT + "inline-files/final5.dta", None),
    "mmoulton_post.do": (MIT + "inline-files/mmoulton_post.do", None),
    "census80.dta": (MIT + "publications/angcherfer06.zip", "Data/census80.dta"),
    "census90.dta": (MIT + "publications/angcherfer06.zip", "Data/census90.dta"),
    "census00.dta": (MIT + "publications/angcherfer06.zip", "Data/census00.dta"),
    "jtpa.raw": (MIT + "publications/jtpa.raw", None),
    # David Autor's data archive (Autor 2003, Table 7)
    "autor-jole-2003.dta": (
        "https://www.dropbox.com/s/m6o0704ohzwep4s/outsourcingatwill_table7.zip?dl=1",
        "table7/autor-jole-2003.dta",
    ),
}

# Variable names used by the authors' programs for the text files
NAMES = {
    "asciiqob.txt": ["lwklywge", "educ", "yob", "qob", "pob"],
    "public.dat": [
        "SHEET", "CHAIN", "CO_OWNED", "STATE", "SOUTHJ", "CENTRALJ", "NORTHJ", "PA1", "PA2",
        "SHORE", "NCALLS", "EMPFT", "EMPPT", "NMGRS", "WAGE_ST", "INCTIME", "FIRSTINC", "BONUS",
        "PCTAFF", "MEALS", "OPEN", "HRSOPEN", "PSODA", "PFRY", "PENTREE", "NREGS", "NREGS11",
        "TYPE2", "STATUS2", "DATE2", "NCALLS2", "EMPFT2", "EMPPT2", "NMGRS2", "WAGE_ST2",
        "INCTIME2", "FIRSTIN2", "SPECIAL2", "MEALS2", "OPEN2R", "HRSOPEN2", "PSODA2", "PFRY2",
        "PENTREE2", "NREGS2", "NREGS112",
    ],
    # columns as in Abadie, Angrist and Imbens' qeffectsfinal.m
    "jtpa.raw": [
        "id", "earnings", "assignmt", "training", "male", "hsorged", "black", "hispanic",
        "married", "wkless13", "afdc", "age2225", "age2629", "age3035", "age3644", "age4554",
        "class_tr", "ojt_jsa", "f2sms",
    ],
}
# tn8992.dat: state name in columns 1-9, then these numbers (xstate.sas)
TN8992 = (
    ["fips"]
    + [f"temp{y}" for y in range(86, 93)]
    + [f"emp{y}" for y in range(86, 93)]
    + [f"ur{y}" for y in range(86, 93)]
    + ["submin89", "atmin89", "affect1", "affect2", "submin92", "atmin92",
       "lwage89", "lwage92", "std89", "std92", "lwmen89", "lwmen92", "n_89"]
)


def _download(url: str, path: Path, tries: int = 4) -> None:
    """Download to a temporary name first, so an interrupted transfer leaves no file."""
    tmp = path.with_name(path.name + ".part")
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=300) as r, open(tmp, "wb") as f:
                while chunk := r.read(1 << 20):
                    f.write(chunk)
            tmp.replace(path)
            return
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(2 * (attempt + 1))


def fetch(name: str) -> Path:
    """Download ``name`` into the cache once and return its path."""
    CACHE.mkdir(parents=True, exist_ok=True)
    path = CACHE / name
    if path.exists():
        return path
    url, member = SOURCES[name]
    if member is None:
        _download(url, path)
        return path
    zpath = CACHE / "zips" / (Path(url.split("?")[0]).name.replace("%20", "_").replace("%28", "").replace("%29", ""))
    if not zpath.exists():
        zpath.parent.mkdir(parents=True, exist_ok=True)
        _download(url, zpath)
    path.write_bytes(zipfile.ZipFile(zpath).read(member))
    return path


def tn8992_csv() -> Path:
    """Card (1992) state data as a CSV, so Stata and Python read identical numbers."""
    out = CACHE / "tn8992.csv"
    if not out.exists():
        rows = []
        for line in fetch("tn8992.dat").read_text().splitlines():
            if line.strip():
                rows.append([line[:9].strip()] + [float("nan") if v == "." else float(v) for v in line[9:].split()])
        pd.DataFrame(rows, columns=["state", *TN8992]).to_csv(out, index=False)
    return out


def rd_simulation_csv(seed: int = 1149, n: int = 100) -> Path:
    """The simulated data of Figure 6.1.1 (drawn once, so Stata fits the same points)."""
    out = CACHE / "fig6_1_1.csv"
    if not out.exists():
        import numpy as np

        CACHE.mkdir(parents=True, exist_ok=True)
        rng = np.random.default_rng(seed)
        x = rng.uniform(size=n)
        jump = 0.25 * (x > 0.5)
        sim = pd.DataFrame({
            "x": x,
            "y_linear": x + jump + rng.normal(0, 0.1, n),
            "y_nonlin": 0.5 * np.sin(6 * (x - 0.5)) + 0.5 + jump + rng.normal(0, 0.1, n),
            "y_mistake": 1 / (1 + np.exp(-25 * (x - 0.5))) + rng.normal(0, 0.1, n),
        })
        sim.to_csv(out, index=False, float_format="%.17g")
    return out


MC_REPS = 2000  # replications per panel of Table 8.1.1 (the authors' mc_robust.do uses 10,000)


def mc_robust_csv(seed: int = 42, reps: int = MC_REPS, n: int = 30) -> Path:
    """Standard normal draws for the Monte Carlo of Table 8.1.1 (three panels)."""
    out = CACHE / "mc_robust.csv"
    if not out.exists():
        import numpy as np

        CACHE.mkdir(parents=True, exist_ok=True)
        rng = np.random.default_rng(seed)
        panel, rep, i = np.meshgrid(np.arange(1, 4), np.arange(1, reps + 1), np.arange(1, n + 1), indexing="ij")
        pd.DataFrame({"panel": panel.ravel(), "rep": rep.ravel(), "i": i.ravel(),
                      "e": rng.standard_normal(panel.size)}).to_csv(out, index=False, float_format="%.17g")
    return out


def read_data(name: str) -> pd.DataFrame:
    """Return the dataset ``name`` (e.g. ``"final5.dta"``, ``"asciiqob.txt"``)."""
    if name == "tn8992.dat":
        return pd.read_csv(tn8992_csv())
    if name == "fig6_1_1.csv":
        return pd.read_csv(rd_simulation_csv())
    if name == "mc_robust.csv":
        return pd.read_csv(mc_robust_csv())
    path = fetch(name)
    if name in NAMES:
        return pd.read_csv(path, sep=r"\s+", header=None, names=NAMES[name], na_values=".")
    return pd.read_stata(path, convert_categoricals=False, convert_dates=False)


if __name__ == "__main__":
    for dataset in SOURCES:
        print(fetch(dataset))
    print(tn8992_csv())
    print(rd_simulation_csv())
    print(mc_robust_csv())
