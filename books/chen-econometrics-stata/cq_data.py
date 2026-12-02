"""Load the data of 陈强《计量经济学及Stata应用》(2nd ed., 2023).

The author publishes the data sets and do-files of the book as one RAR
archive ("数据集与程序下载") on http://www.econometrics-stata.com/col.jsp?id=101.
This module downloads it once into ``~/.cache/cq2e-data`` (override with
``CQ2E_CACHE``) and unpacks it with whatever RAR-capable tool is installed:
``bsdtar``/``tar`` (libarchive: macOS, or ``libarchive-tools`` on Linux),
``7z``/``7zz`` or ``unar``. You can also unpack the archive yourself so that
``<cache>/grilic.dta`` exists.

Chapter 16 uses ``rdrobust_senate.dta``, which Stata's ``sysuse`` finds in
the rdrobust package; it is fetched from the rdpackages repository.

``read_data("grilic")`` returns every numeric column as ``float64`` (Stata
evaluates expressions in double precision).

Run ``python cq_data.py`` once before the Stata do-files: they read the
same cache.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

URL = ("https://download.s21i.faiusr.com/9251154/0/0/ABUIABBQGAAgr4yjrQYoiJGD_Qc.rar"
       "?f=Data%20%26amp%3B%20Programs-%E6%9C%AC%E7%A7%91%E8%AE%A1%E9%87%8F-2e.rar&v=1706929483")
SENATE = "https://raw.githubusercontent.com/rdpackages/rdrobust/master/stata/rdrobust_senate.dta"
CACHE = Path(os.environ.get("CQ2E_CACHE", Path.home() / ".cache" / "cq2e-data"))


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=600) as r:
                return r.read()
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError("unreachable")


def _unrar(archive: Path, dest: Path) -> None:
    commands = [["bsdtar", "-xf", str(archive), "-C", str(dest)],
                ["tar", "-xf", str(archive), "-C", str(dest)],
                ["7z", "x", "-y", f"-o{dest}", str(archive)],
                ["7zz", "x", "-y", f"-o{dest}", str(archive)],
                ["unar", "-f", "-o", str(dest), str(archive)]]
    for cmd in commands:
        if shutil.which(cmd[0]) is None:
            continue
        if subprocess.run(cmd, capture_output=True).returncode == 0 and any(dest.rglob("*.dta")):
            return
    raise RuntimeError("cannot unpack the RAR archive: install bsdtar (libarchive), 7z or unar, "
                       f"or unpack {URL} into {CACHE} by hand")


def fetch(filename: str) -> Path:
    """Path of a data file in the cache, downloading the archive once."""
    path = CACHE / filename
    if path.exists():
        return path
    CACHE.mkdir(parents=True, exist_ok=True)
    if filename == "rdrobust_senate.dta":
        path.write_bytes(_download(SENATE))
        return path
    with tempfile.TemporaryDirectory() as tmp:
        archive = Path(tmp) / "data.rar"
        archive.write_bytes(_download(URL))
        out = Path(tmp) / "x"
        out.mkdir()
        _unrar(archive, out)
        for f in out.rglob("*"):
            if f.is_file():
                shutil.copyfile(f, CACHE / f.name)
    if not path.exists():
        raise FileNotFoundError(f"{filename} is not in the data archive of the book")
    return path


def read_data(name: str) -> pd.DataFrame:
    df = pd.read_stata(fetch(f"{name}.dta"), convert_categoricals=False, convert_dates=False)
    for col in df.columns:
        if pd.api.types.is_numeric_dtype(df[col]) and df[col].dtype != np.float64:
            df[col] = df[col].astype(float)
    return df


if __name__ == "__main__":
    fetch("grilic.dta")
    fetch("rdrobust_senate.dta")
    print(CACHE, len(list(CACHE.glob("*.dta"))), "datasets")
