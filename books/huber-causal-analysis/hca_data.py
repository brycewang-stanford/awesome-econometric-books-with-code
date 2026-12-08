"""Load the data of Huber's *Causal Analysis* (MIT Press, 2023).

The book's R examples load their data from R packages: ``causalweight``
(the author's package: ``JC``, ``wexpect``, ``coffeeleaflet``, ``games``,
``c401k``, ``rkd``, ``india``), ``Matching`` (``lalonde``), ``COUNT``
(``lbw``), ``datarium`` (``marketing``), ``localIV`` (``toydata``),
``wooldridge`` (``kielmc``), ``did`` (``mpdta``), ``rdrobust``
(``rdrobust_RDsenate``), ``RDHonest`` (``rcp``) and ``bunching``
(``bunching_data``). This module downloads the CRAN source tarball of each
package at a fixed version, keeps the one data file it needs and reads it
with ``rdata``, so R is not needed. ``california_prop99`` comes from the
``synthdid`` package, which is not on CRAN: its CSV is read from the
package's GitHub repository at a fixed commit.

Two data sets of the R examples are read from files outside a package in the
book (``C:/finaldata.dta`` for the kink design, ``C:/india.csv`` for
interference); ``causalweight`` 1.1.6 ships both, as ``rkd`` and ``india``,
and those copies are used.

Files are cached in ``~/.cache/hca-data`` (override with ``HCA_CACHE``).
``read(name)`` returns a DataFrame: R factors become their labels, logical
columns become 0/1 floats. ``python hca_data.py`` downloads everything and
writes one CSV per data set to ``<cache>/csv/<name>.csv`` for the Stata
do-files.
"""

from __future__ import annotations

import io
import os
import tarfile
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

CACHE = Path(os.environ.get("HCA_CACHE") or Path.home() / ".cache" / "hca-data")

VERSIONS = {
    "causalweight": "1.1.6", "Matching": "4.10-15", "COUNT": "1.3.5", "datarium": "0.2.0",
    "localIV": "0.3.2", "wooldridge": "1.4-7", "did": "2.5.1", "rdrobust": "4.1.2",
    "RDHonest": "1.0.3", "bunching": "0.8.6",
}
SYNTHDID = ("https://raw.githubusercontent.com/synth-inference/synthdid/"
            "70c1ce3eac58e28c30b67435ca377bb48baa9b8a/data/california_prop99.csv")

# data set -> (package, file inside the package's data/ folder)
SOURCES = {
    "JC": ("causalweight", "JC.RData"),
    "wexpect": ("causalweight", "wexpect.RData"),
    "coffeeleaflet": ("causalweight", "coffeeleaflet.RData"),
    "games": ("causalweight", "games.RData"),
    "c401k": ("causalweight", "c401k.RData"),
    "rkd": ("causalweight", "rkd.RData"),
    "india": ("causalweight", "india.RData"),
    "lalonde": ("Matching", "lalonde.rda"),
    "lbw": ("COUNT", "lbw.rda"),
    "marketing": ("datarium", "marketing.rda"),
    "toydata": ("localIV", "toydata.rda"),
    "kielmc": ("wooldridge", "kielmc.RData"),
    "mpdta": ("did", "mpdta.rda"),
    "rdrobust_RDsenate": ("rdrobust", "rdrobust_RDsenate.rda"),
    "rcp": ("RDHonest", "rcp.rda"),
    "bunching_data": ("bunching", "bunching_data.rda"),
    "california_prop99": ("synthdid", "california_prop99.csv"),
}


def names() -> list[str]:
    """The data sets this module reads."""
    return list(SOURCES)


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=300) as r:
                return r.read()
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError("unreachable")


def tarball_urls(pkg: str) -> list[str]:
    """The CRAN URLs of a package's pinned source tarball: the current release
    sits in ``src/contrib``, older releases in ``src/contrib/Archive``."""
    file = f"{pkg}_{VERSIONS[pkg]}.tar.gz"
    return [f"https://cran.r-project.org/src/contrib/{file}",
            f"https://cran.r-project.org/src/contrib/Archive/{pkg}/{file}"]


def _tarball(pkg: str) -> bytes:
    errors = []
    for url in tarball_urls(pkg):
        try:
            return _download(url, tries=2)
        except OSError as exc:  # moved to the archive: try the next URL
            errors.append(f"{url}: {exc}")
    raise OSError("; ".join(errors))


def path(name: str) -> Path:
    """Path of the raw file of a data set in the cache, downloading it once."""
    pkg, file = SOURCES[name]
    out = CACHE / "raw" / file
    if out.exists():
        return out
    out.parent.mkdir(parents=True, exist_ok=True)
    if pkg == "synthdid":
        data = _download(SYNTHDID)
    else:
        member = f"{pkg}/data/{file}"
        with tarfile.open(fileobj=io.BytesIO(_tarball(pkg)), mode="r:gz") as tar:
            data = tar.extractfile(member).read()  # one named member, never extractall
    tmp = out.with_suffix(out.suffix + ".part")
    tmp.write_bytes(data)
    tmp.replace(out)
    return out


def _clean(df: pd.DataFrame) -> pd.DataFrame:
    df = df.reset_index(drop=True)
    df.columns = [str(c) for c in df.columns]
    for col in df.columns:
        s = df[col]
        if isinstance(s.dtype, pd.CategoricalDtype):
            df[col] = s.astype(object).where(s.notna(), None)
        elif s.dtype == bool or isinstance(s.dtype, pd.BooleanDtype):
            df[col] = s.astype("Float64").astype(float)
        elif pd.api.types.is_integer_dtype(s.dtype):
            df[col] = s.astype(float)
    return df


def read(name: str) -> pd.DataFrame:
    """A data set of the book, e.g. ``read("JC")``."""
    p = path(name)
    if p.suffix == ".csv":
        df = pd.read_csv(p, sep=";")
    else:
        import warnings

        import rdata

        with warnings.catch_warnings():  # tibble and haven classes: read as data frames
            warnings.simplefilter("ignore", UserWarning)
            objs = rdata.read_rda(str(p))
        df = objs[name] if name in objs else next(iter(objs.values()))
        if not isinstance(df, pd.DataFrame):  # a vector (kink_vector)
            df = pd.DataFrame(df)
    return _clean(df)


def fetch_all() -> None:
    """Download every data set into the cache."""
    for name in SOURCES:
        path(name)


def write_csv() -> None:
    """Write every data set to ``<cache>/csv/<name>.csv`` for the do-files
    (full precision; missing values empty; strings as text)."""
    out = CACHE / "csv"
    out.mkdir(parents=True, exist_ok=True)
    for name in SOURCES:
        df = read(name)
        df.columns = [c.replace(".", "_") for c in df.columns]
        df.to_csv(out / f"{name}.csv", index=False, float_format="%.17g")


if __name__ == "__main__":
    fetch_all()
    write_csv()
    print(f"data in {CACHE}")
