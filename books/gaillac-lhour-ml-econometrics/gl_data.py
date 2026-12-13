"""Data of Gaillac and L'Hour, *Machine Learning for Econometrics*.

The book's programs (github.com/jeremylhour/ml4econometrics) read their data
from R packages (hdm, plm, ivmodel), from the authors' own copies of public
data sets, or from web pages. This module downloads the same data once into
``~/.cache/gl-ml4e-data`` (or ``$GL_CACHE``):

* ``card``: Card (1995), the NLS young men, from the ``wooldridge`` package
  (the same extract as ``ivmodel::card.data``, which the book loads);
* ``blp``: Berry, Levinsohn and Pakes (1995), ``hdm::BLP``, read from the
  CRAN mirror of hdm at a fixed commit;
* ``crime``: Cornwell and Trumbull (1994), ``plm::Crime``, read from the CRAN
  mirror of plm at a fixed commit;
* ``qob``: Angrist and Krueger (1991), 1980 census, men born 1930-39
  (``asciiqob.txt`` of Angrist's data archive; the book reads the same men
  from ``NEW7080.dta``);
* ``jtpa``: the JTPA data of Abadie, Angrist and Imbens (2002), ``jtpa.raw``
  of Angrist's data archive (the book reads MATLAB copies of it);
* ``nsw``: LaLonde's NSW treated and control groups and the PSID comparison
  group, Dehejia's NBER pages (users.nber.org does not answer GitHub's
  runners, so the Wayback Machine copies, checked against the SHA-256 of the
  NBER files, are tried first);
* ``smoking``: Abadie, Diamond and Hainmueller (2010), ``MLAB_data.txt`` of
  Hainmueller's Synth for MATLAB (the URL in the book's ``synth_setup.sh``
  is gone; the Wayback Machine copy of 16 April 2021 is used).

``csv(name)`` writes a data set to ``<cache>/<name>.csv`` for the Stata
do-files, which read the same files.
"""

from __future__ import annotations

import gzip
import hashlib
import io
import os
import time
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

CACHE = Path(os.environ.get("GL_CACHE", Path.home() / ".cache" / "gl-ml4e-data"))

HDM = "https://raw.githubusercontent.com/cran/hdm/82e5d709a5887ee593f720c27076fdc571940b13/data/"
PLM = "https://raw.githubusercontent.com/cran/plm/d9b431acb4efefa0144c4e7eb55e963a5b83f629/data/"
MIT = "https://economics.mit.edu/sites/default/files/publications/"
NBER = "https://users.nber.org/~rdehejia/data/"
WAYBACK = "http://web.archive.org/web/{}id_/" + NBER
SYNTH = ("http://web.archive.org/web/20210416123700if_/"
         "https://web.stanford.edu/~jhain/Synth_Matlab/Synth_MATLAB.zip")

FILES = {
    "BLP.rda": HDM + "BLP.rda",
    "Crime.rda": PLM + "Crime.rda",
    "asciiqob.zip": MIT + "asciiqob.zip",
    "jtpa.raw": MIT + "jtpa.raw",
    "nswre74_treated.txt": [WAYBACK.format(20260506130152) + "nswre74_treated.txt",
                            NBER + "nswre74_treated.txt"],
    "nswre74_control.txt": [WAYBACK.format(20260506130152) + "nswre74_control.txt",
                            NBER + "nswre74_control.txt"],
    "psid_controls.txt": [WAYBACK.format(20260609020534) + "psid_controls.txt",
                          NBER + "psid_controls.txt"],
    "Synth_MATLAB.zip": SYNTH,
}
# files with more than one source: the copy must be the NBER file
SHA256 = {
    "nswre74_treated.txt": "e7b742fe0ff07a0f45e129b4ff108bb9611cd83d53604732c48a8a0a3e20eda3",
    "nswre74_control.txt": "a1364cea459d953dc691a667d99194b4ad335d6d550354fe23a5d2dc58d729b5",
    "psid_controls.txt": "73ffcdd8feb7f965f8e1de9bfdb80a095542c7a95ce7f56b2e2b2a9716e858cc",
}

JTPA = ["id", "earnings", "assignmt", "training", "male", "hsorged", "black", "hispanic",
        "married", "wkless13", "afdc", "age2225", "age2629", "age3035", "age3644", "age4554",
        "class_tr", "ojt_jsa", "f2sms"]
NSW = ["treated", "age", "education", "black", "hispanic", "married", "nodegree",
       "re74", "re75", "re78"]
STATES = ["Alabama", "Arkansas", "Colorado", "Connecticut", "Delaware", "Georgia", "Idaho",
          "Illinois", "Indiana", "Iowa", "Kansas", "Kentucky", "Louisiana", "Maine",
          "Minnesota", "Mississippi", "Missouri", "Montana", "Nebraska", "Nevada",
          "New Hampshire", "New Mexico", "North Carolina", "North Dakota", "Ohio", "Oklahoma",
          "Pennsylvania", "Rhode Island", "South Carolina", "South Dakota", "Tennessee", "Texas",
          "Utah", "Vermont", "Virginia", "West Virginia", "Wisconsin", "Wyoming", "California"]


def _fetch(name: str) -> Path:
    CACHE.mkdir(parents=True, exist_ok=True)
    path = CACHE / name
    if path.exists():
        return path
    tmp = path.with_name(name + ".part")
    urls = FILES[name] if isinstance(FILES[name], list) else [FILES[name]]
    for url in urls:
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        for attempt in range(4):
            try:
                with urllib.request.urlopen(req, timeout=300) as r:
                    data = r.read()
                    # the Wayback Machine replays the gzip encoding NBER served
                    if r.headers.get("Content-Encoding") == "gzip":
                        data = gzip.decompress(data)
                break
            except OSError:
                if attempt == 3 or url != urls[-1] and attempt == 1:
                    data = None
                    break
                time.sleep(2 * (attempt + 1))
        if data is not None and (name not in SHA256
                                 or hashlib.sha256(data).hexdigest() == SHA256[name]):
            tmp.write_bytes(data)
            tmp.replace(path)
            return path
    raise RuntimeError(f"{name}: no source gave the file ({', '.join(urls)})")


def _rda(name: str, obj: str) -> pd.DataFrame:
    import pyreadr

    return pyreadr.read_r(str(_fetch(name)))[obj]


def _read_rdata(path: Path) -> dict:
    """A small reader of R's XDR serialization (``save()`` files), enough for
    ``hdm::BLP``: a list of a data frame and two numeric matrices, which
    ``pyreadr`` skips (it reads data frames only)."""
    import gzip
    import struct

    raw = gzip.decompress(path.read_bytes())
    assert raw[:5] in (b"RDX2\n", b"RDX3\n") and raw[5:7] == b"X\n", "not an XDR RData file"
    pos = 7
    refs: list = []

    def i32():
        nonlocal pos
        v = struct.unpack(">i", raw[pos:pos + 4])[0]
        pos += 4
        return v

    def length():
        n = i32()
        if n == -1:
            n = (i32() << 32) + i32()
        return n

    def item():
        nonlocal pos
        flags = i32()
        t, has_attr, has_tag = flags & 0xFF, flags & (1 << 9), flags & (1 << 10)
        if t == 254:                              # NULL
            return None
        if t in (242, 241, 253, 251, 252):        # environments, missing arg
            return None
        if t == 255:                              # reference
            return refs[(flags >> 8) - 1]
        if t == 1:                                # symbol
            s = item()
            refs.append(s)
            return s
        if t == 2:                                # pairlist
            out = {}
            while t == 2:
                if has_attr:
                    item()
                tag = item() if has_tag else None
                out[tag] = item()
                flags = i32()
                t, has_attr, has_tag = flags & 0xFF, flags & (1 << 9), flags & (1 << 10)
            assert t == 254
            return out
        if t == 9:                                # CHARSXP
            n = i32()
            if n == -1:
                return None
            s = raw[pos:pos + n].decode("latin-1")
            pos += n
            return s
        if t in (10, 13):                         # logical, integer
            n = length()
            v = np.frombuffer(raw, ">i4", n, pos).astype(float)
            pos += 4 * n
            v[v == -2147483648] = np.nan
        elif t == 14:                             # double
            n = length()
            v = np.frombuffer(raw, ">f8", n, pos).astype(float)
            pos += 8 * n
        elif t == 16:                             # character
            v = [item() for _ in range(length())]
        elif t == 19:                             # list
            v = [item() for _ in range(length())]
        else:
            raise ValueError(f"R type {t} not supported")
        attr = item() if has_attr else {}
        return _r_value(v, attr or {}, t)

    version = i32()
    i32(), i32()                                  # writer and minimal reader versions
    if version == 3:
        pos += i32()                              # native encoding name
    return item()


def _r_value(v, attr, t):
    names = attr.get("names")
    cls = attr.get("class") or []
    if "factor" in cls:
        lev = attr["levels"]
        return pd.Categorical.from_codes([-1 if np.isnan(c) else int(c) - 1 for c in v], lev)
    if "data.frame" in cls:
        return pd.DataFrame({k: c for k, c in zip(names, v)})
    if "dim" in attr:
        dim = [int(x) for x in attr["dim"]]
        m = np.asarray(v, float).reshape(dim[::-1]).T
        dn = attr.get("dimnames")
        cols = dn[1] if isinstance(dn, list) and len(dn) > 1 and dn[1] is not None else None
        return pd.DataFrame(m, columns=cols)
    if t == 19 and names is not None:
        return dict(zip(names, v))
    return v


def load(name: str) -> pd.DataFrame:
    """Return the data set ``name`` as a DataFrame."""
    if name == "card":
        import wooldridge

        return wooldridge.data("card")
    if name == "blp":
        # as.data.frame(hdm::BLP): the 15 BLP.* columns, then augZ (48) and Z (10)
        obj = _read_rdata(_fetch("BLP.rda"))["BLP"]
        df = obj["BLP"].add_prefix("BLP.")
        df["BLP.model.name"] = df["BLP.model.name"].astype(str)
        aug = obj["augZ"].set_axis([f"augZ.{j}" for j in range(1, 49)], axis=1)
        z = obj["Z"].set_axis([f"Z.{c}" for c in obj["Z"].columns], axis=1)
        return pd.concat([df, aug, z], axis=1)
    if name == "crime":
        df = _rda("Crime.rda", "Crime")
        for c in ("county", "year"):
            df[c] = df[c].astype(int)
        return df
    if name == "qob":
        with zipfile.ZipFile(_fetch("asciiqob.zip")) as z:
            raw = z.read("asciiqob.txt").decode()
        return pd.read_csv(io.StringIO(raw), sep=r"\s+", header=None,
                           names=["lwklywge", "educ", "yob", "qob", "pob"])
    if name == "jtpa":
        return pd.read_csv(_fetch("jtpa.raw"), sep=r"\s+", header=None, names=JTPA)
    if name == "nsw":
        parts = []
        for k, f in [("treated", "nswre74_treated.txt"), ("experimental", "nswre74_control.txt"),
                     ("psid", "psid_controls.txt")]:
            d = pd.read_csv(_fetch(f), sep=r"\s+", header=None, names=NSW).assign(sample=k)
            parts.append(d)
        df = pd.concat(parts, ignore_index=True)
        df["noincome74"] = (df["re74"] == 0).astype(int)
        df["noincome75"] = (df["re75"] == 0).astype(int)
        return df
    if name == "smoking":
        with zipfile.ZipFile(_fetch("Synth_MATLAB.zip")) as z:
            raw = z.read("MLAB_data.txt").decode()
        m = np.loadtxt(io.StringIO(raw))
        cols = (["State_ID", "Income", "RetailPrice", "Young", "BeerCons", "Smoking1988",
                 "Smoking1980", "Smoking1975"] + [f"SmokingCons{y}" for y in range(1970, 2001)])
        df = pd.DataFrame(m.T, columns=cols)
        df.insert(0, "state", STATES)
        df["State_ID"] = df["State_ID"].astype(int)
        return df
    raise KeyError(name)


def mvn(sigma: np.ndarray, n: int) -> np.ndarray:
    """n draws of N(0, sigma) from NumPy's global stream, as the book's
    ``scipy.stats.multivariate_normal(cov=sigma).rvs(size=n)``: the same
    standard normals times the same SVD factor of sigma, except that the sign
    of each singular vector, which LAPACK leaves free, is fixed: its inner
    product with the weights 1, 4, 9, ... is positive. (Not "largest element
    positive": the singular vectors of a Toeplitz sigma are symmetric or
    antisymmetric, so their largest elements tie.) SciPy's draws depend on the
    platform's LAPACK (macOS and Linux give other signs, so other draws);
    these are the same everywhere."""
    z = np.random.standard_normal((n, len(sigma)))
    _, s, v = np.linalg.svd(sigma)
    v = v * np.sign(v @ np.arange(1, len(v) + 1) ** 2.0)[:, None]
    return z @ (np.sqrt(s)[:, None] * v)


def csv(name: str, df: pd.DataFrame | None = None) -> Path:
    """Write ``df`` (default: ``load(name)``) to ``<cache>/<name>.csv`` for Stata."""
    path = CACHE / f"{name}.csv"
    path.parent.mkdir(parents=True, exist_ok=True)
    (load(name) if df is None else df).to_csv(path, index=False, float_format="%.17g")
    return path


if __name__ == "__main__":
    for n in ["card", "blp", "crime", "qob", "jtpa", "nsw", "smoking"]:
        d = load(n)
        print(n, d.shape)
