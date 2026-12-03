"""Data for Brooks, *Introductory Econometrics for Finance* (4e).

The book's data sets (the Excel files that come with its software guides)
are downloaded once from a fixed commit of a public mirror of the Python
guide's code and data
(github.com/alokswaincontact/financial-econometrics-in-python) into
``~/.cache/brooks-data`` (override with ``BROOKS_CACHE``).

Most files are old Excel ``.xls`` workbooks. pandas needs the ``xlrd``
package for those, which this repository does not install, so
:func:`read_xls` below reads them with the standard library only (the
OLE2 container and the BIFF8 cell records; enough for these sheets of
numbers, dates and text headers).

``python bf_data.py`` downloads everything and also writes each sheet as
``<cache>/<name>.dta`` (numeric columns as doubles, dates as Stata daily
dates), which the do-files in ``stata/`` read, so both programs see the
very same numbers.
"""

from __future__ import annotations

import datetime as dt
import os
import struct
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

CACHE = Path(os.environ.get("BROOKS_CACHE") or Path.home() / ".cache" / "brooks-data")
COMMIT = "65e19c809f4ab2c7040f0d0cab3dbce338581b96"
BASE = ("https://raw.githubusercontent.com/alokswaincontact/"
        f"financial-econometrics-in-python/{COMMIT}/data/")
FILES = ["MSc_fail.xls", "SandPhedge.xls", "UKHP.xls", "capm.xls", "currencies.xls",
         "fred.xls", "macro.xls", "panelx.xls", "monthlyfactors.xlsx",
         "vw_sizebm_25groups.xlsx", "sp500.xlsx"]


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


def path(filename: str) -> Path:
    """Local copy of one of the book's files, downloaded on first use."""
    p = CACHE / filename
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(BASE + filename))
    return p


# --------------------------------------------------------------------------
# A minimal reader of Excel 97-2003 (.xls, BIFF8) workbooks
# --------------------------------------------------------------------------

def _cfb_stream(blob: bytes, names=("Workbook", "Book")) -> bytes:
    """One stream of an OLE2 compound file."""
    if blob[:8] != bytes.fromhex("D0CF11E0A1B11AE1"):
        raise ValueError("not an OLE2 compound file")
    ssz = 1 << struct.unpack_from("<H", blob, 0x1E)[0]
    mssz = 1 << struct.unpack_from("<H", blob, 0x20)[0]
    nfat, dir0 = struct.unpack_from("<II", blob, 0x2C)
    cutoff, minifat0, nminifat, difat0, ndifat = struct.unpack_from("<IIIII", blob, 0x38)

    def sector(i: int) -> bytes:
        return blob[512 + i * ssz: 512 + (i + 1) * ssz]

    difat = list(struct.unpack_from("<109I", blob, 0x4C))
    s = difat0
    for _ in range(ndifat):
        d = struct.unpack(f"<{ssz // 4}I", sector(s))
        difat += d[:-1]
        s = d[-1]
    fat: list[int] = []
    for i in difat[:nfat]:
        fat += struct.unpack(f"<{ssz // 4}I", sector(i))

    def chain(start: int, table, get) -> bytes:
        out, s, seen = [], start, 0
        while s < 0xFFFFFFFA and seen <= len(table):
            out.append(get(s))
            s = table[s]
            seen += 1
        return b"".join(out)

    directory = chain(dir0, fat, sector)
    entries = []
    for k in range(len(directory) // 128):
        e = directory[k * 128:(k + 1) * 128]
        nlen = struct.unpack_from("<H", e, 0x40)[0]
        name = e[:max(nlen - 2, 0)].decode("utf-16-le")
        start, size = struct.unpack_from("<II", e, 0x74)
        entries.append((name, e[0x42], start, size))
    root = next(e for e in entries if e[1] == 5)
    for name, kind, start, size in entries:
        if kind == 2 and name in names:
            if size >= cutoff:
                return chain(start, fat, sector)[:size]
            ministream = chain(root[2], fat, sector)
            minifat = struct.unpack(f"<{nminifat * ssz // 4}I", chain(minifat0, fat, sector))
            return chain(start, minifat,
                         lambda i: ministream[i * mssz:(i + 1) * mssz])[:size]
    raise ValueError("no workbook stream")


def _rk(v: int) -> float:
    if v & 2:
        x = float(np.int32(np.uint32(v)) >> 2)
    else:
        x = struct.unpack("<d", struct.pack("<Q", (v & 0xFFFFFFFC) << 32))[0]
    return x / 100 if v & 1 else x


_DATE_FORMATS = set(range(14, 23)) | {45, 46, 47}


def _is_date_format(fmt: str) -> bool:
    f, out, quoted = fmt.lower(), [], False
    for ch in f:  # drop quoted text and colour/condition blocks
        if ch == '"':
            quoted = not quoted
        elif not quoted:
            out.append(ch)
    f = "".join(out)
    while "[" in f and "]" in f:
        f = f[:f.index("[")] + f[f.index("]") + 1:]
    return any(c in f for c in "dmy") and "general" not in f


def _unicode_string(chunks, pos, nchars=None):
    """Read an XLUnicodeRichExtendedString from a list of record chunks.

    ``pos`` is (chunk index, offset). Returns (text, new pos).
    """
    ci, off = pos

    def take(n):
        nonlocal ci, off
        if off >= len(chunks[ci]):
            ci, off = ci + 1, 0
        b = chunks[ci][off:off + n]
        off += n
        return b

    if nchars is None:
        nchars = struct.unpack("<H", take(2))[0]
    flags = take(1)[0]
    wide = flags & 1
    nrich = struct.unpack("<H", take(2))[0] if flags & 8 else 0
    next_ext = struct.unpack("<I", take(4))[0] if flags & 4 else 0
    text, left = [], nchars
    while left:
        if off >= len(chunks[ci]):  # characters continue in a CONTINUE record
            ci, off = ci + 1, 0
            wide = chunks[ci][0] & 1
            off = 1
        width = 2 if wide else 1
        n = min(left, (len(chunks[ci]) - off) // width)
        raw = chunks[ci][off:off + n * width]
        text.append(raw.decode("utf-16-le" if wide else "latin-1"))
        off += n * width
        left -= n
    skip = 4 * nrich + next_ext
    while skip:
        if off >= len(chunks[ci]):
            ci, off = ci + 1, 0
        n = min(skip, len(chunks[ci]) - off)
        off += n
        skip -= n
    return "".join(text), (ci, off)


def read_xls(filename, sheet: int = 0) -> pd.DataFrame:
    """The cells of one worksheet of a BIFF8 ``.xls`` file as a raw grid.

    Numbers in a date format come back as ``datetime``; text as ``str``.
    """
    data = _cfb_stream(Path(filename).read_bytes())
    pos, sst, formats, xf_fmt = 0, [], {}, []
    date1904 = False
    sheet_offsets = []
    records = []
    while pos + 4 <= len(data):
        rtype, rlen = struct.unpack_from("<HH", data, pos)
        records.append((pos, rtype, data[pos + 4:pos + 4 + rlen]))
        pos += 4 + rlen
    # workbook globals
    for k, (p, rtype, body) in enumerate(records):
        if rtype == 0x0085:  # BOUNDSHEET
            sheet_offsets.append(struct.unpack_from("<I", body, 0)[0])
        elif rtype == 0x0022:
            date1904 = bool(struct.unpack_from("<H", body, 0)[0])
        elif rtype == 0x041E:  # FORMAT
            idx, n = struct.unpack_from("<HH", body, 0)
            text, _ = _unicode_string([body[4:]], (0, 0), nchars=n)
            formats[idx] = text
        elif rtype == 0x00E0:  # XF
            xf_fmt.append(struct.unpack_from("<H", body, 2)[0])
        elif rtype == 0x00FC:  # SST (+ CONTINUE)
            chunks = [body[8:]]
            j = k + 1
            while records[j][1] == 0x003C:
                chunks.append(records[j][2])
                j += 1
            nuniq = struct.unpack_from("<I", body, 4)[0]
            sp = (0, 0)
            for _ in range(nuniq):
                s, sp = _unicode_string(chunks, sp)
                sst.append(s)
        elif rtype == 0x000A:  # EOF of the globals
            break

    def is_date(xf):
        if xf >= len(xf_fmt):
            return False
        f = xf_fmt[xf]
        return f in _DATE_FORMATS or (f in formats and _is_date_format(formats[f]))

    base = dt.datetime(1904, 1, 1) if date1904 else dt.datetime(1899, 12, 30)

    def num(xf, x):
        return base + dt.timedelta(days=x) if is_date(xf) else x

    start = sheet_offsets[sheet]
    cells = {}
    last_formula = None
    for p, rtype, body in records:
        if p < start:
            continue
        if rtype == 0x000A and p > start:  # EOF of the sheet
            break
        if rtype == 0x0203:  # NUMBER
            r, c, xf = struct.unpack_from("<HHH", body, 0)
            cells[r, c] = num(xf, struct.unpack_from("<d", body, 6)[0])
        elif rtype == 0x027E:  # RK
            r, c, xf, v = struct.unpack_from("<HHHI", body, 0)
            cells[r, c] = num(xf, _rk(v))
        elif rtype == 0x00BD:  # MULRK
            r, c0 = struct.unpack_from("<HH", body, 0)
            n = (len(body) - 6) // 6
            for j in range(n):
                xf, v = struct.unpack_from("<HI", body, 4 + 6 * j)
                cells[r, c0 + j] = num(xf, _rk(v))
        elif rtype == 0x00FD:  # LABELSST
            r, c, xf, i = struct.unpack_from("<HHHI", body, 0)
            cells[r, c] = sst[i]
        elif rtype == 0x0204:  # LABEL
            r, c, xf, n = struct.unpack_from("<HHHH", body, 0)
            cells[r, c], _ = _unicode_string([body[8:]], (0, 0), nchars=n)
        elif rtype == 0x0006:  # FORMULA: cached result
            r, c, xf = struct.unpack_from("<HHH", body, 0)
            res = body[6:14]
            if res[6:8] == b"\xff\xff":
                last_formula = (r, c) if res[0] == 0 else None
                if res[0] == 1:
                    cells[r, c] = bool(res[2])
                elif res[0] in (2, 3):
                    cells[r, c] = np.nan
            else:
                cells[r, c] = num(xf, struct.unpack("<d", res)[0])
        elif rtype == 0x0207 and last_formula is not None:  # STRING after FORMULA
            n = struct.unpack_from("<H", body, 0)[0]
            cells[last_formula], _ = _unicode_string([body[2:]], (0, 0), nchars=n)
            last_formula = None
    if not cells:
        return pd.DataFrame()
    nr = max(r for r, _ in cells) + 1
    nc = max(c for _, c in cells) + 1
    grid = [[cells.get((r, c), np.nan) for c in range(nc)] for r in range(nr)]
    return pd.DataFrame(grid, dtype=object)


_NA = {"", "#N/A", "#N/A N/A", "#NA", "-1.#IND", "-1.#QNAN", "-NaN", "-nan", "1.#IND",
       "1.#QNAN", "<NA>", "N/A", "NA", "NULL", "NaN", "None", "n/a", "nan", "null"}


def read_excel(filename: str, index_col=None) -> pd.DataFrame:
    """Like ``pd.read_excel(filename, index_col=...)`` for the book's files:
    the first row holds the column names."""
    p = path(filename)
    if p.suffix == ".xlsx":
        return pd.read_excel(p, index_col=index_col)
    grid = read_xls(p)
    grid = grid.dropna(how="all").dropna(axis=1, how="all")
    header = [str(h).strip() if isinstance(h, str) else h for h in grid.iloc[0]]
    df = pd.DataFrame(grid.iloc[1:].to_numpy(), columns=header)
    # pd.read_excel's default missing-value strings
    df = df.map(lambda v: np.nan if isinstance(v, str) and v.strip() in _NA else v)
    for col in df.columns:
        vals = df[col]
        if all(isinstance(v, (dt.datetime, pd.Timestamp)) or pd.isna(v) for v in vals):
            df[col] = pd.to_datetime(vals)
        elif all(isinstance(v, (int, float, np.floating, bool)) for v in vals):
            df[col] = pd.to_numeric(vals)
    df = df.reset_index(drop=True)
    if index_col is not None:
        df = df.set_index(df.columns[index_col])
    return df


def to_stata(filename: str) -> Path:
    """Write the sheet as ``<cache>/<stem>.dta`` for the do-files."""
    df = read_excel(filename)
    out = df.copy()
    rename = {}
    for c in out.columns:
        name = "".join(ch if ch.isalnum() else "_" for ch in str(c)).strip("_").lower()
        if not name or name[0].isdigit():
            name = "v" + name
        rename[c] = name[:32]
    out = out.rename(columns=rename)
    for c in out.columns:
        if pd.api.types.is_numeric_dtype(out[c]):
            out[c] = out[c].astype("float64")
    conv = {c: "td" for c in out.columns if pd.api.types.is_datetime64_any_dtype(out[c])}
    target = CACHE / f"{Path(filename).stem}.dta"
    out.to_stata(target, write_index=False, convert_dates=conv, version=118)
    return target


if __name__ == "__main__":
    for f in FILES:
        print(f, "->", to_stata(f).name, read_excel(f).shape)


# --------------------------------------------------------------------------
# The data frames the guide builds and reuses across chapters
# --------------------------------------------------------------------------

def log_diff(x: pd.Series) -> pd.Series:
    """100 times the log return, as the guide's ``LogDiff``."""
    return 100 * np.log(x / x.shift(1))


def capm() -> pd.DataFrame:
    """Monthly excess returns on the S&P 500 and Ford (Chapters 5, 6, 8)."""
    d = read_excel("capm.xls", index_col=0)
    return pd.DataFrame({
        "ret_sandp": log_diff(d["SANDP"]),
        "ret_ford": log_diff(d["FORD"]),
        "USTB3M": d["USTB3M"] / 12,
        "ersandp": log_diff(d["SANDP"]) - d["USTB3M"] / 12,
        "erford": log_diff(d["FORD"]) - d["USTB3M"] / 12,
    })


def macro() -> pd.DataFrame:
    """The APT-style variables of Chapter 7 (also Chapters 10, 14, 15, 20)."""
    d = read_excel("macro.xls", index_col=0)
    term = d["USTB10Y"] - d["USTB3M"]
    infl = log_diff(d["CPI"])
    return pd.DataFrame({
        "dspread": d["BMINUSA"].diff(),
        "dcredit": d["CCREDIT"].diff(),
        "dprod": d["INDPRO"].diff(),
        "rmsoft": log_diff(d["MICROSOFT"]),
        "rsandp": log_diff(d["SANDP"]),
        "dmoney": d["M1SUPPLY"].diff(),
        "inflation": infl,
        "term": term,
        "dinflation": infl.diff(),
        "mustb3m": d["USTB3M"] / 12,
        "rterm": term.diff(),
        "ermsoft": log_diff(d["MICROSOFT"]) - d["USTB3M"] / 12,
        "ersandp": log_diff(d["SANDP"]) - d["USTB3M"] / 12,
    })


def ukhp() -> pd.DataFrame:
    """Average UK house price and its percentage change (Chapters 11-13, 17, 20)."""
    d = read_excel("UKHP.xls", index_col=0)
    hp = d["Average House Price"]
    d["dhp"] = (hp - hp.shift(1)) / hp.shift(1) * 100
    return d.dropna()


def currencies() -> pd.DataFrame:
    """Daily log returns on the euro, pound and yen (Chapters 16, 19)."""
    d = read_excel("currencies.xls", index_col=0)
    return pd.DataFrame({"reur": log_diff(d["EUR"]), "rgbp": log_diff(d["GBP"]),
                         "rjpy": log_diff(d["JPY"])}).dropna()


def sim_path(name: str) -> Path:
    """Where a chapter's simulation draws are written for the do-files to read."""
    p = CACHE / "sim"
    p.mkdir(parents=True, exist_ok=True)
    return p / name
