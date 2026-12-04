"""Record and check where every book's data comes from.

The data are not committed: each book's ``*_data.py`` downloads them from the
authors' or publishers' sites into ``~/.cache``. If a site moves a file, the
chapters stop running. This script keeps a list of every URL the data modules
download, so that the links can be checked without downloading the data.

    python tools/data_sources.py record                  # every book (downloads everything)
    python tools/data_sources.py record books/the-effect # one book
    python tools/data_sources.py check                   # every URL in the list
    python tools/data_sources.py check --report out.md   # also write a Markdown report

``record`` runs each data module's download-everything entry point
(``python <book>_data.py``) with ``HOME`` set to an empty temporary folder,
so that nothing is read from an existing cache, and logs every URL that
``urllib`` opens, with the size and SHA-256 of what it returned. The result
goes to ``tools/data_manifest.json``. With ``--reuse-cache`` a file already
in the same book's folder of ``~/.cache`` is served from there instead of
being downloaded again; its size is then read from the server and no SHA-256
is recorded.

``check`` asks each URL in that list for its headers (``HEAD``, or a one-byte
``GET`` when the server refuses ``HEAD``) and reports the ones that fail or
whose size has changed. It exits with status 1 if any URL fails.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from pathlib import Path
from urllib.parse import urlsplit

ROOT = Path(__file__).resolve().parent.parent
MANIFEST = ROOT / "tools" / "data_manifest.json"
UA = ("Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 "
      "(KHTML, like Gecko) Chrome/120 Safari/537.36")

# Books whose data come from a Python package, not from a download.
PACKAGES = {"wooldridge-introductory-econometrics": "wooldridge (PyPI)"}

# The Mixtape's module has no download-everything entry point: these are the
# files the chapters read.
MIXTAPE = ["abortion.dta", "auto.dta", "card.dta", "castle.dta", "cps_mixtape.dta",
           "hansen_dwi.dta", "judge_fe.dta", "lmb-data.dta", "nsw_mixtape.dta", "ri.dta",
           "sasp_panel.dta", "texas.dta", "thornton_hiv.dta", "titanic.dta",
           "training_bias_reduction.dta", "training_example.dta", "yule.dta"]

# Runs inside the child process: wrap urllib so that every download is logged.
HOOK = r'''
import hashlib, io, json, os, runpy, sys, urllib.parse, urllib.request
LOG = os.environ["DATA_SOURCES_LOG"]
_urlopen, _urlretrieve = urllib.request.urlopen, urllib.request.urlretrieve

def _log(url, data):
    with open(LOG, "a") as f:
        f.write(json.dumps({"url": url, "bytes": len(data),
                            "sha256": hashlib.sha256(data).hexdigest()}) + "\n")

class _Response(io.BytesIO):
    def __init__(self, data, r):
        super().__init__(data)
        self.status = self.code = getattr(r, "status", 200)
        self.headers = self.msg = r.headers
        self.url = r.geturl()
    def getcode(self): return self.status
    def info(self): return self.headers
    def geturl(self): return self.url
    def getheader(self, name, default=None): return self.headers.get(name, default)

REUSE = os.environ.get("DATA_SOURCES_REUSE")   # the real ~/.cache, or unset

def _cached(url):
    """Bytes of the same file in the user's existing cache, if any.

    Only the cache folders this module has created (under the temporary HOME)
    are searched, under their real names, so files of other books with the
    same name are never used."""
    if not REUSE:
        return None
    name = urllib.parse.unquote(urllib.parse.urlsplit(url).path.rsplit("/", 1)[-1])
    tmp = os.path.join(os.environ["HOME"], ".cache")
    if not name or not os.path.isdir(tmp):
        return None
    for d in sorted(os.listdir(tmp)):
        for base, _, files in os.walk(os.path.join(REUSE, d)):
            if name in files:
                with open(os.path.join(base, name), "rb") as f:
                    return f.read()
    return None

def _size(url):
    req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "Mozilla/5.0"})
    try:
        with _urlopen(req, timeout=60) as r:
            n = r.headers.get("Content-Length")
            return int(n) if n and n.isdigit() else None
    except Exception:
        return None

class _Headers(dict):
    def get_all(self, name, default=None): return default

def urlopen(url, *args, **kwargs):
    u = url.full_url if hasattr(url, "full_url") else url
    data = _cached(u)
    if data is not None:
        with open(LOG, "a") as f:
            f.write(json.dumps({"url": u, "bytes": _size(u), "sha256": None}) + "\n")
        class R: status = 200; headers = _Headers(); geturl = staticmethod(lambda: u)
        return _Response(data, R)
    r = _urlopen(url, *args, **kwargs)
    with r:
        data = r.read()
    _log(u, data)
    return _Response(data, r)

def urlretrieve(url, filename=None, *args, **kwargs):
    data = _cached(url)
    if data is not None and filename:
        with open(filename, "wb") as f:
            f.write(data)
        with open(LOG, "a") as f:
            f.write(json.dumps({"url": url, "bytes": _size(url), "sha256": None}) + "\n")
        return filename, _Headers()
    path, headers = _urlretrieve(url, filename, *args, **kwargs)
    with open(path, "rb") as f:
        _log(url, f.read())
    return path, headers

urllib.request.urlopen, urllib.request.urlretrieve = urlopen, urlretrieve
module, extra = sys.argv[1], sys.argv[2:]
sys.argv = [module]
sys.path.insert(0, os.path.dirname(module))
if extra:   # call read_data(name) for each name (the Mixtape)
    mod = runpy.run_path(module)
    for name in extra:
        mod["read_data"](name)
else:
    runpy.run_path(module, run_name="__main__")
'''


def data_module(book: Path) -> Path | None:
    found = sorted(p for p in book.glob("*_data.py") if not p.name.startswith("ch"))
    return found[0] if found else None


def record(book: Path, reuse: Path | None = None) -> dict:
    module = data_module(book)
    if module is None:
        return {"package": PACKAGES.get(book.name, ""), "files": []}
    with tempfile.TemporaryDirectory() as home:
        log = Path(home) / "urls.jsonl"
        env = {k: v for k, v in os.environ.items() if not k.endswith("_CACHE")}
        env.update(HOME=home, DATA_SOURCES_LOG=str(log), MPLBACKEND="Agg")
        if reuse:
            env["DATA_SOURCES_REUSE"] = str(reuse)
        extra = MIXTAPE if book.name == "causal-inference-mixtape" else []
        t0 = time.time()
        run = subprocess.run([sys.executable, "-c", HOOK, str(module), *extra],
                             cwd=book, env=env, capture_output=True, text=True)
        files = [json.loads(line) for line in log.read_text().splitlines()] if log.exists() else []
    seen, unique = set(), []
    for f in files:
        if f["url"] not in seen:
            seen.add(f["url"])
            unique.append(f)
    entry = {"module": module.name, "files": unique}
    if run.returncode != 0:
        entry["error"] = run.stderr.strip().splitlines()[-1] if run.stderr.strip() else "failed"
    print(f"{book.name}: {len(unique)} URLs, {sum(f['bytes'] or 0 for f in unique) / 1e6:.0f} MB, "
          f"{time.time() - t0:.0f} s" + (f"  ERROR {entry['error']}" if "error" in entry else ""),
          flush=True)
    return entry


def probe(url: str) -> tuple[str, int | None, str]:
    """(status, size, note): status is 'ok' or 'fail'."""
    last = ""
    for method, headers in (("HEAD", {}), ("GET", {"Range": "bytes=0-0"})):
        for attempt in range(3):
            req = urllib.request.Request(url, method=method, headers={"User-Agent": UA, **headers})
            try:
                with urllib.request.urlopen(req, timeout=60) as r:
                    size = r.headers.get("Content-Length")
                    if method == "GET":
                        rng = r.headers.get("Content-Range", "")
                        size = rng.rsplit("/", 1)[-1] if "/" in rng else None
                    return "ok", int(size) if size and size.isdigit() else None, ""
            except urllib.error.HTTPError as e:
                last = f"HTTP {e.code}"
                if e.code in (403, 405, 501) and method == "HEAD":
                    break           # try a ranged GET instead
                if e.code < 500 and e.code != 429:
                    break
            except (OSError, ValueError) as e:
                last = type(e).__name__ + (f": {e.reason}" if hasattr(e, "reason") else "")
            time.sleep(2 ** attempt)
    return "fail", None, last


def check(manifest: dict, report: Path | None) -> int:
    urls = {}
    for book, entry in manifest["books"].items():
        for f in entry["files"]:
            urls.setdefault(f["url"], (book, f["bytes"]))
    # Servers that compress on the fly report another size; only flag a
    # change when the server states a size for the raw file.
    with ThreadPoolExecutor(8) as pool:
        results = dict(zip(urls, pool.map(probe, urls)))
    failed, changed = [], []
    for url, (status, size, note) in results.items():
        book, recorded = urls[url]
        if status == "fail":
            failed.append((book, url, note))
        elif size is not None and size != recorded:
            changed.append((book, url, f"{recorded} → {size} bytes"))
    lines = [f"# Data links, {date.today()}", "",
             f"{len(urls)} URLs from {len(manifest['books'])} books: "
             f"{len(failed)} failed, {len(changed)} changed size.", ""]
    for title, rows in (("Failed", failed), ("Changed size", changed)):
        if rows:
            lines += [f"## {title}", "", "| Book | URL | |", "|---|---|---|"]
            lines += [f"| {b} | {u} | {n} |" for b, u, n in sorted(rows)]
            lines.append("")
    text = "\n".join(lines)
    print(text)
    if report:
        report.write_text(text + "\n")
    return 1 if failed else 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("record")
    r.add_argument("books", nargs="*", type=Path)
    r.add_argument("--jobs", type=int, default=4)
    r.add_argument("--reuse-cache", action="store_true",
                   help="serve files already in ~/.cache instead of downloading them again "
                        "(their size is then read from the server; no SHA-256)")
    c = sub.add_parser("check")
    c.add_argument("--report", type=Path)
    args = ap.parse_args()

    manifest = json.loads(MANIFEST.read_text()) if MANIFEST.exists() else {"books": {}}
    if args.cmd == "check":
        return check(manifest, args.report)

    books = [b.resolve() for b in args.books] or sorted(p for p in (ROOT / "books").iterdir() if p.is_dir())
    with ThreadPoolExecutor(args.jobs) as pool:
        reuse = Path.home() / ".cache" if args.reuse_cache else None
        entries = dict(zip((b.name for b in books), pool.map(lambda b: record(b, reuse), books)))
    manifest["books"].update(entries)
    manifest["books"] = dict(sorted(manifest["books"].items()))
    manifest["recorded"] = str(date.today())
    MANIFEST.write_text(json.dumps(manifest, indent=1, ensure_ascii=False) + "\n")
    errors = [b for b, e in entries.items() if "error" in e]
    print(f"wrote {MANIFEST.relative_to(ROOT)}; errors: {errors or 'none'}")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
