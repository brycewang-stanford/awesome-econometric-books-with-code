"""Load the data of Molak, *Causal Inference and Discovery in Python* (Packt, 2023).

The publisher's GitHub repository for the book
(https://github.com/PacktPublishing/Causal-Inference-and-Discovery-in-Python)
keeps the data its notebooks read in ``data/``. This module downloads those
files, at commit 6955808 (pinned below), once into ``~/.cache/cidp-data``
(override with ``CIDP_CACHE``).

``read("hillstrom_clean")`` returns a CSV file as the notebooks read it
(``pd.read_csv`` with default options). ``label_mapping()`` returns the
Hillstrom treatment codes (``hillstrom_clean_label_mapping.json``), and
``path("shpitser_thesis1.grapl")`` gives a causal graph (Shpitser's thesis,
Fig. 4.1) kept in the same folder, which no notebook reads. ``names()`` lists
the CSV data sets.

Chapters 1-8, 13 and 14 simulate their data in the notebooks. Chapters 9, 10
and 11 read files, several of which ``Extras_01__DGPs.ipynb`` makes.

    python cidp_data.py      # downloads everything and lists the data sets
"""

from __future__ import annotations

import json
import os
import time
import urllib.request
from pathlib import Path

import pandas as pd

COMMIT = "69558086033808502c449f1dc72d7af9cae4746f"
BASE = ("https://raw.githubusercontent.com/PacktPublishing/"
        f"Causal-Inference-and-Discovery-in-Python/{COMMIT}/data/")
CACHE = Path(os.environ.get("CIDP_CACHE", Path.home() / ".cache" / "cidp-data"))

# CSV data set -> where the book's notebooks use it
DATASETS = {
    "ch_01_drug_data": "Chapter 9 (Simpson's paradox table of Chapter 1)",
    "ml_earnings": "Chapter 9: meta-learners (made by Extras_01__DGPs.ipynb)",
    "ml_earnings_interaction_train": "Chapters 9-10: meta-learners with an interaction",
    "ml_earnings_interaction_test": "Chapters 9-10: test sample",
    "hillstrom_clean": "Chapters 9-10: Hillstrom e-mail marketing experiment, cleaned",
    "hillstrom_original": "the raw Hillstrom data the cleaned file is built from",
    "manga": "raw input that Extras_01__DGPs.ipynb turns into manga_processed",
    "manga_processed": "Chapter 11.1: causal inference with text (CausalBert)",
    "gt_social_media_data": "Chapter 11.2: synthetic control on social media data (CausalPy)",
    "data_11_no_interaction_train": "made by Extras_01__DGPs.ipynb; no chapter notebook reads it",
    "data_11_no_interaction_test": "made by Extras_01__DGPs.ipynb; no chapter notebook reads it",
    "data_11_with_interaction_train": "made by Extras_01__DGPs.ipynb; no chapter notebook reads it",
    "data_11_with_interaction_test": "made by Extras_01__DGPs.ipynb; no chapter notebook reads it",
}
OTHER = ["hillstrom_clean_label_mapping.json", "shpitser_thesis1.grapl"]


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


def names() -> list[str]:
    return list(DATASETS)


def path(name: str) -> Path:
    """The cached file: a data set name, or one of the non-CSV file names in ``OTHER``."""
    file = name if name in OTHER else f"{name}.csv"
    if name not in DATASETS and name not in OTHER:
        raise KeyError(f"{name!r} is not one of {names() + OTHER}")
    p = CACHE / file
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        p.write_bytes(_download(BASE + file))
    return p


def fetch_all() -> None:
    for name in [*DATASETS, *OTHER]:
        path(name)


def read(name: str) -> pd.DataFrame:
    return pd.read_csv(path(name))


def label_mapping() -> dict[str, int]:
    return json.loads(path("hillstrom_clean_label_mapping.json").read_text())


if __name__ == "__main__":
    fetch_all()
    for name in names():
        print(f"{name:32s} {read(name).shape}")
    print(f"also {', '.join(OTHER)}")
    print(f"data in {CACHE}")
