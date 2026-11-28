"""Load the Mixtape's datasets, the Python twin of the book's R helper.

The book reads every file from Scott Cunningham's public GitHub repository::

    read_data <- function(df)
      haven::read_dta(paste0("https://github.com/scunning1975/mixtape/raw/master/", df))

``read_data`` does the same and keeps a copy under ``~/.cache/mixtape-data``
(override with ``MIXTAPE_CACHE``), so each file is downloaded once. Value
labels and dates are not converted: variables keep the numbers Stata uses
(a ``%td`` date stays a count of days since 1 January 1960, as in a Stata
regression; a pandas datetime column would enter a formula as one dummy per
date).
"""

from __future__ import annotations

import os
import urllib.request
from pathlib import Path

import pandas as pd

BASE = "https://github.com/scunning1975/mixtape/raw/master/"
CACHE = Path(os.environ.get("MIXTAPE_CACHE", Path.home() / ".cache" / "mixtape-data"))


def read_data(name: str) -> pd.DataFrame:
    """Return the Mixtape dataset ``name`` (e.g. ``"yule.dta"``)."""
    CACHE.mkdir(parents=True, exist_ok=True)
    path = CACHE / name
    if not path.exists():
        urllib.request.urlretrieve(BASE + name, path)
    return pd.read_stata(path, convert_categoricals=False, convert_dates=False)
