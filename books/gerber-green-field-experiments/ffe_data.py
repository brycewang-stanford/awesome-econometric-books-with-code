"""Load the data of Gerber and Green, *Field Experiments: Design, Analysis, and Interpretation* (W. W. Norton, 2012).

The authors publish the data and R scripts of the book's examples and
exercises on Yale's ISPS Dataverse, doi:10.60600/YU/VUH8KD
(https://doi.org/10.60600/YU/VUH8KD). This module uses version 4.0 of that
dataset: Dataverse file ids never change, so the list below pins it. Files
are fetched from ``https://dataverse.yale.edu/api/access/datafile/<id>``;
for the tables Dataverse converted to tab-separated text on upload, the
original file the authors uploaded (Stata ``.dta``, ``.csv`` or ``.RData``)
is requested with ``?format=original``. The files are cached in
``~/.cache/ffe-data`` (override with ``FFE_CACHE``).

The Dataverse lists "Custom Dataset Terms" as its terms of use and asks no
questions before a download.

A data set is named by its file name, e.g. ``"GerberGreenBook_Chapter3_Table_3_1.csv"``;
the stem alone works when it is unique, and picks the ``.dta`` file when the
authors uploaded the same table both as ``.dta`` and ``.csv``:

    from ffe_data import read
    df = read("Gerber_Green_APSRsubset_2005")   # the New Haven canvassing experiment, ch. 5

``python ffe_data.py`` downloads everything and lists the data sets.
"""

from __future__ import annotations

import os
import time
import urllib.request
from pathlib import Path

import pandas as pd

API = "https://dataverse.yale.edu/api/access/datafile/"
CACHE = Path(os.environ.get("FFE_CACHE", Path.home() / ".cache" / "ffe-data"))

# (Dataverse file id, file name, converted to .tab by Dataverse on upload?)
FILES = [
    (42328, "Angrist_et_al_AER_2006.dta", True),
    (42260, "Arceneaux_AAAPSSsubset_2005.dta", True),
    (42362, "Bertrand_Mullainathan_AEA_2004.dta", True),
    (42369, "Bhavnani_APSR_2009.dta", True),
    (42287, "Camerer_JPEsubset_1998.csv", True),
    (42257, "Camerer_JPEsubset_1998.dta", True),
    (42373, "Campbell_Goldstein_MetaAnalysis.dta", True),
    (42276, "Campbell_WorkingPaper_2009.dta", True),
    (42278, "Chapter_11_Dupas_2010_Dataset.csv", True),
    (42299, "Clingingsmith_et_al_QJE_2009dta.dta", True),
    (42326, "Dupas_WorkingPaper_2010.dta", True),
    (42348, "Fieldhouse_et_al_unpublished_2010_expanded.dta", True),
    (42253, "Gendelman_2004.csv", True),
    (42327, "Gendelman_2004.dta", True),
    (42254, "Gerber_et_al_APSR_2008.dta", True),
    (42295, "Gerber_Green_AAAPSS_2005.csv", True),
    (42256, "Gerber_Green_AAAPSS_2005.dta", True),
    (42334, "Gerber_Green_APSRsubset_2005.dta", True),
    (42255, "GerberGreebBook_Chapter9_Rosen.dta", True),
    (42270, "GerberGreenBook_Chapter10_Table_10_1.csv", True),
    (42297, "GerberGreenBook_Chapter11_Table_11_2.csv", True),
    (42284, "GerberGreenBook_Chapter11_Table_11_3.csv", True),
    (42347, "GerberGreenBook_Chapter12_Table_12_2.csv", False),
    (42324, "GerberGreenBook_Chapter12_Table_12_3.csv", False),
    (42301, "GerberGreenBook_Chapter12_Table_12_4.csv", False),
    (42349, "GerberGreenBook_Chapter12_Table_12_5.csv", True),
    (42375, "GerberGreenBook_Chapter12_Table_12_7.csv", False),
    (42292, "GerberGreenBook_Chapter12_Table_12_8.csv", False),
    (42259, "GerberGreenBook_Chapter2_HowToRandomize_7treat2.RData", True),
    (42291, "GerberGreenBook_Chapter2_Table_2_1.csv", True),
    (42329, "GerberGreenBook_Chapter2_Table_2_2.csv", True),
    (42300, "GerberGreenBook_Chapter3_Donations.csv", True),
    (42281, "GerberGreenBook_Chapter3_Exercise_3_5.csv", True),
    (42258, "GerberGreenBook_Chapter3_Exercise_3_5.dta", True),
    (42314, "GerberGreenBook_Chapter3_Table_3_1.csv", True),
    (42381, "GerberGreenBook_Chapter3_Table_3_2.csv", True),
    (42294, "GerberGreenBook_Chapter3_Table_3_3.csv", True),
    (42353, "GerberGreenBook_Chapter3_Table_3_4.csv", True),
    (42312, "GerberGreenBook_Chapter3_Table_3_5.csv", True),
    (42283, "GerberGreenBook_Chapter3_Table_3_6.csv", True),
    (42370, "GerberGreenBook_Chapter3_Table_3_7.csv", True),
    (42335, "GerberGreenBook_Chapter4_Combined_Table_4_1_4_2.dta", True),
    (42310, "GerberGreenBook_Chapter4_Exercises_4-5.csv", True),
    (42332, "GerberGreenBook_Chapter4_Exercises_4-5.dta", True),
    (42350, "GerberGreenBook_Chapter4_Simulated_TeacherOutput.dta", True),
    (42305, "GerberGreenBook_Chapter4_Simulated_Teacheroutputblock.dta", True),
    (42376, "GerberGreenBook_Chapter4_Simulated_Teacheroutputblockweak.dta", True),
    (42368, "GerberGreenBook_Chapter4_Table_4_1.csv", True),
    (42357, "GerberGreenBook_Chapter4_Table_4_2.csv", True),
    (42330, "GerberGreenBook_Chapter5_Table_5_1.csv", True),
    (42343, "GerberGreenBook_Chapter6_ft19_mss_repdata.dta", True),
    (42344, "GerberGreenBook_Chapter6_Simulated_Downstream_Data.dta", True),
    (42280, "GerberGreenBook_Chapter6_Table_6_1.csv", True),
    (42309, "GerberGreenBook_Chapter6_Table_6_4.csv", True),
    (42354, "GerberGreenBook_Chapter7_Table_7_1.csv", True),
    (42286, "GerberGreenBook_Chapter7_Table_7_2.csv", True),
    (42265, "GerberGreenBook_Chapter7_Table_7_7.csv", True),
    (42339, "GerberGreenBook_Chapter8_Exercise_9c.csv", True),
    (42352, "GerberGreenBook_Chapter8_Table_8_1.csv", True),
    (42380, "GerberGreenBook_Chapter8_Table_8_2.csv", True),
    (42371, "GerberGreenBook_Chapter8_Table_8_3.csv", True),
    (42273, "GerberGreenBook_Chapter8_Table_8_4_8_5.dta", True),
    (42279, "GerberGreenBook_Chapter8_Table_8_6.csv", True),
    (42359, "GerberGreenBook_Chapter8_Table_8_7.csv", True),
    (42293, "GerberGreenBook_Chapter8_Table_8_8.csv", True),
    (42285, "GerberGreenBook_Chapter8_Table_8_9.csv", True),
    (42315, "GerberGreenBook_Chapter9_Data_Figure_9_1.dta", True),
    (42290, "GerberGreenBook_Chapter9_Table_9_1.csv", False),
    (42308, "GerberGreenBook_Chapter9_Table_9_2.csv", False),
    (42342, "Guan_Green_CPS_2006.dta", True),
    (42318, "Hough_WorkingPaper_2010.csv", True),
    (42311, "Hough_WorkingPaper_2010.dta", True),
    (42361, "Howell_Peterson_BIP_2002.csv", True),
    (42346, "Howell_Peterson_BIP_2002.dta", True),
    (42372, "Hyde_POP_2012.csv", True),
    (42356, "Hyde_POP_2012.dta", True),
    (42296, "Middleton_Rogers_AI_2010.csv", True),
    (42320, "Middleton_Rogers_AI_2010.dta", True),
    (42351, "Mullainathan_et_al_BookChapterSubset_2010.csv", True),
    (42331, "OBrien_Patsiorkovski_ICPSR_1999.dta", True),
    (42341, "Rind_Bordia_JASP_1996.dta", True),
    (42333, "Titiunik_WorkingPaper_2010.dta", True),
    (42262, "Titiunik_WorkingPaper_2010_ch3.dta", True),
]
_BY_NAME = {name: (fid, tab) for fid, name, tab in FILES}


def _download(url: str, tries: int = 4) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(request, timeout=600) as r:
                return r.read()
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(3 ** attempt)
    raise RuntimeError("unreachable")


def names() -> list[str]:
    return [name for _, name, _ in FILES]


def _resolve(name: str) -> str:
    if name in _BY_NAME:
        return name
    matches = [n for n in _BY_NAME if n.rsplit(".", 1)[0] == name]
    if not matches:
        raise KeyError(f"unknown data set {name!r}; see names()")
    dta = [n for n in matches if n.endswith(".dta")]
    return (dta or matches)[0]


def path(name: str) -> Path:
    name = _resolve(name)
    p = CACHE / name
    if not p.exists():
        fid, tab = _BY_NAME[name]
        CACHE.mkdir(parents=True, exist_ok=True)
        data = _download(f"{API}{fid}" + ("?format=original" if tab else ""))
        p.write_bytes(data)
    return p


def fetch_all() -> None:
    """Download every data file (once)."""
    for name in names():
        path(name)


def read(name: str) -> pd.DataFrame:
    """A data set as a DataFrame (``.dta``: value labels not applied)."""
    p = path(name)
    if p.suffix == ".dta":
        return pd.read_stata(p, convert_categoricals=False)
    if p.suffix == ".RData":
        import warnings

        import rdata
        with warnings.catch_warnings():   # the file declares no string encoding
            warnings.simplefilter("ignore", UserWarning)
            objects = rdata.read_rda(p)
        value = next(iter(objects.values()))
        return value if isinstance(value, pd.DataFrame) else pd.DataFrame(value)
    return pd.read_csv(p)


if __name__ == "__main__":
    fetch_all()
    for n in names():
        d = read(n)
        print(f"{n:62s} {d.shape[0]:>7d} x {d.shape[1]}")
    print(f"{len(FILES)} data sets in {CACHE}")
