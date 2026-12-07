# Gerber and Green, *Field Experiments* — data and original code

<img src="cover.jpg" alt="Cover of Field Experiments" width="180" align="right">

Alan S. Gerber and Donald P. Green, *Field Experiments: Design, Analysis,
and Interpretation* (W. W. Norton, 2012). Data and code: Yale ISPS Dataverse,
<https://doi.org/10.60600/YU/VUH8KD>

**Status: groundwork only.** The book's data and the authors' code are in
place; the StatsPAI version of its examples and the check against Stata 18
are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python ffe_data.py      # downloads the data once into ~/.cache/ffe-data (42 MB)
```

```python
from ffe_data import read
df = read("Gerber_Green_APSRsubset_2005")     # stem alone: picks the .dta file
df = read("GerberGreenBook_Chapter3_Table_3_1.csv")
```

The authors deposited the data of the book's examples and exercises, with
their R scripts, on Yale's ISPS Dataverse (doi:10.60600/YU/VUH8KD). The
dataset is pinned at version 4.0 by its Dataverse file ids;
[`ffe_data.py`](ffe_data.py) downloads each file from
`https://dataverse.yale.edu/api/access/datafile/<id>` into `~/.cache/ffe-data`
(or `$FFE_CACHE`). For the tables Dataverse converted to tab-separated text
on upload, it asks for the original file the authors uploaded
(`?format=original`: Stata `.dta`, `.csv` or `.RData`). The Dataverse lists
"Custom Dataset Terms" as its terms of use and asks nothing before a
download. Yale's server is slow (the first download took 12 minutes).

A data set is named by its file name. Nine tables were uploaded twice, as
`.dta` and as `.csv`; both are kept, and `read(stem)` picks the `.dta`.
Files named `GerberGreenBook_Chapter<N>_...` belong to chapter N; the others
are named after the study they come from.

| File | Rows × cols |
|---|---|
| `Angrist_et_al_AER_2006.dta` | 4,044 × 15 |
| `Arceneaux_AAAPSSsubset_2005.dta` | 9,712 × 24 |
| `Bertrand_Mullainathan_AEA_2004.dta` | 4,870 × 4 |
| `Bhavnani_APSR_2009.dta` | 227 × 4 |
| `Camerer_JPEsubset_1998.csv` | 34 × 4 |
| `Camerer_JPEsubset_1998.dta` | 34 × 4 |
| `Campbell_Goldstein_MetaAnalysis.dta` | 4 × 4 |
| `Campbell_WorkingPaper_2009.dta` | 719 × 9 |
| `Chapter_11_Dupas_2010_Dataset.csv` | 1,120 × 3 |
| `Clingingsmith_et_al_QJE_2009dta.dta` | 958 × 8 |
| `Dupas_WorkingPaper_2010.dta` | 4 × 3 |
| `Fieldhouse_et_al_unpublished_2010_expanded.dta` | 15,300 × 6 |
| `Gendelman_2004.csv` | 18 × 5 |
| `Gendelman_2004.dta` | 18 × 5 |
| `Gerber_et_al_APSR_2008.dta` | 344,084 × 7 |
| `Gerber_Green_AAAPSS_2005.csv` | 940,715 × 4 |
| `Gerber_Green_AAAPSS_2005.dta` | 940,715 × 4 |
| `Gerber_Green_APSRsubset_2005.dta` | 31,098 × 25 |
| `GerberGreebBook_Chapter9_Rosen.dta` | 400 × 4 |
| `GerberGreenBook_Chapter10_Table_10_1.csv` | 6 × 11 |
| `GerberGreenBook_Chapter11_Table_11_2.csv` | 7 × 6 |
| `GerberGreenBook_Chapter11_Table_11_3.csv` | 26 × 10 |
| `GerberGreenBook_Chapter12_Table_12_2.csv` | 4 × 4 |
| `GerberGreenBook_Chapter12_Table_12_3.csv` | 4 × 4 |
| `GerberGreenBook_Chapter12_Table_12_4.csv` | 4 × 4 |
| `GerberGreenBook_Chapter12_Table_12_5.csv` | 6 × 8 |
| `GerberGreenBook_Chapter12_Table_12_7.csv` | 5 × 6 |
| `GerberGreenBook_Chapter12_Table_12_8.csv` | 5 × 5 |
| `GerberGreenBook_Chapter2_HowToRandomize_7treat2.RData` | 7 × 1 |
| `GerberGreenBook_Chapter2_Table_2_1.csv` | 7 × 4 |
| `GerberGreenBook_Chapter2_Table_2_2.csv` | 7 × 4 |
| `GerberGreenBook_Chapter3_Donations.csv` | 20 × 2 |
| `GerberGreenBook_Chapter3_Exercise_3_5.csv` | 7 × 3 |
| `GerberGreenBook_Chapter3_Exercise_3_5.dta` | 7 × 3 |
| `GerberGreenBook_Chapter3_Table_3_1.csv` | 13 × 2 |
| `GerberGreenBook_Chapter3_Table_3_2.csv` | 22 × 3 |
| `GerberGreenBook_Chapter3_Table_3_3.csv` | 14 × 4 |
| `GerberGreenBook_Chapter3_Table_3_4.csv` | 14 × 4 |
| `GerberGreenBook_Chapter3_Table_3_5.csv` | 14 × 3 |
| `GerberGreenBook_Chapter3_Table_3_6.csv` | 12 × 6 |
| `GerberGreenBook_Chapter3_Table_3_7.csv` | 12 × 6 |
| `GerberGreenBook_Chapter4_Combined_Table_4_1_4_2.dta` | 40 × 21 |
| `GerberGreenBook_Chapter4_Exercises_4-5.csv` | 40 × 6 |
| `GerberGreenBook_Chapter4_Exercises_4-5.dta` | 40 × 6 |
| `GerberGreenBook_Chapter4_Simulated_TeacherOutput.dta` | 100,000 × 15 |
| `GerberGreenBook_Chapter4_Simulated_Teacheroutputblock.dta` | 100,000 × 21 |
| `GerberGreenBook_Chapter4_Simulated_Teacheroutputblockweak.dta` | 100,000 × 21 |
| `GerberGreenBook_Chapter4_Table_4_1.csv` | 40 × 6 |
| `GerberGreenBook_Chapter4_Table_4_2.csv` | 40 × 7 |
| `GerberGreenBook_Chapter5_Table_5_1.csv` | 9 × 6 |
| `GerberGreenBook_Chapter6_ft19_mss_repdata.dta` | 743 × 200 |
| `GerberGreenBook_Chapter6_Simulated_Downstream_Data.dta` | 32 × 11 |
| `GerberGreenBook_Chapter6_Table_6_1.csv` | 10 × 8 |
| `GerberGreenBook_Chapter6_Table_6_4.csv` | 32 × 8 |
| `GerberGreenBook_Chapter7_Table_7_1.csv` | 8 × 7 |
| `GerberGreenBook_Chapter7_Table_7_2.csv` | 8 × 8 |
| `GerberGreenBook_Chapter7_Table_7_7.csv` | 4 × 8 |
| `GerberGreenBook_Chapter8_Exercise_9c.csv` | 100 × 8 |
| `GerberGreenBook_Chapter8_Table_8_1.csv` | 3 × 5 |
| `GerberGreenBook_Chapter8_Table_8_2.csv` | 5 × 4 |
| `GerberGreenBook_Chapter8_Table_8_3.csv` | 5 × 9 |
| `GerberGreenBook_Chapter8_Table_8_4_8_5.dta` | 30 × 16 |
| `GerberGreenBook_Chapter8_Table_8_6.csv` | 2 × 5 |
| `GerberGreenBook_Chapter8_Table_8_7.csv` | 8 × 10 |
| `GerberGreenBook_Chapter8_Table_8_8.csv` | 8 × 7 |
| `GerberGreenBook_Chapter8_Table_8_9.csv` | 3 × 4 |
| `GerberGreenBook_Chapter9_Data_Figure_9_1.dta` | 200 × 10 |
| `GerberGreenBook_Chapter9_Table_9_1.csv` | 2 × 5 |
| `GerberGreenBook_Chapter9_Table_9_2.csv` | 2 × 9 |
| `Guan_Green_CPS_2006.dta` | 4,024 × 4 |
| `Hough_WorkingPaper_2010.csv` | 26 × 8 |
| `Hough_WorkingPaper_2010.dta` | 26 × 8 |
| `Howell_Peterson_BIP_2002.csv` | 1,851 × 4 |
| `Howell_Peterson_BIP_2002.dta` | 1,851 × 4 |
| `Hyde_POP_2012.csv` | 1,971 × 3 |
| `Hyde_POP_2012.dta` | 1,971 × 3 |
| `Middleton_Rogers_AI_2010.csv` | 65 × 3 |
| `Middleton_Rogers_AI_2010.dta` | 65 × 3 |
| `Mullainathan_et_al_BookChapterSubset_2010.csv` | 1,000 × 3 |
| `OBrien_Patsiorkovski_ICPSR_1999.dta` | 462 × 8 |
| `Rind_Bordia_JASP_1996.dta` | 89 × 5 |
| `Titiunik_WorkingPaper_2010.dta` | 124 × 6 |
| `Titiunik_WorkingPaper_2010_ch3.dta` | 66 × 3 |

## Original code

[`original/`](original/), 25 files: the authors' R scripts (23) and two
do-files from the same Dataverse dataset, named by the box, table, figure or
exercise they reproduce.

## Gaps

- The Dataverse also holds the book's online appendices and errata as PDFs;
  they are neither data nor code and are not kept.
- Not every data file has a script: chapter 12's tables, for one, come
  without code.
