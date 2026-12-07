# Greene, *Econometric Analysis* — data and original code

<img src="cover.jpg" alt="Cover of Econometric Analysis" width="180" align="right">

William H. Greene, *Econometric Analysis* (8th ed., Pearson, 2018).
Book page: <https://pages.stern.nyu.edu/~wgreene/Text/Frame1.htm>

**Status: groundwork only.** The book's data and the available code are in
place; the StatsPAI version of its examples and the check against Stata 18
are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python gr_data.py      # downloads the data once into ~/.cache/greene-data
```

```python
from gr_data import read, names
df = read("F4.1")      # Monet paintings
names()                # every table: "F1.1", ..., "F21.1", "C.1"
```

Greene serves the data tables of the 7th and 8th editions as CSV files on
his page <https://pages.stern.nyu.edu/~wgreene/Text/Edition7/tablelist8new.htm>,
which also defines every variable. [`gr_data.py`](gr_data.py) downloads them
into `~/.cache/greene-data` (or `$GREENE_CACHE`), 3.7 MB in all. For four
tables the page links to other sites, and the module follows those links:
F3.2 and F7.1 come from the Journal of Applied Econometrics data archive
(Koop and Tobias 2004; Riphahn, Wambach and Million 2003), and F9.2 and
F10.1 come from Wiley's companion page for Baltagi's *Econometric Analysis
of Panel Data*. None of these sources is versioned, so nothing can be pinned.

`read` keeps Greene's (upper-case) variable names. Two tables are
assembled the way Greene's page describes them:

- F3.2: the time-varying file with the time-invariant columns merged on the
  person id.
- F7.1: the JAE file plus Greene's two added columns, `NUMOBS` (rows per
  person) and `NEWHSAT` (`HSAT` with its 40 values between 6 and 7 set to 7).

Two files hold extra rows that Greene's notes tell you to drop. F4.4 keeps
35 holding companies after the 123 firms of Christensen and Greene. F6.2
keeps aggregates after the 145 firms. `read` returns these rows unchanged.

| Table | Contents | Rows × cols |
|---|---|--:|
| F1.1 | Consumption and Income, 10 Yearly Observations, 2000-2009 | 10 × 3 |
| F2.1 | Consumption and Income, 11 Yearly Observations, 1940-1950 | 11 × 4 |
| F2.2 | The U.S. Gasoline Market, 52 Yearly Observations, 1953-2004 | 52 × 11 |
| F3.1 | U.S. Investment Data, 15 Yearly Observations, 2000-2014 | 15 × 8 |
| F3.2 | Koop and Tobias (2004) labor market Experience Data (JAE archive) | 17,919 × 10 |
| F4.1 | Data on Sales of Monet Paintings (430 observations) | 430 × 6 |
| F4.2 | The Longley Data, 15 Yearly Observations, 1947-1962 | 16 × 5 |
| F4.3 | Movie Buzz Data (62 Observations) | 62 × 13 |
| F4.4 | Cost Function, 158 1970 Cross Section Firm Level Observations | 158 × 10 |
| F4.5 | Filipelli Test Data (NIST) | 82 × 2 |
| F5.1 | Labor Supply Data From Mroz (1987), 753 Observations | 753 × 19 |
| F5.2 | Macroeconomics Data Set, Quarterly, 1950I to 2000IV, 204 Quarterly Observations | 204 × 14 |
| F5.3 | Production Data For SIC 33: Primary Metals, 27 Statewide Observations | 27 × 4 |
| F6.1 | Cost Data for U.S. Airlines, 90 Observations On 6 Firms For 15 Years, 1970-1984 | 90 × 6 |
| F6.2 | Cost Function Data, 145 U.S. Electricity Producers, 1955 Data; Nerlove | 159 × 10 |
| F6.3 | World Health Organization panel: health care attainment, 1993-1997 | 840 × 16 |
| F6.4 | Solow's technological change data, 41 yearly observations, 1909-1949 | 41 × 4 |
| F6.5 | Yearly Data on Baseball Attendance | 468 × 7 |
| F7.1 | German Health Care Data, Unbalanced Panel, 7,293 Individuals, 27,326 Observations (JAE archive) | 27,326 × 27 |
| F7.2 | Statewide Data on Transportation Equipment Manufacturing, 25 Observations | 25 × 5 |
| F7.3 | Expenditure and Default Data, 13,444 observations | 13,444 × 14 |
| F8.1 | Cornwell and Rupert, Labor Market Data, 595 Individuals, 7 years | 4,165 × 12 |
| F9.1 | Income and Expenditure Data. 100 Cross Section Observations | 100 × 7 |
| F9.2 | Baltagi and Griffin OECD gasoline consumption data. 18 OECD countries, 19 years (Wiley, Baltagi) | 342 × 6 |
| F10.1 | Munnell Productivity Data, 48 Continental U.S. States, 17 years, 1970 to 1986 (Wiley, Baltagi) | 816 × 11 |
| F10.2 | Manufacturing Costs, U.S. Economy, 25 Yearly Observations, 1947-1971 | 25 × 10 |
| F10.3 | Kleins Model I , 22 Yearly Observations, 1920 to 1941 | 22 × 10 |
| F10.4 | Grunfeld Investment Data, 200 Yearly Observations On 10 Firms For 1935-1954 | 200 × 5 |
| F13.1 | Dahlberg and Johanssen - Municipal Expenditure Data, Data From 265 Municipalities for 9 Years, 1979-1987, 2385 Observations | 2,385 × 5 |
| F14.1 | Program Effectiveness, 32 Cross Section Observations | 32 × 5 |
| F14.2 | Spanish Dairy Farm Production Data Balanced Panel 247 farms, 6 years (1993-1998), 1482 Observations | 1,482 × 29 |
| F17.1 | Burnett Analysis of Liberal Arts College Gender Economics Courses, 132 Observations | 132 × 11 |
| F17.2 | Fair, Redbook Survey on Extramarital Affairs, 6,366 Observations | 6,366 × 14 |
| F18.1 | Fair's (1977) Extramarital Affairs Data, 601 Cross Section observations | 601 × 15 |
| F18.2 | Data Used to Study Travel Mode Choice, 840 Observations On 4 Modes For 210 Individuals | 840 × 7 |
| F18.3 | Ship Accidents, 40 Observations On 5 Types In 4 Vintages And 2 Service Periods | 40 × 14 |
| F18.4 | Choice Data on Stated Choice Experiment for California Utilities. 361 individuals, unbalanced panel data, 8 to 12 choice situations (most are 12), 4 alternatives in each choice task. Total 17,232 observations | 17,232 × 10 |
| F19.1 | Panel Data on Costs for Swiss Railroads, 50 firms, 605 observations, unbalanced panel | 605 × 21 |
| F19.2 | Strike Duration Data, 63 Observations In 9 years, 1968-1976 | 62 × 2 |
| F19.3 | LaLonde (1986) Earnings Data, 2,490 Control Observations and 185 Treatment Observations | 2,675 × 15 |
| F20.1 | Bollerslev and Ghysels Exchange Rate Data, 1,974 daily observations | 1,974 × 1 |
| F21.1 | Money, Output, And Price Deflator Data, 136 Quarterly Observations, 1950-1983 | 136 × 4 |
| C.1 | Observations on Income and Education, 20 Observations | 20 × 3 |

## Original code

Greene's own computations use NLOGIT, and he publishes no code.
[`original/`](original/) holds Solomon Negash's R replications of the
examples of Chapters 1, 2, 3 and 5. Each file is one web page from
<https://solomonegash.com/econometrics/greene8/>, with the printed output
kept as `##` comment lines. They are the only four of his 20 chapter pages
that still exist; the rest return 404.

## Gaps

- F15.1 (Bertschek and Lechner, binary choice panel of 1,270 firms) is
  proprietary and not published.
- The R code covers Chapters 1, 2, 3 and 5 only. No code exists for the
  other chapters.
