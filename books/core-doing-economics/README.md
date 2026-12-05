# CORE Econ, *Doing Economics* — in StatsPAI

<img src="cover.jpg" alt="Cover of Doing Economics" width="180" align="right">

CORE Econ, *Doing Economics: Empirical Projects* (Eileen Tipoe and Ralf
Becker; online at
[books.core-econ.org/doing-economics](https://books.core-econ.org/doing-economics/index.html),
CC BY-NC-ND), twelve projects that teach data handling and descriptive
statistics with real data. The book's Python walk-throughs are the
notebooks of [github.com/aeturrell/core_python](https://github.com/aeturrell/core_python)
(MIT), used here at commit `2cd1989`, whose data files match them. Here
every walk-through step that produces a number is redone with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) (where it has a
function for it; pandas and NumPy otherwise) and checked against Stata 18,
one number at a time.

**Parity with Stata: 104 of 105 results identical.** The ❌ is not a
wrong number but a different definition: `sp.inequality_index(index="gini")`
returns the bias-corrected Gini, *n*/(*n* − 1) times the plug-in Gini that
the book (and Stata's `ineqdeco`) reports, and has no option for the
latter (Project 5). The book's Gini coefficients themselves agree.
Compared: quantiles and shares, means, standard deviations, variances and
counts by group, cross-tabulations and their row/column shares,
correlation matrices, one-sample, paired, two-sample and Welch t-tests,
Lorenz curves and Gini coefficients, index numbers (the HDI recomputed,
an own index and its ranking), weighted and winsorised means, Cronbach's
alpha, and the empirical-CDF income percentile. Full report:
[`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-core-doing-economics-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-core-doing-economics-done.md).

## Run it

```bash
pip install statspai jupytext
python ce_data.py               # downloads the data once (about 25 MB)
python ch08_life_satisfaction.py   # or open notebooks/ch08_life_satisfaction.ipynb
```

**Where the data come from.** [`ce_data.py`](ce_data.py) downloads the
book's data files from the `core_python` repository at the fixed commit
into `~/.cache/doing-economics` (or `$CORE_CACHE`). Project 1 reads NASA's
GISTEMP table, which the book takes live and NASA revises every month;
here it is the Wayback Machine copy of 3 March 2024. The do-files in
[`stata/`](stata/) read the same cache (`ce_setup.do`). The book's
notebooks are in [`original/`](original/).

## Projects

| Ch. | Project | Results | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 1 | [Measuring climate change](ch01_climate.py) | 1951–1980 quantiles, shares of hot and cold months, seasonal means and variances by period, CO2–temperature correlation | [ipynb](notebooks/ch01_climate.ipynb) | [do](stata/ch01.do) | 5/5 ✅ |
| 2 | [Public goods experiments](ch02_public_goods.py) | statistics of contributions per period across 16 cities, two-sample and paired t-tests | [ipynb](notebooks/ch02_public_goods.ipynb) | [do](stata/ch02.do) | 4/4 ✅ |
| 3 | [The sugar tax](ch03_sugar_tax.py) | counts and cross-tabs, mean prices by tax, store type and period, price changes, paired / one-sample / Welch t-tests, point-of-sale means | [ipynb](notebooks/ch03_sugar_tax.ipynb) | [do](stata/ch03.do) | 10/10 ✅ |
| 4 | [Measuring wellbeing](ch04_gdp_hdi.py) | GDP components and 2015 shares, the HDI recomputed, an own index from World Bank data and its ranking | [ipynb](notebooks/ch04_gdp_hdi.ipynb) | [do](stata/ch04.do) | 7/7 ✅ |
| 5 | [Lorenz curves and Gini coefficients](ch05_inequality.py) | cumulative decile shares, Gini coefficients of 4,799 country-years and their distribution, medicines, girls in primary school | [ipynb](notebooks/ch05_inequality.ipynb) | [do](stata/ch05.do) | 6/7 ✅ · 1 ❌ |
| 6 | [Management practices](ch06_management.py) | scores and ranks by country, Chile's histogram, means with error bars, scores by ownership and size | [ipynb](notebooks/ch06_management.ipynb) | [do](stata/ch06.do) | 8/8 ✅ |
| 7 | [Supply and demand](ch07_supply_demand.py) | watermelon price, crop and harvest in levels | [ipynb](notebooks/ch07_supply_demand.ipynb) | [do](stata/ch07.do) | 1/1 ✅ |
| 8 | [Non-monetary cost of unemployment](ch08_life_satisfaction.py) | European Values Study cleaning, income percentiles, employment shares, means by gender and wave, correlation matrix, employment gaps in life satisfaction and their standard errors, Welch t-test | [ipynb](notebooks/ch08_life_satisfaction.ipynb) | [do](stata/ch08.do) | 10/10 ✅ |
| 9 | [Credit-excluded households](ch09_credit.py) | cross-tabs, applicant status, discouraged and credit-constrained households, six Welch t-tests, loan length, interest rates, lenders by location | [ipynb](notebooks/ch09_credit.ipynb) | [do](stata/ch09.do) | 20/20 ✅ |
| 10 | [Banking systems](ch10_banking.py) | deposits by region and income group, population-weighted accounts, winsorised means, risk-weighted assets t-tests by region | [ipynb](notebooks/ch10_banking.ipynb) | [do](stata/ch10.do) | 14/14 ✅ |
| 11 | [Willingness to pay](ch11_wtp.py) | attitude scales, item correlations, Cronbach's alpha, balance by format, average WTP and its correlates, referendum votes by cost, Welch t-test | [ipynb](notebooks/ch11_wtp.ipynb) | [do](stata/ch11.do) | 16/16 ✅ |
| 12 | [The Hong Kong cash handout](ch12_hong_kong.py) | cumulative income shares with and without the handout, Gini coefficients, real incomes | [ipynb](notebooks/ch12_hong_kong.ipynb) | [do](stata/ch12.do) | 3/3 ✅ |

**How the numbers compare with the book's.** The scripts follow the
book's Python notebooks; where a pandas or pingouin default has no direct
Stata counterpart, the chapter says so:

- Quantiles use NumPy's and pandas' linear interpolation:
  `sp.sumstats(percentile_method="linear")` and `cefit.q7` here, and the
  book-local [`pq7.ado`](stata/pq7.ado) in Stata.
- pingouin's `ttest` applies Welch's test when the two samples differ in
  size and Student's otherwise; the scripts make the same choice with
  `sp.ttest(unequal=...)`, and the do-files with `ttest, unequal`
  (Satterthwaite degrees of freedom, as pingouin). Project 11's 5%
  confidence interval (`confidence=0.05` in the book) is outside the range
  Stata's `ttest` accepts; the do-file computes it from the standard error.
- The Gini coefficient is the book's plug-in formula (`cefit.gini_book`;
  Projects 5 and 12); `sp.inequality_index` is shown next to it.
- StatsPAI has no Cronbach's alpha; Project 11 computes it from its
  formula (Stata `alpha, asis`).
- Group statistics follow pandas `groupby`: missing group keys are
  dropped, and a group's standard deviation is left out when it has one
  observation. Where the book keeps a "missing" group (Project 9's lender
  tables) or truncates mean loan lengths to whole days, the chapter says
  what is done instead.
- **Left out**: plots (every number behind them is checked), Project 12's
  satisfaction surveys (plots only) and its Wikipedia scraping example,
  and Project 7's Part 7.2, which draws Suits's published supply and
  demand equations without estimating anything.
