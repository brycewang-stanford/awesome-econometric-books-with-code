# Wang and Rozelle, *Causal Inference with AI Agents* — our own book, from the Stanford REAP team

<a href="https://brycewang-stanford.github.io/statspai-book/"><img src="cover.jpg" alt="Cover of Causal Inference with AI Agents" width="200" align="right"></a>

Bryce Wang and Scott Rozelle, *Causal Inference with AI Agents: Empirical
Analysis in Python with StatsPAI* (2026). Written by the team behind this
repository, at the Rural Education Action Program (REAP), Stanford University.

**Free online: [English](https://brycewang-stanford.github.io/statspai-book/) · [中文版《用 AI 智能体做因果推断》](https://brycewang-stanford.github.io/statspai-book/zh/) ·
[PDF](https://brycewang-stanford.github.io/statspai-book/downloads/causal-inference-with-ai-agents.pdf) ·
[EPUB](https://brycewang-stanford.github.io/statspai-book/downloads/causal-inference-with-ai-agents.epub)**

It starts from the randomized experiment and reads every other design against
it: matching, double machine learning, instrumental variables, regression
discontinuity, difference-in-differences, synthetic control, g-methods,
survival and mediation. It also teaches how to direct an AI agent through an
analysis and how to check its work. Each method has its code in Python
(StatsPAI), Stata and R, side by side.

**本仓库的第一本，是我们自己写的。** 斯坦福大学农村教育行动计划（REAP）团队的 Bryce Wang 和 Scott Rozelle 著，
35 章，中英双语，免费在线阅读；Python、Stata、R 三种代码和数据都在这个文件夹里。

## What is here

| | |
|---|---|
| `chNN_*.py` | the Python code of the 35 chapters |
| `stata/`, `r/` | the Stata and R code of the 30 chapters that have it |
| `data/chNN/` | the `.dta` files that the Stata and R code reads |
| `notebooks/`, `notebooks/zh/` | the chapters as notebooks, already run, in English and in Chinese |

## Chapters

| Ch. | Read online | Python | Stata | R | Notebook |
|---:|---|:-:|:-:|:-:|:-:|
| 1 | [Causal Questions in Three Languages](https://brycewang-stanford.github.io/statspai-book/chapters/01-causal-questions.html) | [py](ch01_causal_questions.py) | [do](stata/ch01.do) | [R](r/ch01.R) | [EN](notebooks/ch01_causal_questions.ipynb) · [中文](notebooks/zh/ch01_causal_questions.ipynb) |
| 2 | [Setting Up: StatsPAI, Stata and a Coding Agent](https://brycewang-stanford.github.io/statspai-book/chapters/02-setup.html) | [py](ch02_setup.py) | – | – | [EN](notebooks/ch02_setup.ipynb) · [中文](notebooks/zh/ch02_setup.ipynb) |
| 3 | [A First Analysis, Three Ways](https://brycewang-stanford.github.io/statspai-book/chapters/03-first-analysis.html) | [py](ch03_first_analysis.py) | [do](stata/ch03.do) | [R](r/ch03.R) | [EN](notebooks/ch03_first_analysis.ipynb) · [中文](notebooks/zh/ch03_first_analysis.ipynb) |
| 4 | [Potential Outcomes and Causal Estimands](https://brycewang-stanford.github.io/statspai-book/chapters/04-potential-outcomes.html) | [py](ch04_potential_outcomes.py) | [do](stata/ch04.do) | [R](r/ch04.R) | [EN](notebooks/ch04_potential_outcomes.ipynb) · [中文](notebooks/zh/ch04_potential_outcomes.ipynb) |
| 5 | [The Completely Randomized Experiment](https://brycewang-stanford.github.io/statspai-book/chapters/05-randomized-experiments.html) | [py](ch05_randomized_experiments.py) | [do](stata/ch05.do) | [R](r/ch05.R) | [EN](notebooks/ch05_randomized_experiments.ipynb) · [中文](notebooks/zh/ch05_randomized_experiments.ipynb) |
| 6 | [Regression in Experiments](https://brycewang-stanford.github.io/statspai-book/chapters/06-regression-in-experiments.html) | [py](ch06_regression_in_experiments.py) | [do](stata/ch06.do) | [R](r/ch06.R) | [EN](notebooks/ch06_regression_in_experiments.ipynb) · [中文](notebooks/zh/ch06_regression_in_experiments.ipynb) |
| 7 | [Blocked and Cluster-Randomized Experiments, and Power](https://brycewang-stanford.github.io/statspai-book/chapters/07-cluster-block-power.html) | [py](ch07_cluster_block_power.py) | [do](stata/ch07.do) | [R](r/ch07.R) | [EN](notebooks/ch07_cluster_block_power.ipynb) · [中文](notebooks/zh/ch07_cluster_block_power.ipynb) |
| 8 | [When Experiments Break: Noncompliance, Attrition and Interference](https://brycewang-stanford.github.io/statspai-book/chapters/08-broken-experiments.html) | [py](ch08_broken_experiments.py) | [do](stata/ch08.do) | [R](r/ch08.R) | [EN](notebooks/ch08_broken_experiments.ipynb) · [中文](notebooks/zh/ch08_broken_experiments.ipynb) |
| 9 | [Online Experiments: A/B Tests at Scale](https://brycewang-stanford.github.io/statspai-book/chapters/09-online-experiments.html) | [py](ch09_online_experiments.py) | [do](stata/ch09.do) | [R](r/ch09.R) | [EN](notebooks/ch09_online_experiments.ipynb) · [中文](notebooks/zh/ch09_online_experiments.ipynb) |
| 10 | [The Target Trial](https://brycewang-stanford.github.io/statspai-book/chapters/10-target-trial.html) | [py](ch10_target_trial.py) | [do](stata/ch10.do) | [R](r/ch10.R) | [EN](notebooks/ch10_target_trial.ipynb) · [中文](notebooks/zh/ch10_target_trial.ipynb) |
| 11 | [Causal Graphs and Structural Causal Models](https://brycewang-stanford.github.io/statspai-book/chapters/11-causal-graphs.html) | [py](ch11_causal_graphs.py) | – | – | [EN](notebooks/ch11_causal_graphs.ipynb) · [中文](notebooks/zh/ch11_causal_graphs.ipynb) |
| 12 | [Confounding, Selection Bias and Measurement Bias](https://brycewang-stanford.github.io/statspai-book/chapters/12-bias.html) | [py](ch12_bias.py) | [do](stata/ch12.do) | [R](r/ch12.R) | [EN](notebooks/ch12_bias.ipynb) · [中文](notebooks/zh/ch12_bias.ipynb) |
| 13 | [The Experimental Benchmark: How Far Off Is Observational Data?](https://brycewang-stanford.github.io/statspai-book/chapters/13-experimental-benchmark.html) | [py](ch13_experimental_benchmark.py) | [do](stata/ch13.do) | [R](r/ch13.R) | [EN](notebooks/ch13_experimental_benchmark.ipynb) · [中文](notebooks/zh/ch13_experimental_benchmark.ipynb) |
| 14 | [Outcome Regression and Standardization](https://brycewang-stanford.github.io/statspai-book/chapters/14-outcome-regression.html) | [py](ch14_outcome_regression.py) | [do](stata/ch14.do) | [R](r/ch14.R) | [EN](notebooks/ch14_outcome_regression.ipynb) · [中文](notebooks/zh/ch14_outcome_regression.ipynb) |
| 15 | [The Propensity Score: Matching and Weighting](https://brycewang-stanford.github.io/statspai-book/chapters/15-propensity-score.html) | [py](ch15_propensity_score.py) | [do](stata/ch15.do) | [R](r/ch15.R) | [EN](notebooks/ch15_propensity_score.ipynb) · [中文](notebooks/zh/ch15_propensity_score.ipynb) |
| 16 | [Doubly Robust Estimation: AIPW and TMLE](https://brycewang-stanford.github.io/statspai-book/chapters/16-doubly-robust.html) | [py](ch16_doubly_robust.py) | [do](stata/ch16.do) | [R](r/ch16.R) | [EN](notebooks/ch16_doubly_robust.ipynb) · [中文](notebooks/zh/ch16_doubly_robust.ipynb) |
| 17 | [Double/Debiased Machine Learning](https://brycewang-stanford.github.io/statspai-book/chapters/17-double-ml.html) | [py](ch17_double_ml.py) | [do](stata/ch17.do) | [R](r/ch17.R) | [EN](notebooks/ch17_double_ml.ipynb) · [中文](notebooks/zh/ch17_double_ml.ipynb) |
| 18 | [Heterogeneous Effects and Policy Learning](https://brycewang-stanford.github.io/statspai-book/chapters/18-heterogeneous-effects.html) | [py](ch18_heterogeneous_effects.py) | [do](stata/ch18.do) | [R](r/ch18.R) | [EN](notebooks/ch18_heterogeneous_effects.ipynb) · [中文](notebooks/zh/ch18_heterogeneous_effects.ipynb) |
| 19 | [Sensitivity to Unmeasured Confounding](https://brycewang-stanford.github.io/statspai-book/chapters/19-sensitivity.html) | [py](ch19_sensitivity.py) | [do](stata/ch19.do) | [R](r/ch19.R) | [EN](notebooks/ch19_sensitivity.ipynb) · [中文](notebooks/zh/ch19_sensitivity.ipynb) |
| 20 | [Instrumental Variables](https://brycewang-stanford.github.io/statspai-book/chapters/20-instrumental-variables.html) | [py](ch20_instrumental_variables.py) | [do](stata/ch20.do) | [R](r/ch20.R) | [EN](notebooks/ch20_instrumental_variables.ipynb) · [中文](notebooks/zh/ch20_instrumental_variables.ipynb) |
| 21 | [Regression Discontinuity](https://brycewang-stanford.github.io/statspai-book/chapters/21-regression-discontinuity.html) | [py](ch21_regression_discontinuity.py) | [do](stata/ch21.do) | [R](r/ch21.R) | [EN](notebooks/ch21_regression_discontinuity.ipynb) · [中文](notebooks/zh/ch21_regression_discontinuity.ipynb) |
| 22 | [Panel Data and Fixed Effects](https://brycewang-stanford.github.io/statspai-book/chapters/22-panel-data.html) | [py](ch22_panel_data.py) | [do](stata/ch22.do) | [R](r/ch22.R) | [EN](notebooks/ch22_panel_data.ipynb) · [中文](notebooks/zh/ch22_panel_data.ipynb) |
| 23 | [Difference-in-Differences](https://brycewang-stanford.github.io/statspai-book/chapters/23-difference-in-differences.html) | [py](ch23_difference_in_differences.py) | [do](stata/ch23.do) | [R](r/ch23.R) | [EN](notebooks/ch23_difference_in_differences.ipynb) · [中文](notebooks/zh/ch23_difference_in_differences.ipynb) |
| 24 | [Staggered Adoption and Event Studies](https://brycewang-stanford.github.io/statspai-book/chapters/24-staggered-did.html) | [py](ch24_staggered_did.py) | [do](stata/ch24.do) | [R](r/ch24.R) | [EN](notebooks/ch24_staggered_did.ipynb) · [中文](notebooks/zh/ch24_staggered_did.ipynb) |
| 25 | [Synthetic Control](https://brycewang-stanford.github.io/statspai-book/chapters/25-synthetic-control.html) | [py](ch25_synthetic_control.py) | [do](stata/ch25.do) | [R](r/ch25.R) | [EN](notebooks/ch25_synthetic_control.ipynb) · [中文](notebooks/zh/ch25_synthetic_control.ipynb) |
| 26 | [Time-Varying Treatments and G-Methods](https://brycewang-stanford.github.io/statspai-book/chapters/26-g-methods.html) | [py](ch26_g_methods.py) | [do](stata/ch26.do) | [R](r/ch26.R) | [EN](notebooks/ch26_g_methods.ipynb) · [中文](notebooks/zh/ch26_g_methods.ipynb) |
| 27 | [Causal Survival Analysis](https://brycewang-stanford.github.io/statspai-book/chapters/27-survival.html) | [py](ch27_survival.py) | [do](stata/ch27.do) | [R](r/ch27.R) | [EN](notebooks/ch27_survival.ipynb) · [中文](notebooks/zh/ch27_survival.ipynb) |
| 28 | [Mediation and Mechanisms](https://brycewang-stanford.github.io/statspai-book/chapters/28-mediation.html) | [py](ch28_mediation.py) | [do](stata/ch28.do) | [R](r/ch28.R) | [EN](notebooks/ch28_mediation.ipynb) · [中文](notebooks/zh/ch28_mediation.ipynb) |
| 29 | [From the Trial to the Target Population](https://brycewang-stanford.github.io/statspai-book/chapters/29-transport.html) | [py](ch29_transport.py) | [do](stata/ch29.do) | [R](r/ch29.R) | [EN](notebooks/ch29_transport.ipynb) · [中文](notebooks/zh/ch29_transport.ipynb) |
| 30 | [Off-Policy Evaluation](https://brycewang-stanford.github.io/statspai-book/chapters/30-off-policy.html) | [py](ch30_off_policy.py) | [do](stata/ch30.do) | [R](r/ch30.R) | [EN](notebooks/ch30_off_policy.ipynb) · [中文](notebooks/zh/ch30_off_policy.ipynb) |
| 31 | [The Garden of Forking Paths at Machine Speed](https://brycewang-stanford.github.io/statspai-book/chapters/31-forking-paths.html) | [py](ch31_forking_paths.py) | [do](stata/ch31.do) | [R](r/ch31.R) | [EN](notebooks/ch31_forking_paths.ipynb) · [中文](notebooks/zh/ch31_forking_paths.ipynb) |
| 32 | [Tables, Replication and Cross-Checks Against Stata](https://brycewang-stanford.github.io/statspai-book/chapters/32-tables-replication.html) | [py](ch32_tables_replication.py) | [do](stata/ch32.do) | [R](r/ch32.R) | [EN](notebooks/ch32_tables_replication.ipynb) · [中文](notebooks/zh/ch32_tables_replication.ipynb) |
| 33 | [Directing and Auditing an Agent](https://brycewang-stanford.github.io/statspai-book/chapters/33-directing-agents.html) | [py](ch33_directing_agents.py) | – | – | [EN](notebooks/ch33_directing_agents.ipynb) · [中文](notebooks/zh/ch33_directing_agents.ipynb) |
| 34 | [Writing, Research Crews and Evaluating Agents](https://brycewang-stanford.github.io/statspai-book/chapters/34-crews-evaluation.html) | [py](ch34_crews_evaluation.py) | – | – | [EN](notebooks/ch34_crews_evaluation.ipynb) · [中文](notebooks/zh/ch34_crews_evaluation.ipynb) |
| 35 | [Machine-Made Data: Texts, Images and Language Models](https://brycewang-stanford.github.io/statspai-book/chapters/35-machine-made-data.html) | [py](ch35_machine_made_data.py) | – | – | [EN](notebooks/ch35_machine_made_data.ipynb) · [中文](notebooks/zh/ch35_machine_made_data.ipynb) |

## Run it

```bash
pip install statspai matplotlib
cd books/causal-inference-with-ai-agents
python ch20_instrumental_variables.py
stata-mp -b do stata/ch20.do
Rscript r/ch20.R
```

Run everything from this folder: the Stata and R files start by moving to
`data/chNN/`. The Python code downloads or simulates its own data. The
community Stata commands and the R packages are listed in
[Chapter 2](https://brycewang-stanford.github.io/statspai-book/chapters/02-setup.html). Chapters 33 and 34 read the pages of
the book, so clone its repository into this folder first:
`git clone --depth 1 https://github.com/brycewang-stanford/statspai-book`.

## Source, corrections and licence

The files are generated from the book's own repository,
[statspai-book](https://github.com/brycewang-stanford/statspai-book), by
[`tools/import_statspai_book.py`](../../tools/import_statspai_book.py); please
report mistakes [there](https://github.com/brycewang-stanford/statspai-book/issues).
The book is not in the table of Stata comparisons on the front page: its
chapters show the output of the three languages themselves. As the preface
says, AI agents drafted the text and wrote the code; the authors planned the
book, and checked, ran and revised both. Code: MIT. Text and cover: CC BY 4.0,
except the logos on the cover.

```bibtex
@book{wang2026causal,
  author = {Wang, Bryce and Rozelle, Scott},
  title  = {Causal Inference with AI Agents: Empirical Analysis in Python with StatsPAI},
  year   = {2026},
  doi    = {10.5281/zenodo.25148345},
  url    = {https://brycewang-stanford.github.io/statspai-book/}
}
```
