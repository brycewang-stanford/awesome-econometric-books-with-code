# Stata parity helpers

`parity_open`, `pex`, `psc` and `parity_close` export Stata estimates to CSV so that
`tools/compare.py` can check StatsPAI against them. The do-files add this folder
to the adopath with `adopath + "../../../tools/stata"`.

```stata
parity_open ch02        // open ../parity/stata_results/ch02.csv
regress salary roe
pex ex2_3               // e(b), SEs and e(N) of the last estimation
psc ex2_8_r2 e(r2)      // one scalar
parity_close
```

`pex` exports the columns of one equation (`eq()`, by default the first) and
skips base levels and omitted terms.

`pmcmc <id>` (after `bayes:` or `bayesmh`) writes each parameter's posterior
mean and its Monte Carlo standard error from `bayesstats summary`; list the
example in `PARITY_MCMC` in the chapter script (see `tools/compare.py`).
