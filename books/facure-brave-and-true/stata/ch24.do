* Facure, Chapter 24 -- The Difference-in-Differences Saga (ch24.do).
* Reads the simulated panels written by ch24_diff_in_diff_saga.py.
clear all
do fb_setup.do
parity_open ch24

* constant effect
fbcsv ch24_constant.csv sim
reghdfe installs treat, absorb(unit day)
pnum ex24_1 treat _b[treat]
quietly summarize tau if treat
pnum ex24_1_true tau r(mean)
foreach v in treat installs {
    egen double mu_`v' = mean(`v'), by(unit)
    egen double md_`v' = mean(`v'), by(day)
    gen double dm_`v' = `v' - mu_`v' - md_`v'
}
regress dm_installs dm_treat
pnum ex24_2 intercept _b[_cons] treat _b[dm_treat]

* effect growing over time
fbcsv ch24_heter.csv sim
reghdfe installs treat, absorb(unit day)
pex ex24_3
quietly summarize tau if treat
pnum ex24_3_true tau r(mean)
reghdfe installs treat if day >= 31 & cohort_day <= 92, absorb(unit day)
pex ex24_4

* one effect per treated cohort-date cell
egen cell = group(cohort_day day) if treat
replace cell = 0 if !treat
quietly summarize cell
local ncell = r(max)
reghdfe installs ib0.cell, absorb(unit day)
gen double effect_hat = .
forvalues c = 1/`ncell' {
    quietly replace effect_hat = _b[`c'.cell] if cell == `c'
}
quietly summarize effect_hat if treat
pnum ex24_6 n_cells `ncell' mean_effect r(mean)

* minimal example
fbcsv ch24_min.csv sim
reghdfe installs treat, absorb(unit day)
pex ex24_5
quietly summarize tau if treat
pnum ex24_5_true tau r(mean)

parity_close
