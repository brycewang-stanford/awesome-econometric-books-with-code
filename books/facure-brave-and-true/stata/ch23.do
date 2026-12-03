* Facure, Chapter 23 -- Challenges with Effect Heterogeneity and Nonlinearity (ch23.do).
* Reads the simulated customers written by ch23_effect_heterogeneity_nonlinearity.py.
clear all
do fb_setup.do
parity_open ch23

fbcsv ch23_nudge.csv sim
local out
foreach v in conversion nudge age estimated_income latent_outcome {
    quietly summarize `v'
    local out `out' `v' `r(mean)'
}
pnum ex23_1 `out'

regress latent_outcome nudge
pex ex23_2
regress conversion nudge
pex ex23_3

gaincurve ex23_4_age latent_outcome nudge age
gaincurve ex23_4_inc latent_outcome nudge estimated_income
gaincurve ex23_5_age conversion nudge age
gaincurve ex23_5_inc conversion nudge estimated_income

gen byte conversion_low = latent_outcome > 2
gen byte conversion_high = latent_outcome > -2
quietly summarize conversion_low
local lo = r(mean)
quietly summarize conversion_high
pnum ex23_6 low `lo' high r(mean)
gaincurve ex23_7_age conversion_low nudge age
gaincurve ex23_7_inc conversion_low nudge estimated_income
gaincurve ex23_8_age conversion_high nudge age
gaincurve ex23_8_inc conversion_high nudge estimated_income

parity_close
