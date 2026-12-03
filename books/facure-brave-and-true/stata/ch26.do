* Facure, Appendix -- Debiasing with Orthogonalization (ch26.do).
* Reads the train/test split written by ch26_debiasing_with_orthogonalization.py.
clear all
do fb_setup.do
parity_open ch26

fbcsv ch26_split.csv sim
tempfile split
save `split'
fbcsv ice_cream_sales.csv
merge 1:1 _n using `split', nogenerate

regress price i.weekday cost temp if !train
pex ex26_1
predict double t_res if !train, residuals
regress sales i.weekday cost temp if !train
pex ex26_2
predict double y_res if !train, residuals

regress sales i.weekday c.price i.weekday#c.price c.cost c.price#c.cost c.temp c.price#c.temp if train
pex ex26_3
predict double p0, xb
replace price = price + 0.01
predict double p1, xb
replace price = price - 0.01
gen double m3_pred = round((p1 - p0)/0.01, 1e-8)

keep if !train
cumcurve ex26_4 y_res t_res m3_pred 50 200
cumcurve ex26_5 sales price m3_pred 50 200

parity_close
