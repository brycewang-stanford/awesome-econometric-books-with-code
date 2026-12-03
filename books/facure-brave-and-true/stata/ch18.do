* Facure, Chapter 18 -- Heterogeneous Treatment Effects and Personalization (ch18.do).
* Reads the train/test split written by ch18_heterogeneous_effects.py.
clear all
do fb_setup.do
parity_open ch18

fbcsv ch18_split.csv sim
tempfile split
save `split'
fbcsv ice_cream_sales_rnd.csv
merge 1:1 _n using `split', nogenerate

regress sales i.weekday price temp cost if train
pex ex18_1
regress sales i.weekday c.price##c.temp cost if train
pex ex18_2
predict double p0, xb
replace price = price + 1
predict double p1, xb
replace price = price - 1
gen double s2 = p1 - p0
drop p0 p1
regress sales i.weekday c.price i.weekday#c.price c.cost c.price#c.cost c.temp c.price#c.temp if train
pex ex18_3
predict double p0, xb
replace price = price + 1
predict double p1, xb
replace price = price - 1
gen double s3 = p1 - p0

quietly summarize s2 if !train
local m2 = r(mean)
local sd2 = r(sd)
quietly summarize s3 if !train, detail
local med = r(p50)
pnum ex18_4 mean_m2 `m2' sd_m2 `sd2' mean_m3 r(mean) sd_m3 r(sd)
regress sales price if !train & s3 <= `med'
pex ex18_5_low
regress sales price if !train & s3 > `med'
pex ex18_5_high

parity_close
