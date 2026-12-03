* Facure, Chapter 19 -- Evaluating Causal Models (ch19.do).
* Reads the random scores written by ch19_evaluating_causal_models.py.
clear all
do fb_setup.do
parity_open ch19

program define bandslopes
    args id score
    tempvar band
    xtile `band' = `score', nquantiles(10)
    forvalues b = 1/10 {
        quietly regress sales price if `band' == `b'
        file write pfile "`id',b`b'," %21.0g (_b[price]) "," %21.0g (_se[price]) _n
    }
end


fbcsv ice_cream_sales.csv
regress sales i.weekday c.price i.weekday#c.price c.cost c.price#c.cost c.temp c.price#c.temp
pex ex19_1
estimates store m1

fbcsv ch19_random_scores.csv sim
tempfile rnd
save `rnd'
fbcsv ice_cream_sales_rnd.csv
merge 1:1 _n using `rnd', nogenerate
estimates restore m1
predict double p0, xb
replace price = price + 0.01
predict double p1, xb
replace price = price - 0.01
gen double sens = round((p1 - p0)/0.01, 1e-8)

bandslopes ex19_2_sens sens
bandslopes ex19_2_rand rand_m_pred
cumcurve ex19_3_sens sales price sens 100 100
cumcurve ex19_3_rand sales price rand_m_pred 100 100
cumcurve ex19_4 sales price sens 50 200

parity_close
