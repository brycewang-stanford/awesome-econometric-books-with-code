* CORE Doing Economics, Project 2 -- public goods experiments (ch02.do).
clear all
do ce_setup.do
parity_open ch02

* 2.2 statistics of each period across the 16 cities
foreach t in n p {
    if "`t'" == "n" local range B3:Q12
    else local range B17:Q26
    import excel using "$ce/Public-goods-experimental-data.xlsx", cellrange(`range') clear
    destring _all, replace
    egen double mean = rowmean(B-Q)
    egen double sd = rowsd(B-Q)
    egen double min = rowmin(B-Q)
    egen double max = rowmax(B-Q)
    gen double var = sd^2
    gen double range = max - min
    foreach s in mean sd var min max range {
        forvalues j = 1/10 {
            file write pfile "sec2_2_summ_`t',`s'`j'," %21.0g (`s'[`j']) ",0" _n
        }
    }
    keep B-Q
    keep in 1
    tempfile `t'
    xpose, clear
    rename v1 `t'
    gen id = _n
    save ``t''
}
merge 1:1 id using `n', nogenerate

* period 1, without vs with punishment
ttest n == p, unpaired
ptt sec2_2_ttest
ttest n == p
ptt sec2_2_ttest_paired

parity_close
