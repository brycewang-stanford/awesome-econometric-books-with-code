* Kohler, Kreuter and Haensch, Data Analysis Using Stata, 4th ed.
* Chapter 7 -- Describing and comparing distributions.
clear all
do kk_setup.do
parity_open ch07

use "$dd/data1", clear
mvdecode income, mv(0=.c)

* tabulate pib (party supported)
forvalues k = 1/8 {
    quietly count if pib == `k'
    pnum sec7_1_tab_pib n`k' r(N)
}
* tabulate wor01, missing
foreach k in 1 2 3 {
    quietly count if wor01 == `k'
    pnum sec7_1_tab_wor01 n`k' r(N)
}
quietly count if missing(wor01)
pnum sec7_1_tab_wor01 nmiss r(N)
* tabulate pib sex, row chi2
forvalues k = 1/8 {
    quietly count if pib == `k' & !missing(sex)
    local nk = r(N)
    quietly count if pib == `k' & sex == 1
    pnum sec7_1_pib_sex_row men`k' 100*r(N)/`nk'
}
quietly tabulate pib sex, chi2 lrchi2 V
pnum sec7_1_pib_sex_chi2 chi2 r(chi2) p r(p) lr r(chi2_lr) V r(CramersV)

* tabstat income, by(sex) statistics(n mean sd p25 p50 p75 iqr)
forvalues s = 1/2 {
    quietly tabstat income if sex == `s', statistics(n mean sd p25 p50 p75 iqr) save
    matrix T = r(StatTotal)
    pnum sec7_2_tabstat n`s' T[1,1] mean`s' T[2,1] sd`s' T[3,1] p25_`s' T[4,1] p50_`s' T[5,1] p75_`s' T[6,1] iqr`s' T[7,1]
}
* tabulate emp sex, summarize(income) nostandard nofreq: cell means
foreach e in 1 2 4 5 {
    forvalues s = 1/2 {
        quietly summarize income if emp == `e' & sex == `s'
        pnum sec7_2_tabsum mean`e'_`s' r(mean)
    }
}
* _pctile income, percentiles(10(10)90)
_pctile income, percentiles(10(10)90)
forvalues j = 1/9 {
    pnum sec7_2_pctile p`j'0 r(r`j')
}
* mean income, over(sex)
mean income, over(sex)
pex sec7_2_mean_over

* histogram income: the bins, densities and counts of the default histogram
* (twoway__histogram_gen fills one row per nonempty bin, at its midpoint hx;
* an empty bin has no row and is 0)
twoway__histogram_gen income, generate(hd hx) display
local nb = r(bin)
local st = r(start)
local w = r(width)
pnum sec7_3_hist_income bins `nb' start `st' width `w'
generate int hbin = round((hx - `st')/`w' + 0.5) if !missing(hx)
twoway__histogram_gen income, generate(hn hx2) frequency
forvalues j = 1/`nb' {
    quietly summarize hd if hbin == `j', meanonly
    pnum sec7_3_hist_income d`j' cond(r(N)==0,0,r(mean))
}
forvalues j = 1/`nb' {
    quietly summarize hn if hbin == `j', meanonly
    pnum sec7_3_hist_income n`j' cond(r(N)==0,0,r(mean))
}
drop hd hx hn hx2 hbin

* kdensity of log income by sex at a common grid (the authors' denscomp.do)
generate linc = log(income)
quietly summarize linc
generate double grid = r(min) + (_n - 1)*(r(max) - r(min))/49 in 1/50
kdensity linc if sex == 1, generate(fmen) at(grid) nograph
local bw1 = r(bwidth)
kdensity linc if sex == 2, generate(fwomen) at(grid) nograph
local bw2 = r(bwidth)
pnum sec7_3_bw men `bw1' women `bw2'
forvalues j = 1/50 {
    pnum sec7_3_kdens_men d`j' fmen[`j']
    pnum sec7_3_kdens_women d`j' fwomen[`j']
}
* the same with kernel(epan2)
kdensity linc if sex == 1, generate(e2men) at(grid) nograph kernel(epan2)
forvalues j = 1/50 {
    pnum sec7_3_kdens_epan2 d`j' e2men[`j']
}

parity_close
