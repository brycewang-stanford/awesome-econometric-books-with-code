* Békés and Kézdi, Chapter 6 -- testing hypotheses (ch06.do).
* After the authors' ch06-online-offline-price-test.do and
* ch06-stock-market-loss-test.do.
clear all
do bk_setup.do
parity_open ch06

* ---- 6.1 online and offline prices
use "$bk/online_offline_ALL_clean.dta", clear
keep if COUNTRY == "USA"
keep if PRICETYPE == "Regular Price"
drop if sale_online == 1
drop if price==.
drop if price_online==.
summarize price*, d
foreach v in price price_online {
    quietly summarize `v', detail
    pnum ex6_1_prices_all N_`v' r(N) mean_`v' r(mean) sd_`v' r(sd) min_`v' r(min) p50_`v' r(p50) max_`v' r(max)
}
drop if price>1000
generate pd = price_online - price
tabstat pd, s(mean sd min median max n)
pstat ex6_1_pd pd, s(N mean sd min p50 max)
quietly count if pd==0
local same = r(N)
quietly count if pd>0
local higher = r(N)
quietly count if pd<0
local lower = r(N)
quietly count if pd>=-1 & pd<=1
pnum ex6_1_counts same `same' higher_online `higher' lower_online `lower' within1 r(N)
ttest pd = 0
pnum ex6_1_ttest mean r(mu_1) se r(se) t r(t) p r(p)
quietly levelsof retailer, local(rets)
foreach r of local rets {
    quietly ttest pd = 0 if retailer == `r'
    pnum ex6_1_ttest_retailer mean_`r' r(mu_1) t_`r' r(t) N_`r' r(N_1)
}

* ---- 6.2 losses on the S&P 500
use "$bk/SP500_2006_16_data.dta", clear
sort date
generate gap = date - date[_n-1] - 1
summarize gap, d
pstat ex6_2_gap gap, s(N mean sd p50 max)
quietly count if gap > 3
pnum ex6_2_gap3 N r(N)
generate pct_return = (value - value[_n-1])/value[_n-1]*100
summarize pct_return, d
pstat ex6_2_return pct_return, s(N mean sd min p1 p50 p99 max)
generate loss_5 = 100*(pct_return < -5)
quietly summarize loss_5
local m = r(mean)
local sd = r(sd)
quietly count if loss_5 == 100
pnum ex6_2_loss mean `m' sd `sd' days r(N)
ttest loss_5 = 1
pnum ex6_2_ttest mean r(mu_1) t r(t) p r(p) p_lower r(p_l)

parity_close
