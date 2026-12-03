* Békés and Kézdi, Chapter 22 -- difference in differences (ch22.do).
* After the authors' ch22-airlines.do (the AA-US Airways merger, 2011 vs 2016).
clear all
do bk_setup.do
parity_open ch22

use origin finaldest return return_sym airports stops year quarter passengers ///
    shareAA shareUS sharelargest itinfare avgprice using "$bk/originfinal-panel.dta", clear
tempfile panel
save `panel'
generate after = year==2016
generate before = year==2011
keep if year==2011 | year==2016
generate ptotalAA = shareAA*passengers
generate ptotalUS = shareUS*passengers
generate ptotallargest = sharelargest*passengers
collapse (first) after before airports return_sym stops (sum) ptotal* passengers itinfare, by(origin finaldest return year)
generate avgprice = itinfare/passengers
generate shareAA = ptotalAA/passengers
generate shareUS = ptotalUS/passengers
generate sharelargest = ptotallargest/passengers
generate AA = shareAA>0
generate US = shareUS>0
generate AA_and_US = shareAA>0 & shareUS>0
generate AA_or_US = shareAA>0 | shareUS>0
sort origin finaldest
egen market = group(origin finaldest return)
sort market year
xtset market year, delta(5)
generate pass_bef = passengers if before
replace pass_bef = L.pass_bef if after
egen balanced = count(avgprice), by(market)
recode balanced 1=0 2=1
generate treated = L.AA_and_US
replace treated = F.treated if treated==.
generate untreated = 1 - L.AA_or_US
replace untreated = F.untreated if untreated==.
generate smallmkt = passengers<5000 if before
replace smallmkt = L.smallmkt if smallmkt==.
tempfile work
save `work'

* ---- 22.1 the workfile
quietly count
local n = r(N)
quietly summarize market
pnum ex22_1_counts N `n' markets r(max)
forvalues y = 2011(5)2016 {
    forvalues b = 0/1 {
        quietly summarize passengers if year==`y' & balanced==`b'
        pnum ex22_1_counts n`y'_b`b' r(N) pass`y'_b`b' r(sum)
    }
}
pstat ex22_1_pass11 passengers if year==2011, stats(p50 p75 p90 mean sum N)
pstat ex22_1_pass16 passengers if year==2016, stats(p50 p75 p90 mean sum N)
keep if balanced==1
foreach g in treated untreated {
    quietly summarize passengers if `g'==1 & before
    pnum ex22_1_groups n_`g' r(N) pass_`g' r(sum)
}
pstat ex22_1_price avgprice if before, stats(min p25 p50 p75 max mean sd)

* ---- 22.2 first differences, weighted by passengers before
generate lnavgp=ln(avgprice)
generate d_lnavgp = d.lnavgp
generate p0 = avgprice==0
egen p0sum = sum(p0), by(market)
keep if p0sum==0
regress d_lnavgp treated [w=pass_bef], robust
pex ex22_2_fd_all
regress d_lnavgp treated if smallmkt==1 [w=pass_bef], robust
pex ex22_2_fd_small
regress d_lnavgp treated if smallmkt==0 [w=pass_bef], robust
pex ex22_2_fd_large
forvalues a = 0/1 {
    forvalues t = 0/1 {
        quietly summarize lnavgp [aw=pass_bef] if after==`a' & treated==`t'
        pnum ex22_2_means a`a'_t`t' r(mean)
    }
}

* ---- 22.3 quarterly trends of the balanced markets
use `work', clear
keep if balanced==1
sort market year
drop if market==L.market
keep origin finaldest return treated smallmkt
tempfile trends
save `trends'
use `panel', clear
merge m:1 origin finaldest return using `trends', keep(3) nogen
generate yq=yq(year,quarter)
tempfile tr
save `tr'
foreach s in all small large {
    use `tr', clear
    if "`s'"=="small" keep if smallmkt==1
    if "`s'"=="large" keep if smallmkt==0
    collapse (mean) avgprice [w=passengers], by(treated yq)
    generate lnavgprice = ln(avgprice)
    sort treated yq
    forvalues i = 1/`=_N' {
        pnum ex22_3_trend_`s' t`=treated[`i']'_q`=yq[`i']' lnavgprice[`i']
    }
}

* ---- 22.4 first differences with covariates; AA-US share
use `work', clear
keep if balanced==1
sort market year
generate lnavgp=ln(avgprice)
generate d_lnavgp = d.lnavgp
generate lnpass_bef = ln(passengers) if before
generate sharelarge_bef = sharelargest if before
replace lnpass_bef = L.lnpass_bef if lnpass_bef ==.
replace sharelarge_bef = L.sharelarge_bef if sharelarge_bef ==.
global RHS lnpass_bef return stops sharelarge_bef
regress d_lnavgp treated $RHS [w=pass_bef], robust
pex ex22_4_fd_all
regress d_lnavgp treated $RHS if smallmkt==1 [w=pass_bef], robust
pex ex22_4_fd_small
regress d_lnavgp treated $RHS if smallmkt==0 [w=pass_bef], robust
pex ex22_4_fd_large
generate share_bef = shareAA+shareUS if before
replace share_bef = L.share_bef if share_bef==.
quietly summarize passengers if before & share_bef==0
pnum ex22_4_share n0 r(N) sum0 r(sum)
quietly summarize passengers if before & share_bef>0 & share_bef<1
pnum ex22_4_share nmid r(N) summid r(sum)
quietly summarize passengers if before & share_bef==1
pnum ex22_4_share n1 r(N) sum1 r(sum)
regress d_lnavgp share_bef $RHS [w=pass_bef], robust
pex ex22_4_share_all
regress d_lnavgp share_bef $RHS if smallmkt==1 [w=pass_bef], robust
pex ex22_4_share_small
regress d_lnavgp share_bef $RHS if smallmkt==0 [w=pass_bef], robust
pex ex22_4_share_large

* ---- 22.5 diff-in-diffs on the unbalanced panel, clustered by market
use `work', clear
generate lnavgp=ln(avgprice)
generate lnpass_bef = ln(pass_bef)
replace lnpass_bef = L.lnpass_bef if after
generate sharelarge_bef = sharelargest if before
replace sharelarge_bef = L.sharelarge_bef if after
global RHS lnpass_bef return stops sharelarge_bef
foreach x in $RHS {
    generate `x'Xafter = `x'*after
}
global RHSXafter lnpass_befXafter returnXafter stopsXafter sharelarge_befXafter
sort market year
generate treatment = AA_and_US if before
replace treatment = treatment[_n-1] if after & market==market[_n-1]
generate treatmentXafter = treatment*after
regress lnavgp treatmentXafter treatment after $RHS $RHSXafter [w=pass_bef], cluster(market)
pex ex22_5_did_all
regress lnavgp treatmentXafter treatment after $RHS $RHSXafter [w=pass_bef] if smallmkt==1, cluster(market)
pex ex22_5_did_small
regress lnavgp treatmentXafter treatment after $RHS $RHSXafter [w=pass_bef] if smallmkt==0, cluster(market)
pex ex22_5_did_large

parity_close
