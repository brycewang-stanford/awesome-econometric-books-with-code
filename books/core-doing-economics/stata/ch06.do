* CORE Doing Economics, Project 6 -- management practices (ch06.do).
clear all
do ce_setup.do
parity_open ch06

import delimited using "$ce/AMP_graph_manufacturing.csv", varnames(1) asdouble clear
keep management-pppgdp

* 6.1 scores by country
pcol sec6_1_obs count management, by(country)
foreach v in management monitor target people {
    pcol sec6_1_means mean `v', by(country) prefix(`v'_)
}
preserve
collapse (mean) management monitor target people, by(country)
foreach v in management monitor target people {
    egen double r_`v' = rank(-`v')
}
sort country
local k = 0
forvalues i = 1/`=_N' {
    foreach v in management monitor target people {
        local ++k
        file write pfile "sec6_1_ranks,r`k'," %21.0g (r_`v'[`i']) ",0" _n
    }
}
restore
* Chile: counts in (0.2(k-1), 0.2k], k = 1..24
forvalues k = 1/24 {
    count if country == "Chile" & management > (`k' - 1)*0.2 & management <= `k'*0.2
    file write pfile "sec6_1_chile_hist,n`k'," %21.0g (r(N)) ",0" _n
}

* 6.2 five countries
local j = 0
foreach c in Brazil Chile Germany UK "United States" {
    local ++j
    summarize management if country == "`c'"
    file write pfile "sec6_2_five,mean`j'," %21.0g (r(mean)) ",0" _n
    file write pfile "sec6_2_five,sd`j'," %21.0g (r(sd)) ",0" _n
    file write pfile "sec6_2_five,n`j'," %21.0g (r(N)) ",0" _n
    file write pfile "sec6_2_five,err`j'," %21.0g (1.96*sqrt(r(sd)^2/(r(N) - 1))) ",0" _n
}
keep if inlist(country, "Brazil", "Canada", "United States")
gen byte size = lemp_firm > 5.8 & !missing(lemp_firm)
pcol sec6_2_mean mean management, by(country ownership size)
pcol sec6_2_sd sd management, by(country ownership size)
pcol sec6_2_n count management, by(country ownership size)

parity_close
