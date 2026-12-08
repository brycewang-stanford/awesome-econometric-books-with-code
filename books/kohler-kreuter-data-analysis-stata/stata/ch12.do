* Kohler, Kreuter and Haensch, Data Analysis Using Stata, 4th ed.
* Chapter 12 -- Do-files for advanced users and user-written programs:
* foreach loops (foreachkkh.do), the solution of the chapter's example
* (crlsat.do) and the ado-file p2.
clear all
do kk_setup.do
parity_open ch12

* foreach over a varlist: tabulate wor* sex, chi2
use "$dd/data1", clear
foreach X of varlist wor* {
    quietly tabulate `X' sex, chi2
    pnum sec12_1_worry_chi2 `X' r(chi2)
}
* foreach with more than one line: centred variables
foreach var of varlist ybirth income {
    summarize `var', meanonly
    generate `var'_c = `var' - r(mean)
}
quietly summarize ybirth_c
pnum sec12_1_centred ybirth_sd r(sd) ybirth_min r(min) ybirth_max r(max)
quietly summarize income_c
pnum sec12_1_centred income_sd r(sd) income_min r(min) income_max r(max)
* parallel lists: equip1 ... equip9
local i 1
foreach var of varlist eqp* {
    generate equip`i' = `var' - 1
    local i = `i' + 1
}
psumm sec12_1_equip equip1 equip2 equip3 equip4 equip5 equip6 equip7 equip8 equip9

* crlsat.do: high/low life satisfaction in each wave 1984-2020
use "$dd/progex", clear
local t 1984
quietly foreach var of varlist ap6801-bkp_204 {
    summarize `var' if `var' > -1, meanonly
    generate lsat`t' = `var' > r(mean) if `var' > -1
    replace lsat`t' = .a if `var' == -1
    local t = `t' + 1
}
forvalues t = 1984/2020 {
    quietly summarize lsat`t'
    pnum sec12_2_lsat y`t' r(mean)
    pnum sec12_2_lsat_n y`t' r(N)
}

* p2.ado: Aldrich-Nelson P2 after logit
use "$dd/titanic", clear
quietly logit survived adult men i.class
pnum sec12_3_p2 p2 e(chi2)/(e(chi2)+e(N))

parity_close
