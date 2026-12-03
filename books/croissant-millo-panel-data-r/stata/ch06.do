* Croissant and Millo, Panel Data Econometrics with R, Chapter 6 (ch06.do).
clear all
do cm_setup.do
parity_open ch06

* Example 6-1
use "$cm/SeatBelt.dta", clear
encode state, gen(sid)
xtset sid year
gen occfat = ln(farsocc/(vmtrural + vmturban))
gen noccfat = ln(farsnocc/(vmtrural + vmturban))
local W
foreach v in usage percapin unemp meanage precentb precenth densrur densurb viopcap proppcap vmtrural vmturban fueltax {
    gen l`v' = ln(`v')
    if "`v'" != "usage" local W `W' l`v'
}
local W `W' lim65 lim70p mlda21 bac08
areg occfat lusage `W', absorb(year)
pex ex6_1_ols
xtreg occfat lusage `W' i.year, fe
capture program drop pfirst
program define pfirst
    * pfirst <id> <varlist>: export only the listed terms (and N)
    gettoken id 0 : 0
    foreach v of local 0 {
        file write pfile "`id',`v'," %21.0g (_b[`v']) "," %21.0g (_se[`v']) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
pfirst ex6_1_fe lusage `W'
ivregress 2sls occfat `W' i.sid i.year (lusage = ds dp dsp), small
pfirst ex6_1_ivfe `W' lusage
ivregress 2sls noccfat `W' i.sid i.year (lusage = ds dp dsp), small
pfirst ex6_1_nivfe `W' lusage

* Example 6-2
use "$cm/ForeignTrade.dta", clear
xtset country year
foreach v in imports resimp consump cpi income gnp invest money reserves exports px {
    gen L`v' = L.`v'
}
local EN pmcpi gnp Limports Lresimp
local IN Lconsump Lcpi Lincome Lgnp pm Linvest Lmoney gnpw pw Lreserves Lexports trend pgnp Lpx
xtivreg imports (`EN' = `IN'), fe
pex ex6_2_w1
estimates store w1
nlcom _b[pmcpi]/(1 - _b[Limports])
file write pfile "ex6_2_lr_w1,est," %21.0g (r(b)[1,1]) "," %21.0g (sqrt(r(V)[1,1])) _n
xtivreg imports (`EN' = `IN'), ec2sls
pex ex6_2_r1
estimates store r1
nlcom _b[pmcpi]/(1 - _b[Limports])
file write pfile "ex6_2_lr_r1,est," %21.0g (r(b)[1,1]) "," %21.0g (sqrt(r(V)[1,1])) _n
hausman w1 r1
pnum ex6_2_hausman chi2 r(chi2)

* Example 6-3
use "$cm/TradeEU.dta", clear
xtset pair year
local G gdp dist rer rlf sim cee emu bor lan
regress trade `G'
pex ex6_3_ols
xtreg trade `G', fe
pex ex6_3_fe
estimates store fe
xtreg trade `G', re
pex ex6_3_re
estimates store re
hausman fe re
pnum ex6_3_hausman chi2 r(chi2)
xthtaylor trade `G', endog(gdp rlf sim cee emu lan)
pex ex6_3_ht1
xthtaylor trade `G', endog(sim cee emu lan)
pex ex6_3_ht2
xthtaylor trade `G', endog(sim cee emu lan) amacurdy
pex ex6_3_ht2am
parity_close
