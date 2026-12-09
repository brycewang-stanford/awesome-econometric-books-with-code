* McNulty, Handbook of Regression Modeling in People Analytics, Chapter 11 (ch11.do).
clear all
do hrpa_setup.do
parity_open ch11

power onemean 0 0.5, sd(1) power(0.8)
local n = r(N)
* r(power) above is the target; the achieved power at n = 34:
power onemean 0 0.5, sd(1) n(`n')
pnum ex11_1 n `n' power r(power)

power onemean 0 0.5, sd(1) n(40)
psc ex11_2 r(power)

quietly power onemean 0 0.5, sd(1) n(20(1)100)
matrix T = r(pss_table)
local cols : colnames T
local cn : list posof "N" in cols
local cp : list posof "power" in cols
local list
forvalues i = 1/`=rowsof(T)' {
    local list `list' n`=T[`i',`cn']' T[`i',`cp']
}
pnum ex11_3 `list'

quietly power onemean 0 (0.2(0.1)0.8), sd(1) n(40)
matrix T = r(pss_table)
local cols : colnames T
local cp : list posof "power" in cols
local list
forvalues i = 1/7 {
    local list `list' d`=`i'+1' T[`i',`cp']
}
pnum ex11_4 `list'

quietly power rsquared 0 `=0.05/1.05', ncontrol(1) n(100(25)300)
matrix T = r(pss_table)
matrix list T
local cols : colnames T
local cn : list posof "N" in cols
local cp : list posof "power" in cols
local list
forvalues i = 1/`=rowsof(T)' {
    local list `list' n`=T[`i',`cn']' T[`i',`cp']
}
pnum ex11_5 `list'

quietly power onecorrelation 0 0.3, n(50(1)150)
matrix T = r(pss_table)
local cols : colnames T
local cn : list posof "N" in cols
local cp : list posof "power" in cols
local list
forvalues i = 1/`=rowsof(T)' {
    local list `list' n`=T[`i',`cn']' T[`i',`cp']
}
pnum ex11_6 `list'

parity_close
