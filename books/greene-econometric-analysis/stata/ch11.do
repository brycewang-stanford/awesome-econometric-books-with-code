* Greene, Econometric Analysis (8th ed.), Chapter 11 (ch11.do).
clear all
do gr_setup.do
parity_open ch11

* 11.1 Cornwell-Rupert
grload F8.1
generate id = ceil(_n/7)
generate t = _n - 7*(id-1)
xtset id t
generate double EXP2 = EXP^2
local xv EXP EXP2 WKS OCC IND SOUTH SMSA MS UNION
regress LWAGE `xv' ED FEM BLK, vce(cluster id)
pex sec11_1_pooled
xtreg LWAGE `xv' ED FEM BLK, fe
pex sec11_1_fe
estimates store fe
xtreg LWAGE `xv' ED FEM BLK, re
pex sec11_1_re
estimates store re
xtreg LWAGE `xv' ED FEM BLK, be
pex sec11_1_be

* 11.2 FE with clustered SEs
xtreg LWAGE `xv' ED FEM BLK, fe vce(cluster id)
pex sec11_2

* 11.3 Hausman
hausman fe re
psc sec11_3 r(chi2)

* 11.4 Mundlak
local ms
foreach v of local xv {
    bysort id: egen double m_`v' = mean(`v')
    local ms `ms' m_`v'
}
xtreg LWAGE `xv' ED FEM BLK `ms', re
pex sec11_4
test `ms'
psc sec11_4_test r(chi2)

* 11.5 Hausman-Taylor
xthtaylor LWAGE OCC SOUTH SMSA IND EXP EXP2 WKS MS UNION FEM BLK ED, endog(EXP EXP2 WKS MS UNION ED)
pex sec11_5

* 11.6 airlines, two-way
grload F6.1
xtset I T
generate double lnC = ln(C)
generate double lnQ = ln(Q)
generate double lnPF = ln(PF)
forvalues t = 2/15 {
    generate t`t' = T == `t'
}
xtreg lnC t2-t15 lnQ lnPF LF, fe
pex sec11_6_fe
xtreg lnC t2-t15 lnQ lnPF LF, re
pex sec11_6_re

* 11.7 Munnell
grload F10.1
encode STATE, generate(sid)
xtset sid YR
foreach v in GSP P_CAP PC EMP {
    generate double ln`v' = ln(`v')
}
regress lnGSP lnP_CAP lnPC lnEMP UNEMP
pex sec11_7_ols
xtreg lnGSP lnP_CAP lnPC lnEMP UNEMP, fe
pex sec11_7_fe
xtreg lnGSP lnP_CAP lnPC lnEMP UNEMP, re
pex sec11_7_re

parity_close
