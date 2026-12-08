* Greene, Econometric Analysis (8th ed.), Chapter 4 (ch04.do).
* Run python ch04_estimating_regression.py first: it writes the bootstrap draws.
clear all
do gr_setup.do
parity_open ch04

* 4.1 Monet paintings
grload F4.1
generate double lnP = ln(PRICE)
generate double lnArea = ln(HEIGHT*WIDTH)
generate double Aratio = WIDTH/HEIGHT
regress lnP lnArea Aratio
pex sec4_1

* 4.2 prediction for a 25.6 x 31.9 painting
local la = ln(25.6*31.9)
local ar = 31.9/25.6
lincom _cons + `la'*lnArea + `ar'*Aratio
pnum sec4_2 fit r(estimate) se_mean r(se) se_forecast sqrt(r(se)^2+e(rmse)^2)

* 4.3 bootstrap with the stored draws (one row of 430 row numbers per resample)
preserve
import delimited using "$csv/monet_boot.csv", clear
mata: D = st_data(., .)
restore
mata:
X = st_data(., ("lnArea", "Aratio")), J(430, 1, 1)
y = st_data(., "lnP")
Bs = J(rows(D), 3, .)
for (b = 1; b <= rows(D); b++) {
    ix = D[b, .]'
    Xb = X[ix, .]
    Bs[b, .] = (invsym(cross(Xb, Xb)) * cross(Xb, y[ix]))'
}
st_matrix("bse", sqrt(diagonal(variance(Bs)))')
end
regress lnP lnArea Aratio
matrix b = e(b)
file write pfile "sec4_3,lnArea," %21.0g (b[1,1]) "," %21.0g (bse[1,1]) _n
file write pfile "sec4_3,Aratio," %21.0g (b[1,2]) "," %21.0g (bse[1,2]) _n
file write pfile "sec4_3,_cons," %21.0g (b[1,3]) "," %21.0g (bse[1,3]) _n

* 4.4 Longley
grload F4.2
regress EMPLOY YEAR PRICE GNP ARMED
pex sec4_4
estat vif
regress EMPLOY YEAR PRICE GNP ARMED if YEAR < 1962
pex sec4_4_short
local xs YEAR PRICE GNP ARMED
* VIF_k = 1/(1 - R2_k), by name (estat vif sorts them by size)
local out
foreach v of local xs {
    local others : list xs - v
    quietly regress `v' `others'
    local vif = 1/(1-e(r2))
    local out `out' `v' `vif'
}
pnum sec4_4_vif `out'

* 4.5 movie box office
grload F4.3
generate G = MPRATING == 1
generate PG = MPRATING == 2
generate PG13 = MPRATING == 3
foreach c in BOX BUDGET ADDICT CMNGSOON FANDANGO {
    generate double ln`c' = ln(`c')
}
regress lnBOX G PG PG13 lnBUDGET STARPOWR SEQUEL ACTION COMEDY ANIMATED HORROR lnADDICT lnCMNGSOON lnFANDANGO CNTWAIT3
pex sec4_5

* 4.6 Christensen-Greene cost function, 123 firms
grload F4.4
keep in 1/123
generate double lnC = ln(COST/PF)
generate double lnQ = ln(Q)
generate double lnQ2 = 0.5*lnQ^2
generate double lnPL = ln(PL/PF)
generate double lnPK = ln(PK/PF)
regress lnC lnQ lnQ2 lnPL lnPK
pex sec4_6
nlcom exp((1-_b[lnQ])/_b[lnQ2])
pnum sec4_6_scale estimate r(b)[1,1] se sqrt(r(V)[1,1])

* 4.7 Filippelli
grload F4.5
forvalues k = 2/10 {
    generate double X`k' = X^`k'
}
* regress drops two of the powers as collinear (see PARITY.md); the
* reference is least squares by a QR decomposition of X in Mata.
regress Y X X2 X3 X4 X5 X6 X7 X8 X9 X10
mata:
X = st_data(., ("X","X2","X3","X4","X5","X6","X7","X8","X9","X10")), J(st_nobs(), 1, 1)
y = st_data(., "Y")
Q = R = .
qrd(X, Q, R)
k = cols(X)
R1 = R[1..k, .]
b = solveupper(R1, (Q'y)[1..k])
e = y - X*b
Ri = solveupper(R1, I(k))
V = (e'e/(rows(X)-k)) * Ri*Ri'
st_matrix("fb", b')
st_matrix("fse", sqrt(diagonal(V))')
end
local nm X X2 X3 X4 X5 X6 X7 X8 X9 X10 _cons
forvalues j = 1/11 {
    file write pfile "sec4_7,`: word `j' of `nm''," %21.0g (fb[1,`j']) "," %21.0g (fse[1,`j']) _n
}
file write pfile "sec4_7,_N," %21.0g (_N) "," _n

parity_close
