* Hansen, Probability and Statistics for Economists, Chapter 10 (ch10.do):
* chapter10.R in Stata.
clear all
do hps_setup.do
parity_open ch10

cpsload
keep if race == 1 & marital <= 2 & female == 0 & experience == 20

* Ex. 10.1
mean wage education
pex ex10_1
correlate wage education, covariance
pnum ex10_1_cov n r(N) v_wage r(Var_1) c_wage_ed r(cov_12) v_education r(Var_2)

* Ex. 10.2
gen double ww = wage/100
forvalues m = 1/4 {
    gen double w`m' = ww^`m'
}
mean w1 w2 w3 w4
pex ex10_2

* Ex. 10.3: central moments and the book's standard errors
mata:
ww = st_data(., "ww")
n = rows(ww)
cw = ww :- mean(ww)
cwm = cw, cw:^2, cw:^3, cw:^4, cw:^5
cm = mean(cwm)
cm[1] = mean(ww)
V = variance(cwm)
se2 = J(1, 4, 0)
se2[1] = variance(ww)
se2[2] = variance(cw:^2)
for (m = 3; m <= 4; m++) {
    se2[m] = V[m, m] + ((m*cm[m-1])^2)*variance(ww) - 2*m*cm[m-1]*cm[m+1]
}
st_matrix("CM", cm[1..4])
st_matrix("SE", sqrt(se2/n))
end
forvalues m = 1/4 {
    file write pfile "ex10_3,c`m'," %21.0g (CM[1,`m']) "," %21.0g (SE[1,`m']) _n
}

* Ex. 10.4
mean lwage
nlcom (gmean: exp(_b[lwage])), post
pex ex10_4
quietly summarize lwage
pnum ex10_4_sd sd_lwage r(sd)

* Ex. 10.5: the book's formula (= mean + nlcom), and GMM + nlcom
quietly correlate wage education, covariance
local c = r(cov_12)
quietly summarize wage
local mw = r(mean)
local sw = r(sd)
local n = r(N)
quietly summarize education
local me = r(mean)
local se = r(sd)
local vr = (`sw'/`me')^2 - 2*`c'*`mw'/(`me'^3) + ((`se'*`mw')^2)/(`me'^4)
pnum ex10_5 ratio `mw'/`me' vr `vr' se sqrt(`vr'/`n')
gmm (wage - {ratio}*{me}) (education - {me}), onestep winitial(identity) vce(robust) ///
    from(ratio `=`mw'/`me'' me `me')
pgmm ex10_5_gmm

* Ex. 10.6
gen double dev2 = (wage - `mw')^2
quietly summarize dev2
pnum ex10_6 sd_wage2 r(sd) se_var r(sd)/sqrt(r(N))

* Ex. 10.7: the book's estimator and delta method, then exact GMM
quietly summarize wage
local vw = r(Var)
local alpha = `mw'^2/`vw'
local beta = `vw'/`mw'
gen double wsq = wage^2
quietly correlate wage wsq, covariance
local cww2 = r(cov_12)
local vw2 = r(Var_2)
mata:
alpha = `alpha'
beta = `beta'
mw = `mw'
H = (-1/beta^2, 1/mw \ 2*(1 + alpha)/beta, -(2 + 1/alpha))
Vm = (`vw2', `cww2' \ `cww2', `vw')
Vg = H'*Vm*H/`n'
st_matrix("SG", sqrt(diagonal(Vg))')
end
file write pfile "ex10_7,shape," %21.0g (`alpha') "," %21.0g (SG[1,1]) _n
file write pfile "ex10_7,scale," %21.0g (`beta') "," %21.0g (SG[1,2]) _n
gmm (wage - {shape}*{scale}) (wage^2 - {shape}*{scale}^2 - ({shape}*{scale})^2), ///
    onestep winitial(identity) vce(robust) from(shape `alpha' scale `beta')
pgmm ex10_7_gmm

* Ex. 10.8, 10.9
quietly summarize lwage
pnum ex10_8 theta r(mean) v2 r(Var)
gen double dev4 = (wage - `mw')^4
quietly summarize dev4
local mu4 = r(mean)
local v4 = `vw'^2
pnum ex10_9 theta `mw' v2 `mu4'*`vw'/(2*`mu4'-3*`v4') r (4*`mu4'-6*`v4')/(`mu4'-3*`v4')

parity_close
