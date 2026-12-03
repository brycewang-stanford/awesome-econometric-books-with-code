* Cameron and Trivedi, Chapter 5.9 -- ML and NLS estimation of an exponential
* regression on generated data (mma05p1mle.do, mma05p2nls.do,
* mma05p3nlsbyml.do, mma05p4margeffects.do).
clear all
do mma_setup.do
parity_open ch05

infile y x using "$mma/mma05data.asc", clear

* ---- Table 5.7, OLS ----
regress y x
pex ex5_7_ols
regress y x, robust
pex ex5_7_ols_robust

* ---- Table 5.7, exponential ML: streg and the book's ml program ----
stset y
streg x, dist(exp) nohr
pex ex5_7_ml
streg x, dist(exp) nohr vce(robust)
pex ex5_7_ml_robust
program define mleexp0
    args lnf theta
    quietly replace `lnf' = `theta' - $ML_y1*exp(`theta')
end
ml model lf mleexp0 (y = x)
ml maximize
pex ex5_7_ml_program
gen lamdaml = exp(_b[_cons] + _b[x]*x)
gen yhatml = 1/lamdaml
gen lnfml = ln(lamdaml) - y*lamdaml
quietly summarize lnfml
psc ex5_7_ml_ll r(sum)
quietly summarize y
gen y_ybarsq = (y - r(mean))^2
gen y_yhatsqml = (y - yhatml)^2
quietly summarize y_ybarsq
local sst = r(mean)
quietly summarize y_yhatsqml
psc ex5_7_ml_r2 1 - r(mean)/`sst'

* ---- Table 5.7, NLS: E[y|x] = exp(-b1 - b2 x) ----
nl (y = exp(-{b1int=1} - {b2x=0}*x))
pexall ex5_7_nls
predict yhatnls, yhat
predict residnls, residuals
nl (y = exp(-{b1int=1} - {b2x=0}*x)), vce(robust)
pexall ex5_7_nls_robust
* the book's robust standard errors: residual on the derivatives, robust
gen d1 = yhatnls
gen d2 = x*yhatnls
regress residnls d1 d2, noconstant robust
* (the coefficients are zero up to the convergence tolerance of nl)
pnum ex5_7_nls_robust_byhand se_d1 _se[d1] se_d2 _se[d2]
* standard errors using Var[u|x] = exp(x'b)^2
gen ds1 = yhatnls*yhatnls
gen ds2 = x*yhatnls*yhatnls
matrix accum DSD = ds1 ds2, noconstant
matrix accum DD = d1 d2, noconstant
matrix V = syminv(DD)*DSD*syminv(DD)
pnum ex5_7_nls_se_known b1 sqrt(V[1,1]) b2 sqrt(V[2,2])
gen lnfnls = ln(1/yhatnls) - y/yhatnls
quietly summarize lnfnls
psc ex5_7_nls_ll r(sum)
gen y_yhatsqnls = (y - yhatnls)^2
quietly summarize y_yhatsqnls
psc ex5_7_nls_r2 1 - r(mean)/`sst'

* ---- Table 5.7, weighted NLS (weight 1/yhat) and FGNLS (weight 1/yhat^2) ----
gen wwnls = 1/yhatnls
nl (y = exp(-{b1int=1} - {b2x=0}*x)) [aweight=wwnls]
pexall ex5_7_wnls
nl (y = exp(-{b1int=1} - {b2x=0}*x)) [aweight=wwnls], vce(robust)
pexall ex5_7_wnls_robust
predict yhatwnls, yhat
gen y_yhatsqwnls = (y - yhatwnls)^2
quietly summarize y_yhatsqwnls
psc ex5_7_wnls_r2 1 - r(mean)/`sst'
gen wfgnls = (1/yhatnls)^2
nl (y = exp(-{b1int=1} - {b2x=0}*x)) [aweight=wfgnls]
pexall ex5_7_fgnls
nl (y = exp(-{b1int=1} - {b2x=0}*x)) [aweight=wfgnls], vce(robust)
pexall ex5_7_fgnls_robust
predict yhatfgnls, yhat
gen lnffgnls = ln(1/yhatfgnls) - y/yhatfgnls
quietly summarize lnffgnls
psc ex5_7_fgnls_ll r(sum)
gen y_yhatsqfgnls = (y - yhatfgnls)^2
quietly summarize y_yhatsqfgnls
psc ex5_7_fgnls_r2 1 - r(mean)/`sst'

* ---- NLS by ML with normal errors (mma05p3nlsbyml.do) ----
program define mlexp
    args lnf theta sigma
    tempvar res
    quietly gen double `res' = $ML_y1 - exp(-`theta')
    quietly replace `lnf' = -0.5*ln(2*_pi) - ln(`sigma') - 0.5*`res'^2/`sigma'^2
end
ml model lf mlexp (y = x) (sigma:)
ml search
ml maximize
pex sec5_9_nlsbyml
psc sec5_9_nlsbyml_sigma [sigma]_b[_cons]
ml model lf mlexp (y = x) (sigma:), vce(robust)
ml search
ml maximize
pex sec5_9_nlsbyml_robust

* ---- 5.9.4 marginal effects of the exponential ML model ----
streg x, dist(exp) nohr
gen me_an = -_b[x]*exp(-_b[_cons] - _b[x]*x)
quietly summarize me_an
local ame = r(mean)
gen fd = exp(-_b[_cons] - _b[x]*(x+1)) - exp(-_b[_cons] - _b[x]*x)
quietly summarize fd
local amefd = r(mean)
quietly summarize x
local sdx = r(sd)
gen nd = (exp(-_b[_cons] - _b[x]*(x + 0.0001*`sdx')) - exp(-_b[_cons] - _b[x]*x))/(0.0001*`sdx')
quietly summarize nd
local amend = r(mean)
quietly summarize x
pnum sec5_9_4_me ame_analytical `ame' ame_numerical `amend' ame_firstdiff `amefd' mem -_b[x]*exp(-_b[_cons]-_b[x]*r(mean))
* margins with the delta method (mfx compute, dydx predict(mean time))
margins, dydx(x) predict(mean time) atmeans
matrix T = r(table)
file write pfile "sec5_9_4_mem_delta,x," %21.0g (T[1,1]) "," %21.0g (T[2,1]) _n
margins, dydx(x) predict(mean time)
matrix T = r(table)
file write pfile "sec5_9_4_ame_delta,x," %21.0g (T[1,1]) "," %21.0g (T[2,1]) _n

parity_close
