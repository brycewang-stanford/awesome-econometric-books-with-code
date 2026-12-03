clear
set scheme stsj


webuse nlsw88
graph matrix wage ttl_exp tenure hours, half msize(tiny)


regress wage ttl_exp tenure c.grade##c.grade
avplots, ms(Oh) msize(tiny) col(2) ylabel(, angle(0)) commonscheme


quietly regress wage ttl_exp tenure c.grade i.(race south smsa union)
estat ovtest
estat ovtest, rhs

quietly regress wage ttl_exp tenure grade i.(race south smsa union)
rvpplot ttl_exp, ms(Oh) msize(tiny) yline(0) ylabel(, angle(0))


regress wage c.ttl_exp##c.grade tenure i.(race south smsa union)
margins, dydx(*)

quietly regress wage c.ttl_exp##c.grade tenure i.(race south smsa union)
predict double lev if e(sample), leverage
predict double eps if e(sample), residual
generate double eps2 = eps^2
summarize wage if e(sample)

gsort -lev
list idcode wage lev eps2 in 1/5, noobs

gsort -eps2
list idcode wage lev eps2 in 1/5, noobs

predict double dfits if e(sample), dfits

gsort -dfits
quietly generate cutoff = abs(dfits) > 2*sqrt((e(df_m)+1)/e(N)) & e(sample)
replace cutoff = . if !e(sample)
summarize wage if e(sample), detail
list idcode wage dfits if cutoff==1 & e(sample), noobs separator(0)

quietly regress wage c.ttl_exp##c.grade tenure i.(race south smsa union)
dfbeta ttl_exp
quietly generate dfcut = abs(_dfbeta_1) > 2/sqrt(e(N)) & e(sample)
replace dfcut = . if !e(sample)
summarize ttl_exp if e(sample), detail
list idcode wage ttl_exp _dfbeta_1 if dfcut==1 & e(sample), noobs separator(0)

webuse nlsw88,clear
generate lwage = log(wage)
regress lwage ttl_exp tenure c.grade i.(race south smsa union), robust
estimates store LogLinear
levpredict w_norm, print
levpredict w_duan, duan print
summarize wage w_norm w_duan if e(sample)

poisson wage ttl_exp tenure c.grade i.(race south smsa union), robust nolog
estimates store Poisson
predict w_poisson if e(sample), n
summarize wage w_poisson if e(sample)

glm wage ttl_exp tenure c.grade i.(race south smsa union), family(gamma) link(log)
estimates store GLM
predict w_glm if e(sample), mu
summarize wage w_glm if e(sample)

etable, est(LogLinear Poisson GLM) col(estimates) eqrecode(lwage = xb wage = xb)

