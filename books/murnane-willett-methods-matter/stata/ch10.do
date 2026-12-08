* Murnane and Willett, Methods Matter, Chapter 10 (UCLA's page: original/stata/ch10.txt).
* The page's -ivreg- (Stata 10) is -ivregress 2sls, small-; its -first- tables are
* the OLS first stages, run here with -regress-.
clear all
do mw_setup.do
parity_open ch10

capture program drop psig
program define psig
    * e(Sigma) of reg3 (lower triangle, row by row) and the corr(register, college)
    args id
    matrix S = e(Sigma)
    local k = rowsof(S)
    local out ""
    forvalues i = 1/`k' {
        forvalues j = 1/`i' {
            local out "`out' s`i'_`j' S[`i',`j']"
        }
    }
    pnum `id' `out' corr12 S[2,1]/sqrt(S[1,1]*S[2,2])
end

use "$dd/ch10_dee.dta", clear
pdetail ex10_1_sum_register register
pdetail ex10_1_sum_college college
ttest register == 0
pttest ex10_1_ttest_register one
ttest college == 0
pttest ex10_1_ttest_college one
tabulate register college, chi2
pnum ex10_2_tab chi2 r(chi2) p r(p)
pwcorr register college, sig
matrix C = r(C)
matrix P = r(sig)
pnum ex10_3_corr r C[2,1] p P[2,1]
correlate register college, covariance
pnum ex10_3_cov v11 r(Var_1) c21 r(cov_12) v22 r(Var_2)
regress register college
pex ex10_4_ols
pdetail ex10_1_sum_distance distance
ttest distance == 0
pttest ex10_1_ttest_distance one
pwcorr register college distance, sig
matrix C = r(C)
matrix P = r(sig)
pnum ex10_3_corr3 r21 C[2,1] r31 C[3,1] r32 C[3,2] p21 P[2,1] p31 P[3,1] p32 P[3,2]
correlate register college distance, covariance
matrix V = r(C)
pnum ex10_3_cov3 v11 V[1,1] v21 V[2,1] v22 V[2,2] v31 V[3,1] v32 V[3,2] v33 V[3,3]
psc ex10_5_wald V[3,1]/V[3,2]

regress college distance
pex ex10_5_first
ivregress 2sls register (college = distance), small
pex ex10_5_iv
reg3 (register = college) (college = distance), corr(u)
pexz ex10_6_3sls
psig ex10_6_sigma

regress college black hispanic otherrace distance
pex ex10_7_first
ivregress 2sls register black hispanic otherrace (college = distance), small
pex ex10_7_iv

foreach r in black hispanic otherrace {
    gen distx`r' = distance*`r'
    gen collegex`r' = college*`r'
}
foreach y in college collegexblack collegexhispanic collegexotherrace {
    regress `y' black hispanic otherrace distance distxblack distxhispanic distxotherrace
    pexz ex10_8_first_`y', single
}
ivregress 2sls register black hispanic otherrace ///
    (college collegexblack collegexhispanic collegexotherrace = ///
    distance distxblack distxhispanic distxotherrace), small
pex ex10_8_iv

reg3 (register = college collegexblack collegexhispanic collegexotherrace black hispanic otherrace) ///
     (college = distance black hispanic otherrace distxblack distxhispanic distxotherrace) ///
     (collegexblack = distance black hispanic otherrace distxblack distxhispanic distxotherrace) ///
     (collegexhispanic = distance black hispanic otherrace distxblack distxhispanic distxotherrace) ///
     (collegexotherrace = distance black hispanic otherrace distxblack distxhispanic distxotherrace), corr(u)
pexz ex10_9_3sls_a
psig ex10_9_sigma_a
reg3 (register = college collegexblack collegexhispanic collegexotherrace black hispanic otherrace) ///
     (college = distance black hispanic otherrace distxblack distxhispanic distxotherrace) ///
     (collegexblack = black distxblack) ///
     (collegexhispanic = hispanic distxhispanic) ///
     (collegexotherrace = otherrace distxotherrace), corr(u)
pexz ex10_9_3sls_b
psig ex10_9_sigma_b
reg3 (register = college collegexblack collegexhispanic collegexotherrace black hispanic otherrace) ///
     (college = distance black hispanic otherrace) ///
     (collegexblack = black distxblack) ///
     (collegexhispanic = hispanic distxhispanic) ///
     (collegexotherrace = otherrace distxotherrace), corr(u)
pexz ex10_9_3sls_c
psig ex10_9_sigma_c

parity_close
