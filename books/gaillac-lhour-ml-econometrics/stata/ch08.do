* Gaillac and L'Hour, Chapter 8 -- the R-learner illustration (Figure 8.1, the
* draw written by ch08_heterogeneity.py) and the JTPA: OLS and IV by sex.
* lassopsi: penalty loadings from the lasso residuals, as sp.rlasso(post=False).
clear
do gl_setup.do
parity_open ch08

import delimited using "$gl/sim/ch08_rlearner.csv", clear asdouble
foreach g in 1 0 {
    local name = cond(`g' == 1, "treated", "untreated")
    rlasso y w1-w800 if d == `g', robust lassopsi
    matrix B = e(beta)
    local kept = e(s)
    pnum ex8_1_lasso_`name' b0 B[1,colnumb(B,"_cons")] w1 B[1,colnumb(B,"w1")] kept `kept'
}

import delimited using "$gl/jtpa.csv", clear asdouble
global xf hsorged black hispanic married wkless13 afdc class_tr ojt_jsa age2225 age2629 ///
    age3035 age3644 age4554 f2sms
global xm hsorged black hispanic married wkless13 class_tr ojt_jsa age2225 age2629 ///
    age3035 age3644 age4554 f2sms
foreach sex in female male {
    local m = "`sex'" == "male"
    local xs = cond(`m', "$xm", "$xf")
    regress earnings training `xs' if male == `m'
    pone ex8_2_ols_`sex' training
    ivregress 2sls earnings `xs' (training = assignmt) if male == `m', small
    pone ex8_2_iv_`sex' training
}

parity_close
