* Dogan and Taspinar, Introduction to Econometrics with Python, Chapter 28
* (Stock and Watson Ch. 18) -- asymptotics by simulation. The draws are made
* by ch28_regression_theory.py (run it first) and saved in $dg/sim.
clear all
do dg_setup.do
set type double
parity_open ch28

* Chebychev bound and the actual probability for N(0,1)
local out
forvalues d = 1/9 {
    local out `out' bound`d' 1-1/`d'^2
}
forvalues d = 1/9 {
    local out `out' actual`d' normal(`d')-normal(-`d')
}
pnum sec28_1_chebychev `out'

* Law of large numbers: m_a, m_b, m_c from 1,000 samples of size n
mata:
real matrix lln_estimators()
{
    real matrix Y
    real colvector w
    real scalar n
    Y = st_data(., .)
    n = rows(Y)
    w = 0.5:^(0::n-1)
    return((Y[1, .]', (w' * Y)' / sum(w), (colsum(Y) / n)' :+ 1/n))
}
end
foreach n in 10 100 1000 {
    use "$dg/sim/ch28_lln_n`n'.dta", clear
    mata: M = lln_estimators()
    clear
    getmata (m_a m_b m_c) = M
    psum sec28_2_lln_n`n' m_a m_b m_c
}

* Binomial(n, 5/n) and Poisson(5) cdfs at t = 0..14
local out
foreach n in 10 20 50 {
    forvalues t = 0/14 {
        local out `out' binom`n'_`t' binomial(`n',`t',5/`n')
    }
}
forvalues t = 0/14 {
    local out `out' poisson_`t' poisson(5,`t')
}
pnum sec28_3_cdf `out'

* Central limit theorem: sqrt(12 n)(Ybar - 1/2) for U(0,1)
foreach n in 10 50 100 500 1000 5000 {
    use "$dg/sim/ch28_clt_n`n'.dta", clear
    collapse (mean) y1-y1000
    gen i = 1
    reshape long y, i(i) j(sim)
    gen z = sqrt(12*`n')*(y - 1/2)
    psum sec28_4_clt_n`n' z
}

pnum sec28_5_probabilities p_normal 1-normal(0.6661) p_binomial binomialtail(100,41,exp(-1))

parity_close
