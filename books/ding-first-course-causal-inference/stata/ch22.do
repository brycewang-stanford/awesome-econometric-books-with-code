* Ding, Chapter 22 -- Stata reference run: the mixture arithmetic of IVbinary().
clear all
do dn_setup.do
parity_open ch22
program define ivbinary
    args tag n111 n110 n101 n100 n011 n010 n001 n000
    scalar n_tr = `n111' + `n110' + `n101' + `n100'
    scalar n_co = `n011' + `n010' + `n001' + `n000'
    scalar pi_n = (`n101' + `n100') / n_tr
    scalar pi_a = (`n011' + `n010') / n_co
    scalar pi_c = 1 - pi_n - pi_a
    scalar mu_n1 = `n101' / (`n101' + `n100')
    scalar mu_a0 = `n011' / (`n011' + `n010')
    scalar mu_c1 = ((pi_c + pi_a) * `n111' / (`n111' + `n110') - pi_a * mu_a0) / pi_c
    scalar mu_c0 = ((pi_c + pi_n) * `n001' / (`n001' + `n000') - pi_n * mu_n1) / pi_c
    pnum sec22_4_`tag' pi_c pi_c pi_n pi_n pi_a pi_a mu_c1 mu_c1 mu_c0 mu_c0 mu_n1 mu_n1 mu_n0 mu_n1 mu_a1 mu_a0 mu_a0 mu_a0 tau_c mu_c1-mu_c0
end
ivbinary investigators 107 42 68 42 24 8 131 79
ivbinary flu 31 422 84 935 30 233 99 1027
parity_close
