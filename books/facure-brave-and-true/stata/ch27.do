* Facure, Appendix -- Debiasing with Propensity Score (ch27.do).
clear all
do fb_setup.do
parity_open ch27

program define pcorr
    * pcorr <id> <target> <vars> [weight] [if]: correlation of each var with target
    syntax anything(name=args) [aweight] [if]
    gettoken id args : args
    gettoken target vars : args
    quietly correlate `vars' `target' [`weight'`exp'] `if'
    tempname C
    matrix `C' = r(C)
    local k : word count `vars'
    forvalues i = 1/`k' {
        local v : word `i' of `vars'
        file write pfile "`id',`v'," %21.0g (`C'[`i', `k' + 1]) ",0" _n
    }
end

fbcsv invest_email.csv
quietly count if em1 == 0 & em1_ps > 0.9
pnum ex27_1 n_untreated_high_ps r(N)

pcorr ex27_2_em1 em1 age income insurance invested converted
pcorr ex27_2_conv converted age income insurance invested em1

gen double w = em1/em1_ps + (1 - em1)/(1 - em1_ps)
pcorr ex27_3 em1 age income insurance invested converted [aweight=w]

logit em1 age income insurance invested
pex ex27_4
predict double ps, pr
gen double w_logit = em1/ps + (1 - em1)/(1 - ps)
pcorr ex27_5 em1 age income insurance invested [aweight=w_logit]

gen double w3 = cond(em3, 1/em3_ps, 1/(1 - em3_ps))
pcorr ex27_6 em3 age income insurance invested [aweight=w3]
pcorr ex27_7 em3 age income insurance invested [aweight=w3] if age > 40

parity_close
