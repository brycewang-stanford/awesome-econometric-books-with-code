* Barrett, D'Agostino McGowan and Gerke, Causal Inference in R, Chapter 5 --
* not just a statistical problem (ch05.do).
clear all
do cir_setup.do
parity_open ch05

circsv datasaurus_dozen
levelsof dataset, local(ds)
local out
foreach d of local ds {
    quietly correlate x y if dataset == "`d'"
    local out `out' `d' `r(rho)'
}
pnum ex5_1 `out'

circsv causal_quartet
levelsof dataset, local(ds)
local j 0
local fit
foreach d of local ds {
    local ++j
    regress outcome exposure if dataset == "`d'"
    pex ex5_2_d`j'_x
    local r2a = e(r2)
    quietly predict double r1 if dataset == "`d'", resid
    regress outcome exposure covariate if dataset == "`d'"
    pex ex5_2_d`j'_xz
    local r2b = e(r2)
    quietly predict double r2 if dataset == "`d'", resid
    quietly gen double s1 = r1^2
    quietly gen double s2 = r2^2
    quietly summarize s1
    local m1 = r(mean)
    quietly summarize s2
    local fit `fit' rmse`j' sqrt(`r(mean)')-sqrt(`m1') r2_`j' `r2b'-`r2a'
    drop r1 r2 s1 s2
    quietly correlate exposure covariate if dataset == "`d'"
    psc ex5_2_d`j'_cor r(rho)
}
pnum ex5_3 `fit'

circsv causal_quartet_time
levelsof dataset, local(ds)
local j 0
foreach d of local ds {
    local ++j
    regress outcome_followup exposure_baseline covariate_baseline if dataset == "`d'"
    pex ex5_4_d`j'
}

parity_close
