* McNulty, Handbook of Regression Modeling in People Analytics, Chapter 9 (ch09.do).
clear all
do hrpa_setup.do
parity_open ch09

import delimited using "$csv/speed_dating.csv", clear asdouble case(preserve)
keep if !missing(dec, agediff, samerace, attr, intel, prob)

logit dec agediff samerace attr intel prob
pex ex9_1
melogit dec agediff samerace attr intel prob || iid:, intmethod(laplace)
pex ex9_2
pnse ex9_2_var var_iid _b[/var(_cons[iid])] _se[/var(_cons[iid])]

keep if inlist(iid, 252, 254, 256)
logit dec attr prob
pex ex9_3
melogit dec attr prob || iid:, intmethod(laplace)
pex ex9_3_mixed
pnse ex9_3_mixed_var var_iid _b[/var(_cons[iid])] _se[/var(_cons[iid])]

* --- CFA and SEM ---
import delimited using "$csv/politics_survey.csv", clear asdouble case(preserve)
sem (Pol -> Pol1 Pol2 Pol3) (Hab -> Hab1 Hab2 Hab3) (Loc -> Loc1 Loc2 Loc3) ///
    (Env -> Env1 Env2) (Int -> Int1 Int2) (Pers -> Pers1 Pers2 Pers3)   ///
    (Nat -> Nat1 Nat2 Nat3) (Eco -> Eco1 Eco2), latent(Pol Hab Loc Env Int Pers Nat Eco)
estat gof, stats(all)
pnum ex9_4 chisq r(chi2_ms) df r(df_ms) cfi r(cfi) tli r(tli) rmsea r(rmsea) srmr r(srmr)
sem (Pol -> Pol1 Pol2) (Hab -> Hab1 Hab2 Hab3) (Loc -> Loc2 Loc3)       ///
    (Env -> Env1 Env2) (Int -> Int1 Int2) (Pers -> Pers2 Pers3)         ///
    (Nat -> Nat1 Nat2) (Eco -> Eco1 Eco2), latent(Pol Hab Loc Env Int Pers Nat Eco)
estat gof, stats(all)
pnum ex9_5 chisq r(chi2_ms) df r(df_ms) cfi r(cfi) tli r(tli) rmsea r(rmsea) srmr r(srmr)
sem (Pol -> Pol1 Pol2) (Hab -> Hab1 Hab2 Hab3) (Loc -> Loc2 Loc3)       ///
    (Env -> Env1 Env2) (Int -> Int1 Int2) (Pers -> Pers2 Pers3)         ///
    (Nat -> Nat1 Nat2) (Eco -> Eco1 Eco2)                               ///
    (Overall <- Pol Hab Loc Env Int Pers Nat Eco), latent(Pol Hab Loc Env Int Pers Nat Eco) vce(eim) ltolerance(1e-15) tolerance(1e-12) nrtolerance(1e-12)
local list
foreach v in Pol Hab Loc Env Int Pers Nat Eco {
    local list `list' `v' _b[Overall:`v'] _se[Overall:`v']
}
pnse ex9_6_paths `list'
estat gof, stats(all)
pnum ex9_6 chisq r(chi2_ms) df r(df_ms) cfi r(cfi) tli r(tli) rmsea r(rmsea) srmr r(srmr)
sem, standardized

parity_close
