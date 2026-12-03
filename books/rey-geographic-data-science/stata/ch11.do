* Rey, Arribas-Bel and Wolf, Chapter 11 -- spatial regression (ch11.do).
* Reads airbnb.csv and airbnb_knn20.csv (20 nearest neighbours, binary),
* which ch11_regression.py writes to $gds.
clear all
set maxvar 10000
do gds_setup.do
parity_open ch11

import delimited using "$gds/airbnb.csv", clear asdouble case(preserve)
local n = _N
gds_readw airbnb_knn20 `n' Wb
mata: Wr = gds_rowstd(Wb)
mata: mata drop Wb
local vars accommodates bathrooms bedrooms beds rt_Private_room rt_Shared_room pg_Condominium pg_House pg_Other pg_Townhouse

* Non-spatial regression and the residuals of coastal listings
regress log_price `vars'
pex sec11_1_m1
predict double u, residuals
ttest u, by(coastal)
pnum sec11_2_ttest t r(t) p r(p)

* Moran's I of the residuals (Cliff and Ord) and the LM tests
mata: X = (J(`n', 1, 1), st_data(., "`vars'"))
mata: r = gds_moran_resid(st_data(., "u"), X, Wr)
mata: st_numscalar("Iu", r[1]); st_numscalar("zu", (r[1] - r[2]) / sqrt(r[3]))
pnum sec11_2_moran_u I Iu p 2*normal(-abs(zu))
mata: lm = gds_lm(st_data(., "log_price"), X, Wr)
mata: st_numscalar("lm1", lm[1]); st_numscalar("lm2", lm[2]); st_numscalar("lm3", lm[3]); st_numscalar("lm4", lm[4]); st_numscalar("lm5", lm[5])
pnum sec11_2_lm lm_err lm1 lm_lag lm2 robust_lm_err lm3 robust_lm_lag lm4 sarma lm5

* Distance to Balboa Park
regress log_price `vars' d2balboa
pex sec11_3_m2

* Neighbourhood fixed effects
encode neighborhood, generate(nbh)
areg log_price `vars', absorb(nbh)
pex sec11_3_m3

* Coastal regimes
local regime
foreach r in 0 1 {
    generate double r`r'_const = coastal == `r'
    local regime `regime' r`r'_const
    foreach v of local vars {
        generate double r`r'_`v' = (coastal == `r') * `v'
        local regime `regime' r`r'_`v'
    }
}
regress log_price `regime', noconstant
pex sec11_3_m5
local eqs (r0_const = r1_const)
foreach v of local vars {
    local eqs `eqs' (r0_`v' = r1_`v')
}
test `eqs'
pnum sec11_3_chow chi2 r(F)*r(df)

* SLX: spatial lags of the property-type dummies
foreach v in pg_Condominium pg_House pg_Other pg_Townhouse {
    mata: st_store(., st_addvar("double", "w_`v'"), Wr * st_data(., "`v'"))
}
regress log_price `vars' w_pg_Condominium w_pg_House w_pg_Other w_pg_Townhouse
pex sec11_4_m6

* Spatial error and lag models, GMM and ML
gds_spmat Wr Wr
mata: mata drop X
spregress log_price `vars', gs2sls errorlag(Wr) heteroskedastic
pex sec11_5_m7
pnum sec11_5_m7_lambda spatial _b[Wr:e.log_price]
spregress log_price `vars', gs2sls dvarlag(Wr) impower(1)
pex sec11_5_m8
pex sec11_5_m8_rho, eq(Wr)
spregress log_price `vars', ml dvarlag(Wr)
pex sec11_6_sar_ml
pex sec11_6_sar_ml_rho, eq(Wr)
spregress log_price `vars', ml errorlag(Wr)
pex sec11_6_sem_ml
pex sec11_6_sem_ml_lambda, eq(Wr)

* Kelejian-Prucha Moran test of the OLS residuals (shown, not compared)
quietly regress log_price `vars'
estat moran, errorlag(Wr)

parity_close
