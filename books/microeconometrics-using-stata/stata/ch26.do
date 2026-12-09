* Microeconometrics Using Stata (2nd ed.), Chapter 26: spatial regression --
* Stata reference run of mus226spatial.do; maps, spdistance and x_ols (not
* installed) are left out.
clear all
do mus_setup.do
parity_open ch26

* spregress needs the shapefile next to the data: work on cache copies
copy "$mus/mus226georgia.dta" "$mus/ch26_georgia.dta", replace
copy "$mus/mus226georgia_shp.dta" "$mus/mus226georgia_shp.dta", replace
local here = c(pwd)
cd "$mus"
use ch26_georgia, clear
spset, modify shpfile(mus226georgia_shp)
capture spmatrix drop W
spmatrix create contiguity W
cd "`here'"

psum sec26_3_summ hrate ln_population poverty
spgenerate Whrate = W*hrate
psum sec26_4_summ_w Whrate
qui correlate hrate Whrate
psc sec26_4_corr r(rho)
regress hrate ln_population poverty, vce(robust)
pex sec26_4_ols_rob
regress hrate ln_population poverty Whrate, vce(robust)
pex sec26_4_ols_w
qui regress hrate ln_population poverty
estat moran, errorlag(W)
psc sec26_5_moran r(chi2)
spregress hrate ln_population poverty, gs2sls heteroskedastic
pex sec26_6_gs2sls_ols, eq(hrate)
spregress hrate ln_population poverty, gs2sls dvarlag(W) heteroskedastic
pnz sec26_6_sar_gmm
pnz sec26_6_sar_iv
spregress hrate ln_population poverty, ml dvarlag(W)
pkeep sec26_6_sar_ml hrate:ln_population hrate:poverty hrate:_cons W:hrate
estat impact
matrix d = r(b_direct)
matrix i = r(b_indirect)
matrix t = r(b_total)
psc sec26_6_impml_direct_lnpop d[1,1]
psc sec26_6_impml_indirect_lnpop i[1,1]
psc sec26_6_impml_total_lnpop t[1,1]
spregress hrate ln_population poverty, gs2sls errorlag(W) heteroskedastic
pnz sec26_7_sem_gmm
spregress hrate ln_population poverty, ml errorlag(W)
pkeep sec26_7_sem_ml hrate:ln_population hrate:poverty hrate:_cons W:e.hrate
spregress hrate ln_population poverty, gs2sls dvarlag(W) errorlag(W) ///
    ivarlag(W: ln_population poverty) heteroskedastic
pnz sec26_8_sarar_durbin
spivregress hrate ln_population (poverty=gini), gs2sls dvarlag(W) heteroskedastic
pnz sec26_8_spiv

parity_close
