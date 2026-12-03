* Clarke, Applied Microeconometrics, Chapter 9 -- penalised regression (ch09.do)
* The author's Stata code. Changes, all marked: the DML folds are read from
* the split ch09_machine_learning.py writes (run it first); left out: the
* cross-validated lasso and elastic-net fits and xporegress (Stata's fold
* RNG), cate and h2o (Stata 19); results are exported for tools/compare.py.
clear all
do cl_setup.do
parity_open ch09

* -- Farrell (2015)
use "$cl/Farrell_2015.dta", clear
reg y treat if nsw == 1, vce(robust)
pex ex9_1_nsw
local covariates v3-v12
local continuous_interactions v13-v34
local dummy_interactions v35-v48
local polynomials v49-v173
reg y treat if nsw == 0, vce(robust)
pex ex9_1_psid
reg y treat `covariates' `continuous_interactions' `dummy_interactions' `polynomials' if nsw == 0, vce(robust)
pcoef ex9_1_psid_controls treat
lasso linear y `covariates' `continuous_interactions' `dummy_interactions' `polynomials' if nsw == 0, selection(none)
estimates store Lnone
foreach lam in 10 1000 {
    estimates restore Lnone
    lassoselect lambda = `lam'
    local sel `e(othervars_sel)'
    local k : word count `sel'
    pnum ex9_2_lasso`lam' n_selected `k'
    reg y `sel' if nsw == 0
    pex ex9_2_post`lam'
}
lasso linear y `covariates' `continuous_interactions' `dummy_interactions' `polynomials' if nsw == 0, selection(plugin)
local sel `e(othervars_sel)'
local k : word count `sel'
pnum ex9_2_plugin n_selected `k'

* -- Belloni, Chernozhukov and Hansen (2014): the book's variable construction
use "$cl/Belloni_et_al_2014", clear
qui {
  drop if statenum == 9
  drop if year < 85 | year > 97
  gen trend = (year - 85)/12
  tsset statenum year
  replace xxincome = xxincome/100
  replace xxpover  = xxpover/100
  replace xxafdc15 = xxafdc15/10000
  replace xxbeer   = xxbeer/100
  local xx      xxprison xxpolice xxunemp xxincome xxpover xxafdc15 xxgunlaw xxbeer
  local Dxx
  local Dxx2
  foreach x of local xx {
      gen D`x'  = D.`x'
      gen D`x'2 = D`x'^2
      local Dxx  `Dxx'  D`x'
      local Dxx2 `Dxx2' D`x'2
  }
  local DxxInt
  foreach var1 of varlist `Dxx' {
      foreach var2 of varlist `Dxx' {
          if `"`var2'"'==`"`var1'"' break
          else {
              gen `var1'X`var2' = `var1'*`var2'
              local DxxInt `DxxInt' `var1'X`var2'
          }
      }
  }
  local Lxx
  local Lxx2
  foreach x of local xx {
      gen L`x'  = L.`x'
      gen L`x'2 = L`x'^2
      local Lxx  `Lxx'  L`x'
      local Lxx2 `Lxx2' L`x'2
  }
  local Mxx
  local Mxx2
  foreach x of local xx {
      bys statenum: egen M`x' = mean(`x')
      gen M`x'2 = M`x'^2
      local Mxx  `Mxx'  M`x'
      local Mxx2 `Mxx2' M`x'2
  }
  local xx0
  local xx02
  foreach x of local xx {
      by statenum: gen `x'0 = `x'[1]
      gen `x'02 = `x'0^2
      local xx0  `xx0'  `x'0
      local xx02 `xx02' `x'02
  }
  local Dxx0
  local Dxx02
  foreach x of local Dxx {
      by statenum: gen `x'0 = `x'[2]
      gen `x'02 = `x'0^2
      local Dxx0  `Dxx0'  `x'0
      local Dxx02 `Dxx02' `x'02
  }
  local inputs `Dxx' `Dxx2' `DxxInt' `Lxx' `Lxx2' `Mxx' `Mxx2' `xx0' `xx02' `Dxx0' `Dxx02'
  local intT
  foreach x of varlist `inputs' {
      gen `x'Xt  = `x'*trend
      gen `x'Xt2 = `x'*trend^2
      local intT `intT' `x'Xt `x'Xt2
  }
  foreach name in viol prop murd {
      gen D`name'               = D.efa`name'
      by statenum: gen `name'0  = efa`name'[1]
      by statenum: gen D`name'0 = D`name'[2]
      gen `name'02              = `name'0^2
      gen D`name'02             = D`name'0^2
      gen `name'0Xt             = `name'0*trend
      gen `name'0Xt2            = `name'0*(trend^2)
      gen `name'02Xt            = `name'02*trend
      gen `name'02Xt2           = `name'02*(trend^2)
      gen D`name'0Xt            = D`name'0*trend
      gen D`name'0Xt2           = D`name'0*(trend^2)
      gen D`name'02Xt           = D`name'02*trend
      gen D`name'02Xt2          = D`name'02*(trend^2)
      local c`name'  `name'0 `name'0Xt `name'0Xt2 `name'02 `name'02Xt `name'02Xt2 D`name'0 D`name'0Xt D`name'0Xt2 D`name'02 D`name'02Xt D`name'02Xt2
      local All`name' `c`name'' `inputs' `intT'
  }
  gen Dyviol = D.lpc_viol
  gen Dyprop = D.lpc_prop
  gen Dymurd = D.lpc_murd
}
tab year, gen(_year)
foreach crime in viol prop murd {
    reg Dy`crime' D`crime' _year3-_year13, cluster(statenum)
    pcoef ex9_3_fd_`crime' D`crime'
    qui reg Dy`crime' D`crime' `All`crime'' _year3-_year13, cluster(statenum)
    pcoef ex9_3_controls_`crime' D`crime'
}
qui lasso linear Dyviol (_year3-_year13) `Allviol', selection(plugin)
local v1 `e(othervars_sel)'
local k1 : word count `v1'
qui lasso linear Dviol (_year3-_year13) `Allviol', selection(plugin)
local v2 `e(othervars_sel)'
local k2 : word count `v2'
pnum ex9_4_pds_selected_viol y `k1' d `k2'
reg Dyviol Dviol `v1' `v2' _year3-_year13, cluster(statenum)
pcoef ex9_4_pds_viol Dviol
foreach crime in viol prop murd {
    dsregress Dy`crime' D`crime', controls((_year3-_year13) `All`crime'') cluster(statenum)
    pcoef ex9_4_ds_`crime' D`crime'
    pnum ex9_4_ds_selected_`crime' n `=e(k_controls_sel)'
    lassoinfo
}

* DML by hand. book: set seed 121316 / splitsample, generate(split) nsplit(10)
merge 1:1 statenum year using "$sim/ch09_folds.dta", nogen
gen Ytilde = .
gen Dtilde = .
foreach fold of numlist 1(1)10 {
    qui lasso linear Dyviol (_year3-_year13) `Allviol' if split!=`fold', selection(plugin)
    qui reg Dyviol `e(allvars_sel)' if split!=`fold'
    predict Ytilde`fold' if split==`fold', resid
    replace Ytilde = Ytilde`fold' if split==`fold'
    qui lasso linear Dviol (_year3-_year13) `Allviol' if split!=`fold', selection(plugin)
    qui reg Dviol `e(allvars_sel)' if split!=`fold'
    predict Dtilde`fold' if split==`fold', resid
    replace Dtilde = Dtilde`fold' if split==`fold'
}
reg Ytilde Dtilde, cluster(statenum)
pex ex9_5_dml

* -- Oreopoulos (2011)
use "$cl/Oreopoulos_2011.dta", clear
gen Y = callback * 100
local X_with_D canadian_name female ba_quality extracurricular_skills language_skills ma same_exp exp_highquality reference accreditation legal
regress Y `X_with_D', robust
pex ex9_6_ols
gen canadian_name_female = female * canadian_name
gen canadian_name_BA     = ba_quality * canadian_name
local X_with_D_interact canadian_name canadian_name_female canadian_name_BA female ba_quality extracurricular_skills language_skills ma same_exp exp_highquality reference accreditation legal
regress Y `X_with_D_interact', robust
pex ex9_6_interactions

parity_close
