* Croissant, Microeconometrics with R, Chapter 3 (ch03.do).
clear all
do mx_setup.do
parity_open ch03

use "$mx/growth.dta", clear
gen v = popgwth + 0.05
rename (inv school) (i e)
foreach c in gdp85 i v e {
    gen l`c' = log(`c')
}

* 3.4
regress lgdp85 li lv
pex sec3_4_full

* 3.5 subsample: drop oil (4) and lqdata (3)
keep if group == 1 | group == 2
regress lgdp85 li lv
pex sec3_5_sub
scalar r2 = e(r2)
scalar r2a = e(r2_a)
scalar F = e(F)

* 3.6
matrix T = r(table)
pnum sec3_6_confint cons_lo T[5,3] cons_hi T[6,3] li_lo T[5,1] li_hi T[6,1] lv_lo T[5,2] lv_hi T[6,2]
scalar t_i = (_b[li]-0.5)/_se[li]
scalar t_v = (_b[lv]+0.5)/_se[lv]
pnum sec3_6_t t_i t_i t_v t_v
lincom li + lv
plc sec3_6_sum
pnum sec3_6_sum_t t r(estimate)/r(se) p 2*ttail(e(df_r),abs(r(estimate)/r(se)))
test (li = 0.5) (lv = -0.5)
scalar Fj = r(F)
correlate li lv if e(sample)
scalar r_iv = r(rho)
pnum sec3_6_joint St2 t_i^2+t_v^2 Mt2 (t_i^2+t_v^2)/2 r_iv r_iv F (t_i^2+t_v^2+2*r_iv*t_i*t_v)/(1-r_iv^2)/2
psc sec3_6_joint_test Fj
gen lgdp85b = log(gdp85*sqrt(v/i))
regress lgdp85b li lv
pex sec3_6_constr
gen lvi = log(v/i)
regress lgdp85 li lvi
pex sec3_6_repar

keep if !missing(lgdp85, li, lv, le)
gen y = lgdp85
gen ii = li
gen vv = lv
gen ee = le
regress y ii vv ee
pex sec3_6_mrw
scalar dev2 = e(rss)
scalar sig2 = e(rmse)^2
test (ii + vv + ee = 0) (ee = 2*ii - 1)
psc sec3_6_wald r(F)
gen y2 = y + ee - vv
gen i2 = ii + 2*ee - 3*vv
gen e2 = ee - vv
regress y2 i2
pex sec3_6_mrw_c
scalar devc = e(rss)
scalar sigc2 = e(rmse)^2
predict ec, resid
regress y2 i2 e2 vv
pex sec3_6_mrw_nc
scalar appr = (_b[e2]/_se[e2])^2 + (_b[vv]/_se[vv])^2
pnum sec3_6_approx chisq appr F appr/2 p_chisq chi2tail(2,appr) p_F Ftail(2,71,appr/2)
psc sec3_6_lr (devc-dev2)/sig2/2
* score test: M1 X2 = residuals of e2, vv on i2
foreach v in e2 vv y2 {
    quietly regress `v' i2
    predict `v'b, resid
}
mata:
    ec = st_data(., "ec")
    X2 = st_data(., ("e2", "vv"))
    M = st_data(., ("e2b", "vvb"))
    g = X2' * ec
    st_numscalar("score", g' * invsym(M' * M) * g)
end
psc sec3_6_score score/sigc2/2
pnum sec3_6_fit r2 r2 r2_adj r2a F F
regress y2b e2b vvb, noconstant
pex sec3_6_fwl
psc sec3_6_fwl_F e(F)

* 3.7 stacked translog system, apples 1985
use "$mx/apples.dta", clear
keep if year == 1985
gen yy = otherprod + apples
gen ctot = capital + labor + materials
gen sl = labor/ctot
gen sm = materials/ctot
foreach v in pc pl pm ctot yy {
    quietly summarize `v'
    scalar m_`v' = r(mean)
}
gen pk = log(pc/m_pc)
gen lpl = log(pl/m_pl) - pk
gen lpm = log(pm/m_pm) - pk
gen ct = log(ctot/m_ctot) - pk
gen y = log(yy/m_yy)
gen y2 = 0.5*y^2
gen pl2 = 0.5*lpl^2
gen pm2 = 0.5*lpm^2
gen plm = lpl*lpm
drop pl pm
rename (lpl lpm) (pl pm)
keep ct sl sm y y2 pl pm pl2 plm pm2
gen obs = _n
expand 3
bysort obs: gen eq = _n
sort eq obs
gen response = cond(eq==1, ct, cond(eq==2, sl, sm))
gen cost_cst = eq==1
foreach x in y y2 pl pm pl2 plm pm2 {
    gen cost_`x' = (eq==1)*`x'
}
gen sl_cst = eq==2
gen sl_pl = (eq==2)*pl
gen sl_pm = (eq==2)*pm
gen sm_cst = eq==3
gen sm_pl = (eq==3)*pl
gen sm_pm = (eq==3)*pm
local X cost_cst cost_y cost_y2 cost_pl cost_pm cost_pl2 cost_plm cost_pm2 sl_cst sl_pl sl_pm sm_cst sm_pl sm_pm
regress response `X', noconstant
pex sec3_7_ols
constraint 1 cost_pl = sl_cst
constraint 2 cost_pm = sm_cst
constraint 3 cost_pl2 = sl_pl
constraint 4 cost_plm = sl_pm
constraint 5 cost_plm = sm_pl
constraint 6 cost_pm2 = sm_pm
cnsreg response `X', noconstant constraints(1/6)
pex sec3_7_cls

parity_close
