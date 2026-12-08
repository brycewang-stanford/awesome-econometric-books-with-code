* Hamilton, Time Series Analysis, Chapter 17 (RcompHam94 p489.R): unit roots.
clear all
do ham_setup.do
parity_open ch17

hamq gnptbill
keep if inrange(q, tq(1947q1), tq(1989q1))
gen double i = TBILL
gen double y = 100*ln(GNP)
gen tt = _n

* Case 1 and Case 2, T-bill
regress i L.i, noconstant
pex ex17_489_case1
phdf ex17_489_case1_df L.i
regress i L.i
pex ex17_489_case2
phdf ex17_489_case2_df L.i
test (_cons = 0) (L.i = 1)
psc ex17_489_case2_F r(F)
dfuller i, noconstant lags(0)
psc ex17_489_urdf_none r(Zt)
dfuller i, lags(0)
psc ex17_489_urdf_drift r(Zt)

* Case 4, GNP
regress y L.y tt
pex ex17_489_case4
phdf ex17_489_case4_df L.y
test (L.y = 1) (tt = 0)
psc ex17_489_case4_F r(F)
dfuller y, trend lags(0)
psc ex17_489_urdf_trend r(Zt)

* Phillips-Perron, q = 4
pperron i, lags(4)
pnum ex17_489_pp_tbill Z_rho r(Zrho) Z_t r(Zt)
pperron y, trend lags(4)
pnum ex17_489_pp_gnp Z_rho r(Zrho) Z_t r(Zt)

* ADF with four lagged differences
regress i L(1/4)D.i L.i
pex ex17_489_adf_tbill
phdf ex17_489_adf_tbill_df L.i L1D.i L2D.i L3D.i L4D.i
psc ex17_489_adf_tbill_t4 _b[L4D.i]/_se[L4D.i]
dfuller i, lags(4)
psc ex17_489_urdf4_drift r(Zt)
regress y L(1/4)D.y L.y tt
pex ex17_489_adf_gnp
phdf ex17_489_adf_gnp_df L.y L1D.y L2D.y L3D.y L4D.y
test (L.y = 1) (tt = 0)
psc ex17_489_adf_gnp_F r(F)
dfuller y, trend lags(4)
psc ex17_489_urdf4_trend r(Zt)

* general to specific from 10 lags
local chosen 0
forvalues k = 10(-1)1 {
    quietly regress y L(1/`k')D.y L.y tt
    local p = 2*ttail(e(df_r), abs(_b[L`k'D.y]/_se[L`k'D.y]))
    if `chosen' == 0 & `p' < .05 local chosen `k'
}
psc ex17_489_gts_lag `chosen'

parity_close
