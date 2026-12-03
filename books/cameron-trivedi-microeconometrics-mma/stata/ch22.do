* Cameron and Trivedi, Chapter 22 -- panel GMM in first differences
* (mma22p1pangmm.do): PSID hours, 2SLS and two-step GMM with panel-robust
* weighting, base-case and stacked (year-interacted) instruments.
clear all
do mma_setup.do
parity_open ch22
set matsize 800

infile lnhr lnwg kids ageh agesq disab id year using "$mma/MOMprecise.dat", clear
xtset id year
foreach v in lnhr lnwg kids ageh agesq disab {
    gen d`v' = D.`v'
}
foreach v in kids ageh agesq disab {
    gen `v'l1 = L.`v'
    gen `v'l2 = L2.`v'
}
gen lnwgl2 = L2.lnwg
local lagvars agehl1 agesql1 kidsl1 disabl1 agehl2 agesql2 kidsl2 disabl2 lnwgl2
global ZSTACKED
forvalues i = 1/8 {
    local k = 0
    foreach v of local lagvars {
        local ++k
        gen z`k'y`i' = cond(year == 1980 + `i', `v', 0)
        global ZSTACKED $ZSTACKED z`k'y`i'
    }
}
global XREG dlnwg dkids dageh dagesq ddisab
global ZBASECASE kidsl1 agehl1 agesql1 disabl1 agehl2 kidsl2 agesql2 disabl2 lnwgl2
keep if year >= 1981

* ---- Table 22.2: OLS and 2SLS ----
regress dlnhr $XREG, noconstant
pex sec22_3_ols
regress dlnhr $XREG, noconstant robust
pex sec22_3_ols_het
regress dlnhr $XREG, noconstant cluster(id)
pex sec22_3_ols_panel
foreach z in base stack {
    local Z = cond("`z'" == "base", "$ZBASECASE", "$ZSTACKED")
    ivregress 2sls dlnhr ($XREG = `Z'), noconstant small
    pex sec22_3_iv_`z'
    ivregress 2sls dlnhr ($XREG = `Z'), noconstant robust small
    pex sec22_3_iv_`z'_het
    ivregress 2sls dlnhr ($XREG = `Z'), noconstant vce(cluster id) small
    pex sec22_3_iv_`z'_panel
}

* ---- Table 22.2: two-step GMM by hand (the book's panelgmm) ----
mata:
void panelgmm(string scalar zlist, string scalar id)
{
    real matrix Z, X, ZZi, ZX, A, S, Si, S2i, V2, VG, info
    real colvector y, ids, Zy, b2, u, bg, ug
    real rowvector uZ
    real scalar k
    Z = st_data(., tokens(zlist)); X = st_data(., tokens("$XREG"))
    y = st_data(., "dlnhr"); ids = st_data(., "id")
    ZZi = invsym(Z'Z); ZX = Z'X; Zy = Z'y
    A = invsym(ZX'ZZi*ZX)
    b2 = A*ZX'ZZi*Zy
    u = y - X*b2
    info = panelsetup(ids, 1)
    S = clS(Z, u, info)
    V2 = A*ZX'ZZi*S*ZZi*ZX*A
    Si = invsym(S)
    bg = invsym(ZX'Si*ZX)*ZX'Si*Zy
    ug = y - X*bg
    S2i = invsym(clS(Z, ug, info))
    VG = invsym(ZX'S2i*ZX)
    uZ = ug'Z
    k = cols(X)
    st_matrix("b2", b2'); st_matrix("V2", V2)
    st_matrix("bg", bg'); st_matrix("VG", VG)
    st_numscalar("rmse2", sqrt(u'u/(rows(X)-k)))
    st_numscalar("rmseg", sqrt(ug'ug/(rows(X)-k)))
    st_numscalar("overid", uZ*S2i*uZ')
    st_numscalar("dof", cols(Z) - k)
}
real matrix clS(real matrix Z, real colvector u, real matrix info)
{
    real matrix S, zu
    real scalar g
    S = J(cols(Z), cols(Z), 0)
    for (g = 1; g <= rows(info); g++) {
        zu = colsum(panelsubmatrix(Z, g, info) :* panelsubmatrix(u, g, info))
        S = S + zu'zu
    }
    return(S)
}
end

capture program drop pmat
program define pmat
    * export a coefficient row vector and a covariance matrix as an example
    args id b V
    local k = colsof(`b')
    forvalues j = 1/`k' {
        local nm : word `j' of $XREG
        file write pfile "`id',`nm'," %21.0g (`b'[1,`j']) "," %21.0g (sqrt(`V'[`j',`j'])) _n
    }
    file write pfile "`id',_N," %21.0g (_N) "," _n
end

sort id year
foreach z in base stack {
    local Z = cond("`z'" == "base", "$ZBASECASE", "$ZSTACKED")
    mata: panelgmm("`Z'", "id")
    pmat sec22_3_2sls_`z'_byhand b2 V2
    pmat sec22_3_gmm_`z' bg VG
    pnum sec22_3_gmm_`z'_stats rmse_2sls rmse2 rmse_gmm rmseg overid overid dof dof
}

* ---- first stages and Shea's partial R2 ----
capture program drop fstage
program define fstage
    syntax varname, id(name) z(string) [cluster]
    if "`cluster'" != "" regress `varlist' `z', cluster(id)
    else regress `varlist' `z'
    local r2 = e(r2)
    test `z'
    pnum `id' r2 `r2' F r(F)
end
fstage dlnwg, id(sec22_3_fs_dlnwg_base_panel) z($ZBASECASE) cluster
fstage dlnwg, id(sec22_3_fs_dlnwg_base) z($ZBASECASE)
fstage dlnwg, id(sec22_3_fs_dlnwg_stack_panel) z($ZSTACKED) cluster
fstage dlnwg, id(sec22_3_fs_dlnwg_stack) z($ZSTACKED)
foreach v in dkids dageh dagesq ddisab {
    fstage `v', id(sec22_3_fs_`v'_stack_panel) z($ZSTACKED) cluster
}
regress dlnwg dkids dageh dagesq ddisab
predict x1res, resid
foreach v of global XREG {
    regress `v' $ZBASECASE
    predict `v'hat, xb
}
regress dlnwghat dkidshat dagehhat dagesqhat ddisabhat
predict x1hatres, resid
corr x1res x1hatres
psc sec22_3_shea r(rho)^2

parity_close
