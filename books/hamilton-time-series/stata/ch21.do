* Hamilton, Time Series Analysis, Chapter 21 (RcompHam94 p660.R): ARCH.
clear all
do ham_setup.do
parity_open ch21

hamm fedfunds
keep if inrange(m, tm(1955m1), tm(2000m12))
gen double y = FFED

regress y L.y
pex ex21_660_ar1
estat archlm, lags(4)
matrix A = r(arch)
psc ex21_660_TR2 A[1,1]
predict double u if e(sample), residuals
gen double u2 = u^2
regress u2 L(1/4).u2
pex ex21_660_u2
test L3.u2 L4.u2
psc ex21_660_F34 r(F)
test L2.u2 L3.u2 L4.u2
psc ex21_660_F234 r(F)
quietly regress y L.y
local b0 = _b[_cons]
local b1 = _b[L.y]
local s2 = e(rmse)^2

* regression form, as RcompHam94 (y on a constant and L.y)
arch y L.y, arch(1/2) $tight
parch ex21_660_arch2_reg
psc ex21_660_arch2_reg_ll e(ll)
arch y L.y, arch(1/2) technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(100) vce(robust)
parch ex21_660_arch2_reg_robust

* AR(1) disturbance form. From Stata's default start Newton-Raphson stops at a lower
* local maximum (ll -206.512); started from Stata's own fit with alpha1 + alpha2 = 1
* it reaches the maximum (ll -202.422).
constraint define 9 [ARCH]L.arch + [ARCH]L2.arch = 1
arch y, ar(1) arch(1/2) constraints(9) $tight
pnum ex21_660_arch2_boundary mu _b[y:_cons] ar1 _b[ARMA:L.ar] alpha1 _b[ARCH:L.arch] alpha2 _b[ARCH:L2.arch] omega _b[ARCH:_cons] ll e(ll)
matrix b9 = e(b)
arch y, ar(1) arch(1/2) from(b9) $tight
parch ex21_660_arch2
psc ex21_660_arch2_ll e(ll)
arch y, ar(1) arch(1/2) from(b9) technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(100) vce(robust)
parch ex21_660_arch2_robust

* GMM with the moments of p. 664 (exactly identified), t = 4..552
local u  (y - {b0} - {b1}*L.y)
local u1 (L.y - {b0} - {b1}*L2.y)
local u2 (L2.y - {b0} - {b1}*L3.y)
local v  (`u'^2 - {zeta} - {alpha1}*`u1'^2 - {alpha2}*`u2'^2)
gmm (`u') (`u'*L.y) (`v') (`v'*`u1'^2) (`v'*`u2'^2), twostep winitial(identity) ///
    from(b0 `b0' b1 `b1' zeta `s2' alpha1 .1 alpha2 .1)
pall ex21_660_gmm

parity_close
