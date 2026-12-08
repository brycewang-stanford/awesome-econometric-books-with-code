# Porting plan: Tsay, *Multivariate Time Series Analysis with R and Financial Applications*

Status: **done (2026-12-08, StatsPAI 1.47.0).** Six chapter scripts (ch01–ch03, ch05–ch07), 106
results compared with Stata 18: 105 ✅, 0 ⚠️, 1 ❌ (`ex6_6_loadings`: `sp.factor` orders ML factors
as R does, not as Stata does), no 🎲. Chapter 4 and the VARMA, constrained-model and multivariate
volatility examples are not covered (see the README). Notes on StatsPAI:
[`StatsPAI问题汇总-tsay-multivariate-time-series-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-tsay-multivariate-time-series-done.md).

Tsay (Wiley, 2014) covers VAR, VARMA, structural VARMA specification,
cointegration, factor models and multivariate volatility with his R package MTS; the port covers
the R sessions `rcommands_ch1.txt`–`rcommands_ch7.txt`.

## Scope

- Book's code: [`original/rcommands_chN.txt`](original/), seven R sessions **with their printed
  output** (7380 lines; commands start with `> `), plus `mbcluster.r` (Bayesian model-based
  clustering, 282 lines). The functions are in CRAN MTS (not copied). The printed output is the
  book's reference: compare with it in the notes.
- Data module: [`mts_data.py`](mts_data.py), `read(name)` reads a file as `read.table(...,
  header=T)` does; `scan(name)`; `ch1/q-fdebt` vs `ch2/q-fdebt` differ. `w-7fx.txt` in the code is
  posted as `w-fx7`.
- Planned scripts: 6 chapter scripts (ch01–ch03, ch05–ch07), 61 example ids: 33 checkable
  against Stata (✅), 1 approximate (⚠️), no Monte Carlo, 27 not comparable (⛔).
- Out of scope: Chapter 4 (Kronecker indices and scalar component models: `Kronspec`, `Kronid`,
  `Kronfit`, `SCMid2`, `SCMfit` — no StatsPAI or Stata counterpart; list them under Not covered);
  `MTSplot` and other figures; `mbcluster.r` (MCMC clustering, ch06 lines 1242–1340).

Helpers to copy (book-local `mtsfit.py` and `stata/`):

- `books/becketti-time-series-stata/`: `bkfit.py`, `stata/{bk_setup.do, pmatrix.ado, pnum.ado,
  psum.ado, pnl.ado, pall.ado}` and its ch08/ch09 scripts as templates for `sp.var`, `sp.varsoc`,
  `sp.irf`, `fevd`, `forecast`, `sp.johansen`, `sp.vec`, `sp.unitroot`.
- `books/tsay-financial-data-r/`: `tsfit.py`, `stata/{ts_setup.do, parch.ado}` (univariate GARCH
  inside DCC pre-fitting) — same author, same data conventions (`read.table` with header).
- Stata reads the data from CSV: add `write_csv()` to `mts_data.py` (`%.17g`).

## Chapter plan

Script numbers = book chapter numbers.

### ch01_linear_ts.py — Multivariate linear time series

Original code: `rcommands_ch1.txt` (67 lines). Data: `read("q-gdpunemp")`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex1_1_diff | log GDP and unemployment, differences (`diffM`) | rcommands_ch1.txt:2-19 | pandas | `gen` | ✅ trivial (data check only) |

(Chapter 1 has no estimates; merge into ch02 if preferred.)

### ch02_var.py — Stationary vector autoregressive time series

Original code: `rcommands_ch2.txt` (575 lines). Data: `read("q-gdp-ukcaus")`
→ `z = 100*diff(log(gdp))` for uk, ca, us (125 obs, 1980Q2–2011Q2).

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex2_1_gamma | theoretical Γ₀ of a VAR(1): vec(Γ₀) = (I − Φ⊗Φ)⁻¹ vec(Σ); eigenvalues | ch2.txt:2-65 | NumPy (no StatsPAI function) | Mata | ⛔ StatsPAI gap (scalar NumPy vs Mata if wanted) |
| ex2_3_ls | VAR(2) by LS "by hand": Φ̂, Σ̂ with divisor T − (kp+1), SEs from Σ̂ ⊗ (X′X)⁻¹ | ch2.txt:69-130 | `sp.var(d, ["uk","ca","us"], lags=2, se_df=...)` (check which `se_df` gives divisor T − kp − 1) | `var uk ca us, lags(1/2) dfk` | ✅ |
| ex2_3_var | `VAR(z, 2)`: estimates, ML residual covariance, AIC/BIC/HQ | ch2.txt:132-170 | `sp.var(d, lags=2)` | `var uk ca us, lags(1/2)` | ✅ (MTS prints SEs with the LS divisor and Σ̂ with T: check both) |
| ex2_4_bvar | Bayesian VAR with a conjugate prior (`BVAR`, C = 0.1·I, V₀ = I) | ch2.txt:171-202 | `sp.bvar` is Minnesota (λ₁..λ₄), not this prior | `bayes: var` (Stata 17+) with a conjugate normal–Wishart prior (`conjminnesotaprior` differs) | ⛔ both differ from MTS; document |
| ex2_5_order | `VARorder(z/100, maxp=13)`: AIC, BIC, HQ and the M(p) sequential test | ch2.txt:203-230 | `sp.varsoc(d, maxlag=13)` | `varsoc uk ca us, maxlag(13)` | ✅ criteria (MTS uses ln det Σ̃ + penalty without the constant and a common sample — compare differences across p, or recompute); ⛔ M(p) |
| ex2_7_mq | multivariate Ljung–Box `mq(resi, adj=18)` | ch2.txt:231-259 | no StatsPAI function | no built-in (`wntestmvq` SSC not installed) | ⛔ |
| ex2_8_varchi | `VARchi`: χ² test that all coefficients with abs(t) < 1.96 are zero | ch2.txt:260-267 | Wald test on `sp.var` result (check `granger_test`-style Wald API) | `test` after `var` | ✅ (Wald) |
| ex2_8_refvar | `refVAR(thres=1.96)`: constrained VAR re-estimated | ch2.txt:268-305 | no constrained VAR in StatsPAI | `constraint` + `var ..., constraints(...)` (FGLS) | ⛔ StatsPAI gap; Stata alone (MTS uses equation-by-equation LS: Stata's FGLS differs slightly) |
| ex2_9_diag | `MTSdiag` residual cross-correlations and Q(m) | ch2.txt:306-447 | gap (multivariate Q) | none | ⛔ |
| ex2_10_pred | `VARpred(m1, 8)`: forecasts and SEs (unconstrained) | ch2.txt:448-483 | `res.forecast(8)` | `fcast compute f_, step(8)` | ✅ (MTS forecast SEs ignore parameter uncertainty, like Stata's default) |
| ex2_11_irf | `VARirf(Phi, Sig)` orthogonal and not, from the refined model | ch2.txt:484-492 | `sp.irf(res, periods=12, orthogonal=True/False)` on the unconstrained VAR | `irf create`; `irf table oirf irf` | ✅ for the unconstrained VAR; ⚠️ for the constrained one |
| ex2_12_fevd | `FEVdec(Phi, Theta, Sig, lag=5)` | ch2.txt:533-575 | `res.fevd(5)` | `irf table fevd` | ✅ (unconstrained) |

### ch03_varma.py — Vector autoregressive moving-average time series

Original code: `rcommands_ch3.txt` (2104 lines). Data: `m-dec15678-6111`, `m-ibmko-0111`,
`ushog`, `m-pce` + `m-dspi`, `m-hsmort7112`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex3_1_ccm | sample cross-correlation matrices (`ccm`) of decile returns | ch3.txt:2-48, 431-508 | `sp.xcorr` pairwise (or NumPy) | `pccf.ado`-style export of `xcorr` pairs | ✅ (lag sign convention: check) |
| ex3_2_vma | VMA order (`VMAorder`) and VMA(1) by conditional / exact ML (`VMA`, `VMAe`) | ch3.txt:49-430, 558-700 | no VMA/VARMA in StatsPAI | `dfactor`/`sspace` can write a VMA(1) — exact ML | ⛔ StatsPAI gap (Stata via `sspace` possible but not planned) |
| ex3_3_varma_sim | `VARMAcov`, `VARMAsim`, `Eccm` | ch3.txt:700-749 | gap | none | ⛔ |
| ex3_4_hog_order | `VARorder(ushog, maxp=9)` | ch3.txt:750-787 | `sp.varsoc(d, maxlag=9)` | `varsoc ..., maxlag(9)` | ✅ |
| ex3_5_pce_var | `VARorder` and `VAR(zt, 3)` on PCE/DSPI growth | ch3.txt:788-876 | `sp.varsoc`; `sp.var(d, lags=3)` | `varsoc`; `var ..., lags(1/3)` | ✅ |
| ex3_6_pce_refvar | `refVAR(thres=1)` | ch3.txt:877-1031 | gap | `var, constraints()` | ⛔ StatsPAI gap |
| ex3_7_pce_varma | `VARMA(zt, p=3, q=1)`, `refVARMA` | ch3.txt:1032-1336 | gap | none | ⛔ |
| ex3_8_hs_var | `VARorder` and `VAR(dzt, 4)` on housing starts and mortgage rate | ch3.txt:1337-1422 | `sp.varsoc`; `sp.var(d, lags=4)` | `varsoc`; `var ..., lags(1/4)` | ✅ |
| ex3_9_hs_varma | `refVAR`, `Eccm`, `VARMA(p=2,q=1)`, `VARMA(p=1,q=2)` and refinements | ch3.txt:1423-2104 | gap | none | ⛔ |

### ch05_unit_roots.py — Unit-root nonstationary processes

Original code: `rcommands_ch5.txt` (1047 lines). Data: `q-ungdp-4812` (log GDP), `d-sp500-0412`
+ `d-vix-0412`, `m-bnd` (Aaa, Baa yields), `q-4macro`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex5_1_adf | `adfTest(gdp, lags=3)` types nc, c, ct (fUnitRoots) | ch5.txt:4-54 | `sp.unitroot(gdp, test="adf", trend="n"/"c"/"ct", lags=3)` | `dfuller gdp, [noconstant or trend] lags(3)` | ✅ |
| ex5_1_pp | `urppTest(gdp)` (urca `ur.pp` defaults: Z-alpha, constant, short lags) | ch5.txt:55-78 | `sp.unitroot(gdp, test="pp", trend="c", lags=⌊4(n/100)^{1/4}⌋)` | `pperron gdp, lags(l)` (Z(rho)) | ✅ |
| ex5_2_vma | VMA(1) on differenced log S&P / VIX, `refVMA` | ch5.txt:79-184 | gap | none | ⛔ |
| ex5_5_bnd_order | `VARorder(bnd)` | ch5.txt:185-225 | `sp.varsoc(bnd, maxlag=13)` | `varsoc aaa baa, maxlag(13)` | ✅ |
| ex5_5_bnd_adf | ADF on each yield (lags 3, 2, constant) | ch5.txt:226-249 | `sp.unitroot(..., lags=3/2)` | `dfuller ..., lags(3/2)` | ✅ |
| ex5_5_cajo | `ca.jo(K=2, ecdet="none")` eigen and trace; `spec="transitory"` | ch5.txt:250-346 | `sp.johansen(bnd, lags=2, trend="c", test="maxeig"/"trace")` | `vecrank aaa baa, lags(2) [max]` | ✅ |
| ex5_5_spread_adf | ADF on the spread w_t (lags 3) | ch5.txt:347-359 | `sp.unitroot(w, test="adf", trend="c", lags=3)` | `dfuller w, lags(3)` | ✅ |
| ex5_5_ecm1 | `ECMvar1(bnd, 3, wt)`: ECM with known β by LS | ch5.txt:360-392 | `sp.regress` per equation (Δz on w_{t−1}, 2 lagged Δz, constant) | `regress` per equation; or `vec, bconstraints()` with β fixed | ✅ |
| ex5_5_ecm1_ref | `refECMvar1` (drop small t) | ch5.txt:393-428 | gap (constrained) | `sureg`/`constraint` | ⛔ StatsPAI gap |
| ex5_5_ecmvar | `ECMvar(bnd, 3, beta, include.const=F)` joint estimation of β and the ECM | ch5.txt:429-494 | `sp.vec(bnd, lags=3, rank=1, trend="n")` | `vec aaa baa, lags(3) rank(1) trend(none)` | ⚠️ MTS estimates by nonlinear LS from a start β; Johansen ML is close but not equal |
| ex5_6_macro_order | `VARorderI(zt)` on q-4macro (four series) | ch5.txt:495-588 | `sp.varsoc(zt, maxlag=13)` | `varsoc ..., maxlag(13)` | ✅ (VARorderI conditions differently: compare criteria shapes) |
| ex5_6_cajo | `ca.jo(K=5, ecdet="const", spec="transitory")` eigen and trace | ch5.txt:589-668 | `sp.johansen(zt, lags=5, trend="rc")` | `vecrank ..., lags(5) trend(rconstant)` | ✅ |
| ex5_6_w_adf | ADF (6 lags) on the two cointegrating combinations | ch5.txt:669-695 | `sp.unitroot(..., lags=6)` | `dfuller ..., lags(6)` | ✅ |
| ex5_6_ecm1 | `ECMvar1(zt, 6, wt, include.const=T)` and `refECMvar1` | ch5.txt:696-1047 | `sp.regress` per equation | `regress` per equation | ✅ (refinement ⛔) |

### ch06_factor.py — Factor models and selected topics

Original code: `rcommands_ch6.txt` (1580 lines). Data: `m-hsoldhst6312`, `m-amdur`, `m-gasoil`,
`q-gdp-ukcaus`, `m-tenstocks`, `m-unempstatesAdj`, `m-sp100y2011`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex6_1_svarma | seasonal VARMA (`sVARMA`, `refsVARMA`) | ch6.txt:4-257 | gap | none | ⛔ |
| ex6_2_pca | `princomp(dur)`; VAR(1), VAR(2) on durable-goods series; PCA of residuals | ch6.txt:258-382 | `sp.pca(d)`; `sp.var(lags=1/2)`; `sp.pca(resid)` | `pca ..., covariance`; `var`; `pca` on `predict, residuals` | ✅ (princomp divides by n, Stata by n − 1: compare loadings and proportions, scale eigenvalues) |
| ex6_3_varx_order | `VARorder(zt)`, `VARXorder(zt, xt, maxp=11, maxm=2)` (gasoline/oil) | ch6.txt:383-426 | `sp.varsoc(zt, maxlag=11, exog=[...])` | `varsoc gas oil, maxlag(11) exog(...)` | ✅ for VARorder; ⚠️ VARXorder's joint (p, m) grid |
| ex6_3_varx | `VARX(zt, 2, xt, 1)` | ch6.txt:427-475 | `sp.var(d, lags=2, exog=["x", "x_L1"])` (lag columns built by hand) | `var z1 z2, lags(1/2) exog(x L.x)` | ✅ |
| ex6_3_refvarx | `refVARX(thres=1)` | ch6.txt:476-636 | gap (constrained) | `var, constraints()` | ⛔ StatsPAI gap |
| ex6_4_mlm | `Mlm(zt, xt)` multivariate linear regression; `VARorder` of its residuals | ch6.txt:637-667 | `sp.sureg` (identical regressors = OLS) or `sp.regress` per equation; `sp.varsoc(resid)` | `mvreg z1 z2 = x...`; `varsoc` | ✅ |
| ex6_4_regts | `REGts(zt, 2, xt)`: regression with VAR(2) errors, `refREGts` | ch6.txt:668-896 | gap | none | ⛔ |
| ex6_5_var3 | `VARorder(gdp)`, `VAR(gdp, 3)` (log levels) | ch6.txt:897-967 | `sp.varsoc`; `sp.var(d, lags=3)` | `varsoc`; `var ..., lags(1/3)` | ✅ |
| ex6_5_vmiss | `Vmiss`, `Vpmiss` (missing-value estimation in a VAR) | ch6.txt:968-999 | gap | none | ⛔ |
| ex6_6_pca_stocks | `princomp(rtns)` of ten stocks | ch6.txt:1000-1045 | `sp.pca(rtns)` | `pca ..., covariance` | ✅ |
| ex6_6_factanal | `factanal(rtns, 3, rotation="none")` (ML) and scores | ch6.txt:1046-1095 | `sp.factor(rtns, method="ml", n_factors=3)` | `factor ..., ml factors(3)`; `predict, regression` | ✅ (sign/rotation: compare uniquenesses and absolute loadings) |
| ex6_7_swfore | `SWfore`: diffusion-index forecasts with 10–200 PCs | ch6.txt:1096-1120 | `sp.pca` + `sp.regress` in a loop (out-of-sample) | `pca` + `regress` loop | ✅ (MSE scalars) |
| ex6_8_hfactor | `hfactor` (hierarchical factor model) | ch6.txt:1121-1196 | gap | none | ⛔ |
| ex6_9_apca | `apca(da, 3)` asymptotic PCA | ch6.txt:1197-1241 | NumPy eigen of the T×T matrix (no StatsPAI function) | Mata | ⛔ StatsPAI gap |

### ch07_mvol.py — Multivariate volatility models

Original code: `rcommands_ch7.txt` (461 lines). Data: `m-ibmsp-6111`, `m-dec125910-6111`,
`m-ibmspko-6111`, `d-xomspaapl`, `w-fx7`.

| Example id | What the book computes | Original (file:lines) | StatsPAI | Stata reference | Parity |
|---|---|---|---|---|---|
| ex7_1_march | `MarchTest` (multivariate ARCH: Q of squared norms, rank-based, Q_k(m)) | ch7.txt:1-28, 66 | no StatsPAI function | none | ⛔ |
| ex7_2_var1 | VAR(1) to remove serial correlation of decile returns | ch7.txt:29-65 | `sp.var(d, lags=1)` | `var ..., lags(1)` | ✅ |
| ex7_3_ewma | `EWMAvol(at, lambda=-0.1)` (λ estimated) | ch7.txt:74-107 | gap | none | ⛔ |
| ex7_4_bekk | `BEKK11(rtn)` | ch7.txt:108-148 | gap | none (Stata `mgarch` has no BEKK) | ⛔ |
| ex7_5_cholv | `MCholV` (Cholesky-based volatility) | ch7.txt:149-193 | gap | none | ⛔ |
| ex7_6_dccpre | `dccPre(rtn, p=0)`: univariate GARCH(1,1) per series, standardized residuals | ch7.txt:194-212 | `sp.garch(x, p=1, q=1)` per series | `arch x, arch(1) garch(1) $tight` per series | ✅ (fGarch's presample: book differs) |
| ex7_6_dcc | `dccFit` Tse–Tsui and Engle DCC on standardized residuals | ch7.txt:213-248 | gap | `mgarch dcc (r1 r2 r3 = ), arch(1) garch(1)` (joint ML, not two-step) | ⛔ StatsPAI gap; Stata alone (⚠️ against the book's two-step) |
| ex7_7_gogarch | `gogarch` (ICA) | ch7.txt:249-307 | gap | none | ⛔ |
| ex7_8_copula | `mtCopula` t-copula DCC | ch7.txt:308-415 | gap | none | ⛔ |
| ex7_9_comvol | `comVol` common volatility (weekly FX) | ch7.txt:416-461 | gap | none | ⛔ |
| ex7_1_mchdiag | `MCHdiag` model checking | ch7.txt:81, 135, 170-180, 227-237 | gap | none | ⛔ |

## Book-specific pitfalls

- **Printed output.** `rcommands_chN.txt` contains MTS output: the porting agent can quote the book
  values from there. Some outputs come from an older MTS (2014); recent MTS may print differently.
- **Degrees of freedom.** MTS `VAR` prints Σ̂ with divisor T (ML) but the hand computation in
  ch2.txt:96 uses T − (kp + 1) = 116 for the coefficient SEs. Stata `var` uses T unless `dfk`;
  `sp.var` has `se_df="stata"` — check which divisor gives which SE and say it in the notes.
- **`VARorder`** reports AIC/BIC/HQ as ln det Σ̃_p + penalty on a common sample (max lag), without
  the likelihood constants. Stata `varsoc` reports full log-likelihood criteria on a common sample:
  the minima should agree; the levels differ by constants.
- **Scaling.** Ch. 2 uses `100*diff(log(gdp))`; `VARorder(z1)` at ch2.txt:203 uses `z/100`
  (only the criteria levels change).
- **Refined (constrained) models.** Many tables report `refVAR`/`refVARMA`/`refECMvar1` output:
  these are StatsPAI gaps; do not compare unconstrained estimates with them.
- **File names.** `w-7fx.txt` in the code is `w-fx7` in `mts_data`; `ch1/q-fdebt` vs
  `ch2/q-fdebt`.
- **Two-step DCC.** MTS `dccPre` + `dccFit` is two-step (univariate GARCH, then correlations);
  Stata `mgarch dcc` is joint ML. They differ by construction.

## StatsPAI gaps found while planning

- No VMA / VARMA estimation (conditional or exact), no `Eccm`, no seasonal VARMA.
- No Kronecker-index or scalar-component-model specification (Chapter 4).
- No constrained (zero-restricted) VAR / VARX / ECM estimation (`refVAR`, `refVARX`,
  `refECMvar1`), and no `VARchi`-type joint zero test helper.
- No multivariate portmanteau test (`mq`, `MTSdiag`) and no multivariate ARCH test (`MarchTest`).
- No VARX order selection over (p, m); no regression with VAR errors (`REGts`); no VAR missing-value
  estimation (`Vmiss`).
- `sp.bvar` has only the Minnesota prior (no conjugate normal prior as in MTS `BVAR`).
- No theoretical VAR autocovariances (Γ₀ from Φ, Σ).
- No multivariate volatility: EWMA, BEKK, DCC (Tse–Tsui, Engle), GO-GARCH, Cholesky volatility,
  t-copula, common volatility.
- No asymptotic PCA (`apca`), hierarchical factor model (`hfactor`).

## Suggested order

1. `ch02_var.py` (M): VAR, order, forecasts, IRF, FEVD — Becketti templates; settles the df issue.
2. `ch05_unit_roots.py` (M): ADF/PP, Johansen, ECM by LS.
3. `ch06_factor.py` (M): PCA, factor ML, VARX, Mlm, diffusion index.
4. `ch03_varma.py` (S: only the VAR rows are ✅).
5. `ch07_mvol.py` (S: univariate GARCH rows; Stata-only DCC).
6. `ch01_linear_ts.py` (S, optional).
