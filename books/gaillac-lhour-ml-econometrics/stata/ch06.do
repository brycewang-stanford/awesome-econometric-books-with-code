* Gaillac and L'Hour, Chapter 6 -- IV with many instruments and controls:
* Card (1995), Angrist and Krueger (1991), Berry, Levinsohn and Pakes (1995).
* The designs are written by ch06_iv.py. hdm's tsls and ivmodel's k-class
* standard errors divide by n - k: option small. ivlasso (pdslasso) with
* heteroskedastic loadings is hdm's rlassoIV(select.X, select.Z) with lassopack's
* rlasso; post(plasso) posts the CHS post-lasso-orthogonalised estimate.
clear
do gl_setup.do
parity_open ch06

* --- Card
import delimited using "$gl/sim/ch06_card.csv", clear asdouble
global cont kww fatheduc motheduc exper expersq smsa66 reg664 reg665 reg666 reg667 ///
    reg668 reg669 black smsa south momdad14 sinmom14 step14 reg661
regress lwage educ $cont
pone ex6_1_ols educ
foreach k in 3 66 {
    ivregress 2sls lwage $cont (educ = z1-z`k'), small
    pone ex6_1_2sls`k' educ
    ivregress liml lwage $cont (educ = z1-z`k'), small
    pone ex6_1_liml`k' educ
    ivreg2 lwage $cont (educ = z1-z`k'), fuller(1) small
    pone ex6_1_fuller`k' educ
}
ivlasso lwage ($cont) (educ = z1-z66), robust post(plasso)
pest ex6_1_rlassoiv educ

* --- Angrist and Krueger
import delimited using "$gl/sim/ch06_ak.csv", clear asdouble
ivregress 2sls lwklywge (educ = i.qob), small
pone ex6_2_2sls3 educ
ivregress 2sls lwklywge (educ = i.qob i.yob i.pob i.qob#i.pob i.qob#i.yob), small
pone ex6_2_2sls_all educ

* --- BLP
import delimited using "$gl/sim/ch06_blp.csv", clear asdouble
global base mpd air space hpwt
global aug mpd air space hpwt mpd_air mpd_space mpd_hpwt air_space air_hpwt space_hpwt ///
    mpd_air_space mpd_air_hpwt mpd_space_hpwt air_space_hpwt
capture program drop inel
program define inel
    args b
    quietly count if `b'*price*(1 - share) >= -1
    c_local n = r(N)
end
foreach tag in baseline augmented {
    if "`tag'" == "baseline" {
        local ctrl $base
        local zz z1-z10
        local xs $base
    }
    else {
        local ctrl $aug trend
        local zz a1-a48
        local xs $aug
    }
    regress s price `ctrl'
    pone ex6_3_ols_`tag' price
    inel _b[price]
    local n1 `n'
    ivregress 2sls s `ctrl' (price = `zz'), small
    pone ex6_3_2sls_`tag' price
    inel _b[price]
    local n2 `n'
    ivlasso s (`xs') (price = `zz'), robust post(plasso)
    pest ex6_3_rlassoiv_`tag' price
    inel _b[price]
    pnum ex6_3_inelastic_`tag' ols `n1' tsls `n2' rlassoiv `n'
}

parity_close
