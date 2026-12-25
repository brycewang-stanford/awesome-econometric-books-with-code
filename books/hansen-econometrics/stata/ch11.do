* Hansen, Econometrics, Chapter 11: multivariate regression -- Stata
* reference run of chapter11.do (principal components and factor analysis of
* the Kenyan test scores). Columns of loadings are signed so that their sum
* is positive (the sign of a factor is arbitrary).
clear all
do hansen_setup.do
parity_open ch11
use "$h/DDK2011", clear
global v wordscore sentscore letterscore spellscore additions_score substractions_score multiplications_score

capture program drop pload
program define pload
    * pload <id> <matrix> <ncol>: signed loadings, one scalar per entry
    args id M k
    forvalues j = 1/`k' {
        local s = 0
        forvalues i = 1/`=rowsof(`M')' {
            local s = `s' + `M'[`i', `j']
        }
        local sign = cond(`s' < 0, -1, 1)
        local names : rownames `M'
        forvalues i = 1/`=rowsof(`M')' {
            local nm : word `i' of `names'
            file write pfile "`id'_c`j'_`nm',_scalar," %21.0g (`sign'*`M'[`i', `j']) "," _n
        }
    }
end

pca $v
matrix Ev = e(Ev)
forvalues j = 1/7 {
    psc sec11_13_eigen`j' Ev[1, `j']
}
matrix L = e(L)
pload sec11_13_pc L 2

* tighter than the default stopping rule, which leaves the small loading of
* letterscore at -0.034991 instead of -0.034981
factor $v, ml factors(2) ltolerance(1e-14) tolerance(1e-12)
matrix L = e(L)
pload sec11_15_ml L 2
matrix Psi = e(Psi)
local names : colnames Psi
forvalues j = 1/7 {
    local nm : word `j' of `names'
    psc sec11_15_ml_uniq_`nm' Psi[1, `j']
}

factor $v, pcf factors(2)
matrix L = e(L)
pload sec11_15_pcf L 2

parity_close
