*! pvarsoc.ado -- export the table of varsoc (book-local)
* pvarsoc <id>: LL, LR, p, FPE, AIC, HQIC, SBIC for every lag in r(stats).
program define pvarsoc
    args id
    tempname S
    matrix `S' = r(stats)
    forvalues r = 1/`=rowsof(`S')' {
        local lag = `S'[`r',1]
        pnum `id' LL_`lag' `S'[`r',2]
        if `lag' > 0 pnum `id' LR_`lag' `S'[`r',3] p_`lag' `S'[`r',5]
        pnum `id' FPE_`lag' `S'[`r',6] AIC_`lag' `S'[`r',7] HQIC_`lag' `S'[`r',8] SBIC_`lag' `S'[`r',9]
    }
end
