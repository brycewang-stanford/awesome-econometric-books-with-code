*! pms.ado -- export an mswitch fit (book-local parity helper)
* pms <id> <name1> ... <namem>: the m switching coefficients of each state,
* named <name>_s<r> in e(b)'s order, with the states ranked by their
* standard deviation (smallest first, as ntsfit.ms_fit ranks StatsPAI's);
* then sd_s<r> (delta-method SEs), the transition probabilities p<i><j>
* (j < number of states, from estat transition) and ll. Needs varswitch.
program define pms
    gettoken id 0 : 0
    local names `0'
    local m : word count `names'
    local K = e(k_states)
    if "`K'" == "" | "`K'" == "." local K = e(states)
    tempname b V P S ord
    matrix `b' = e(b)
    matrix `V' = e(V)
    local ll = e(ll)
    local N = e(N)
    mata: st_matrix("`ord'", order(st_matrix("`b'")[|1, `K'*`m'+1 \ 1, `K'*`m'+`K'|]', 1)')
    forvalues r = 1/`K' {
        local s = `ord'[1,`r']
        forvalues j = 1/`m' {
            local c = (`s'-1)*`m' + `j'
            local nm : word `j' of `names'
            file write pfile "`id',`nm'_s`r'," %21.0g (`b'[1,`c']) "," %21.0g (sqrt(`V'[`c',`c'])) _n
        }
    }
    forvalues r = 1/`K' {
        local s = `ord'[1,`r']
        local c = `K'*`m' + `s'
        file write pfile "`id',sd_s`r'," %21.0g (exp(`b'[1,`c'])) "," %21.0g (exp(`b'[1,`c'])*sqrt(`V'[`c',`c'])) _n
    }
    quietly estat transition
    matrix `P' = r(prob)
    matrix `S' = r(se)
    forvalues r1 = 1/`K' {
        forvalues r2 = 1/`=`K'-1' {
            local c = (`ord'[1,`r1']-1)*`K' + `ord'[1,`r2']
            * a standard error Stata does not report is left empty
            if missing(`S'[1,`c']) file write pfile "`id',p`r1'`r2'," %21.0g (`P'[1,`c']) "," _n
            else file write pfile "`id',p`r1'`r2'," %21.0g (`P'[1,`c']) "," %21.0g (`S'[1,`c']) _n
        }
    }
    file write pfile "`id',ll," %21.0g (`ll') ",0" _n
    file write pfile "`id',_N," %21.0g (`N') "," _n
end
