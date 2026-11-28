*! prri.ado -- export an rdrandinf test (book-local parity helper)
* <id>: the deterministic numbers (observed statistic, large-sample p-value,
* window counts); <id>_rp: the randomization p-value (a Monte Carlo number).
program define prri
    args id
    file write pfile "`id',obs_stat," %21.0g (r(obs_stat)) ",0" _n
    file write pfile "`id',asy_pval," %21.0g (r(asy_pval)) ",0" _n
    file write pfile "`id',N_left," %21.0g (r(N_left)) ",0" _n
    file write pfile "`id',N_right," %21.0g (r(N_right)) ",0" _n
    file write pfile "`id'_rp,_scalar," %21.0g (r(randpval)) "," _n
end
