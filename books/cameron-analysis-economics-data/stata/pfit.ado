*! pfit.ado -- export e(r2), e(r2_a), e(rmse) [and e(F)] after regress
* pfit <id> [noF]
program define pfit
    args id nof
    file write pfile "`id',r2," %21.0g (e(r2)) ",0" _n
    file write pfile "`id',r2_a," %21.0g (e(r2_a)) ",0" _n
    file write pfile "`id',rmse," %21.0g (e(rmse)) ",0" _n
    if "`nof'" == "" file write pfile "`id',F," %21.0g (e(F)) ",0" _n
end
