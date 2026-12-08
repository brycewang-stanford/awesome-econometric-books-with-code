*! ptt.ado -- export the last ttest: t, df, p, p_l, p_u, estimate (mean or difference), se
program define ptt
    args id
    local est = cond(missing(r(mu_2)), r(mu_1), r(mu_1) - r(mu_2))
    file write pfile "`id',t," %21.0g (r(t)) ",0" _n
    file write pfile "`id',p," %21.0g (r(p)) ",0" _n
    file write pfile "`id',p_l," %21.0g (r(p_l)) ",0" _n
    file write pfile "`id',p_u," %21.0g (r(p_u)) ",0" _n
    file write pfile "`id',est," %21.0g (`est') ",0" _n
    file write pfile "`id',se," %21.0g (r(se)) ",0" _n
    file write pfile "`id',df," %21.0g (r(df_t)) ",0" _n
end
