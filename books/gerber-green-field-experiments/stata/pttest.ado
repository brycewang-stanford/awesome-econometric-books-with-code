*! pttest.ado -- export r() of ttest in the order of ggfit.ttest_fit
program define pttest
    args id
    file write pfile "`id',diff," %21.0g (r(mu_1)-r(mu_2)) ",0" _n
    file write pfile "`id',t," %21.0g (r(t)) ",0" _n
    file write pfile "`id',df," %21.0g (r(df_t)) ",0" _n
    file write pfile "`id',p_less," %21.0g (r(p_l)) ",0" _n
    file write pfile "`id',p_two," %21.0g (r(p)) ",0" _n
    file write pfile "`id',p_greater," %21.0g (r(p_u)) ",0" _n
end
