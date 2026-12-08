*! psd.ado -- export a mixlogit fit: fixed coefficients and means, then |SD|
* psd <id> <var> ...: term <var> for a fixed coefficient, mean_<var> and
* sd_<var> for a random one (sp.mixlogit's names); N = number of rows.
* The sign of an SD is not identified; it is written positive.
program define psd
    gettoken id 0 : 0
    local rand
    foreach v of local 0 {
        capture local s = _b[SD:`v']
        if _rc == 0 local rand `rand' `v'
    }
    foreach v of local 0 {
        local isr : list v in rand
        local nm = cond(`isr', "mean_`v'", "`v'")
        file write pfile "`id',`nm'," %21.0g (_b[Mean:`v']) "," %21.0g (_se[Mean:`v']) _n
    }
    foreach v of local rand {
        file write pfile "`id',sd_`v'," %21.0g (abs(_b[SD:`v'])) "," %21.0g (_se[SD:`v']) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
