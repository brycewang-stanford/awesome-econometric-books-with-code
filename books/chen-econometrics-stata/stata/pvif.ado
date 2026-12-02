*! pvif.ado -- export estat vif (book-local parity helper)
* pvif <id>: run after estat vif; terms vif_<variable> (estat vif sorts by VIF).
program define pvif
    args id
    local j = 1
    while "`r(name_`j')'" != "" {
        file write pfile "`id',vif_`r(name_`j')'," %21.0g (r(vif_`j')) ",0" _n
        local ++j
    }
end
