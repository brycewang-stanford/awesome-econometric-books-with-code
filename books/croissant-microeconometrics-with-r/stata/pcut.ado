*! pcut.ado -- export the cut points of ologit / oprobit as terms /cut1, /cut2, ...
program define pcut
    args id
    forvalues j = 1/`=e(k_cat)-1' {
        file write pfile "`id',/cut`j'," %21.0g (_b[/cut`j']) "," %21.0g (_se[/cut`j']) _n
    }
end
