*! pxtsum.ado -- export xtsum for each variable: mean, sd, min, max (overall),
* sd_b, min_b, max_b (between) and sd_w, min_w, max_w (within), as terms
* <stat>_<var>.
program define pxtsum
    gettoken id 0 : 0
    foreach v of varlist `0' {
        quietly xtsum `v'
        foreach s in mean sd min max sd_b min_b max_b sd_w min_w max_w {
            file write pfile "`id',`s'_`v'," %21.0g (r(`s')) ",0" _n
        }
    }
end
