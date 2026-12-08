*! pxtsum.ado -- export xtsum of one variable
program define pxtsum
    args id v
    quietly xtsum `v'
    foreach s in mean sd min max sd_b min_b max_b sd_w min_w max_w N n Tbar {
        file write pfile "`id',`s'," %21.0g (r(`s')) ",0" _n
    }
end
