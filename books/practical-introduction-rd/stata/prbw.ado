*! prbw.ado -- export rdbwselect bandwidths (book-local parity helper)
* prbw <id> <selector> [<selector> ...]: h_l h_r b_l b_r of each selector,
* the symmetric selectors repeated on both sides.
program define prbw
    gettoken id 0 : 0
    foreach s of local 0 {
        foreach k in h b {
            foreach side in l r {
                capture confirm scalar e(`k'_`s'_`side')
                local v = cond(_rc, e(`k'_`s'), e(`k'_`s'_`side'))
                file write pfile "`id',`k'_`side'_`s'," %21.0g (`v') ",0" _n
            }
        }
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
