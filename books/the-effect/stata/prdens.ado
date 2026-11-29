*! prdens.ado -- export an rddensity test (book-local parity helper)
* Rows: f_ql (se_ql), f_qr (se_qr), T_q, pv_q, h_l h_r N_h_l N_h_r.
program define prdens
    args id
    file write pfile "`id',f_l," %21.0g (e(f_ql)) "," %21.0g (e(se_ql)) _n
    file write pfile "`id',f_r," %21.0g (e(f_qr)) "," %21.0g (e(se_qr)) _n
    foreach t in T_q pv_q h_l h_r N_h_l N_h_r {
        file write pfile "`id',`t'," %21.0g (e(`t')) ",0" _n
    }
end
