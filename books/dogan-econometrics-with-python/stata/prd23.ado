*! prd23.ado -- export an rdrobust fit (Chapter 23 parity helper)
* Rows: tau_cl (se_tau_cl), tau_bc (se_tau_rb), h_l h_r b_l b_r N_h_l N_h_r, _N.
program define prd23
    args id
    file write pfile "`id',tau_cl," %21.0g (e(tau_cl)) "," %21.0g (e(se_tau_cl)) _n
    file write pfile "`id',tau_bc," %21.0g (e(tau_bc)) "," %21.0g (e(se_tau_rb)) _n
    foreach t in h_l h_r b_l b_r N_h_l N_h_r {
        file write pfile "`id',`t'," %21.0g (e(`t')) ",0" _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
