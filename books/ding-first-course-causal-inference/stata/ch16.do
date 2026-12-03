* Ding, Chapter 16 -- Stata reference run on the draws of ch16_overlap_bias.py.
clear all
do dn_setup.do
parity_open ch16
set obs 1000000
mata: D = dn_draws("ch16_m", 5, 1000000)'
getmata (u1 u2 ex ey ez) = D, double
generate double x = u1 + u2 + ex
generate double y = u2 + ey
generate double z = u1 + ez
generate double zb = z >= 0
regress y z
pex sec16_3_m_cont
regress y z x
pex sec16_3_m_cont_x
regress y zb
pex sec16_3_m_bin
regress y zb x
pex sec16_3_m_bin_x

clear
set obs 1000000
mata: D = dn_draws("ch16_z", 4, 1000000)'
getmata (x u ez ey) = D, double
generate double y = u + ey
foreach k in 1 2 10 {
    capture drop z
    generate double z = `k' * x + u + ez
    regress y z
    pex sec16_3_z`k'
    regress y z x
    pex sec16_3_z`k'_x
}
parity_close
