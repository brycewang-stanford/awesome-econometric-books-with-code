* Murnane and Willett, Methods Matter, Chapter 4 (UCLA's page: original/stata/ch04.txt).
clear all
do mw_setup.do
parity_open ch04

use "$dd/ch4_nyvoucher.dta", clear
psumm ex4_1_sum voucher pre_ach post_ach
ttest post_ach, by(voucher)
pttest ex4_2_ttest
regress post_ach voucher
pex ex4_3
regress post_ach voucher pre_ach
pex ex4_4

parity_close
