* Murnane and Willett, Methods Matter, Chapter 11 (UCLA's page: original/stata/ch11.txt).
clear all
do mw_setup.do
parity_open ch11

use "$dd/ch11_colombia_voucher.dta", clear
psumm ex11_1_sum finish8th use_fin_aid won_lottry base_age male
psumm ex11_1_sum0 finish8th use_fin_aid base_age male if won_lottry == 0
psumm ex11_1_sum1 finish8th use_fin_aid base_age male if won_lottry == 1
foreach y in finish8th use_fin_aid base_age male {
    regress `y' won_lottry
    pex ex11_2_`y'
}
regress finish8th use_fin_aid base_age male
pex ex11_3
* the page's -ivreg- (Stata 10) is -ivregress 2sls, small-
regress use_fin_aid base_age male won_lottry
pex ex11_4_first
ivregress 2sls finish8th base_age male (use_fin_aid = won_lottry), small
pex ex11_4

parity_close
