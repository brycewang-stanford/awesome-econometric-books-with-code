* Stock and Watson 4e, Chapter 3 -- the gender gap box (ch3_4e_gender_gap_box.do).
clear all
do sw_setup.do
parity_open ch03

use "$sw/cps_ch3.dta", clear
gen female = (a_sex == 2)
foreach y in 1996 2008 2015 {
    ttest ahe15 if year == `y', by(female) unequal unpaired
    pnum sec3_1_y`y' m_male r(mu_1) m_female r(mu_2) sd_male r(sd_1) sd_female r(sd_2) ///
        n_male r(N_1) n_female r(N_2) se r(se) t r(t) df r(df_t) p r(p)
}

parity_close
