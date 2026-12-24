* Békés and Kézdi, Chapter 24 -- appropriate control groups for panel data (ch24.do).
* After the authors' ch24-football-manager-replace.do and ch24-haiti-earthquake-gdp.do.
* The pseudo-intervention picked at random within a team-season uses the
* draws of bk_sim.py (ch24_pseudo.csv, one per row of the workfile as loaded)
* instead of runiform().
clear all
do bk_setup.do
parity_open ch24

* ---- 24.1 football managers
import delimited using "$bk/sim/ch24_pseudo.csv", clear asdouble
tempfile u
save `u'
use "$bk/football_managers_workfile.dta", clear
generate rowid = _n
merge 1:1 rowid using `u', nogen
generate managchange=0
sort team date
replace managchange= 1 if team==team[_n-1] & season==season[_n-1] & manager_id !=manager_id[_n-1]
egen countmanagchange = sum(managchange), by(team season)
generate temp1 = gameno if managchange==1
egen managch_1_gameno = min(temp1), by(team season)
generate temp2 = temp1
replace temp2 = . if managch_1_gameno == gameno
egen managch_2_gameno = min(temp2), by(team season)
generate temp3 = temp2
replace temp3 = . if managch_2_gameno == gameno
egen managch_3_gameno = min(temp3), by(team season)
generate gamesbefore = gameno-1 if managchange==1
replace gamesbefore = managch_2_gameno - managch_1_gameno if gameno == managch_2_gameno
replace gamesbefore = managch_3_gameno - managch_2_gameno if gameno == managch_3_gameno
generate gamesafter = 38-gameno if managchange==1
replace gamesafter = managch_2_gameno - managch_1_gameno if gameno == managch_1_gameno & managch_2_gameno!=.
replace gamesafter = managch_3_gameno - managch_2_gameno if gameno == managch_2_gameno & managch_3_gameno!=.
generate intervention = managchange
replace intervention = 0 if gamesbefore<12 | gamesafter<12
egen countinterv = sum(intervention), by(team season)
quietly count if managchange==1
local nch = r(N)
quietly count if intervention==1
local nint = r(N)
quietly count if gameno==1 & countmanagchange==0
pnum ex24_1_counts n_change `nch' n_interv `nint' n_ts_nochange r(N)
capture drop temp*
generate temp1 = gameno if intervention==1
egen temp2 = min(temp1), by(team season)
generate t_event = gameno-temp2
replace t_event = t_event+1 if t_event>=0 & t_event<=38
capture drop temp*
egen teamseason = group(season team)
xtset teamseason gameno
tempfile foot
save `foot'

* event study of the treated
keep if countinterv==1 & t_event>=-12 & t_event<=12
collapse points, by(t_event)
egen t_event_6 = cut(t_event), at(-12,-6,1,7,13)
egen points6avg = mean(points), by(t_event_6)
forvalues j = 1/24 {
    local tt = cond(`j'<=12, `j'-13, `j'-12)
    local nm = cond(`tt'<0, "m" + string(-`tt'), "p" + string(`tt'))
    quietly summarize points if t_event==`tt'
    pnum ex24_1_event pts_`nm' r(mean)
}
foreach b in -12 -6 1 7 {
    local nm = cond(`b'<0, "m" + string(-`b'), "p" + string(`b'))
    quietly summarize points6avg if t_event_6==`b'
    pnum ex24_1_event6 avg_`nm' r(mean)
}

* treated and pseudo-treated
use `foot', clear
keep if (countinterv==1 & t_event>=-12 & t_event<=12) | countmanagchange==0
generate points_b_7_12 = L12.points + L11.points + L10.points + L9.points + L8.points + L7.points
generate points_b_1_6 = L6.points + L5.points + L4.points + L3.points + L2.points + L1.points
generate dip = points_b_1_6/6 - points_b_7_12/6
generate points_b_1= L.points
generate pseudo = countmanagchange==0 & dip>=-8/6 & dip<=-1/6 ///
    & points_b_7_12>=5 & points_b_7_12<=8 & points_b_1>=0 & points_b_1<=0
replace pseudo = 0 if gameno>=(38-12)
egen tempcountpseudo = sum(pseudo), by(team season)
generate temprand = u if pseudo==1
egen temprandmin = min(temprand), by(team season)
replace pseudo = 0 if tempcountpseudo>1 & temprand!=temprandmin
egen countpseudo = sum(pseudo), by(team season)
quietly count if pseudo==1
local np = r(N)
quietly count if tempcountpseudo>0 & gameno==1
pnum ex24_2_pseudo n_pseudo `np' n_ts_cand r(N)
foreach v in points_b_7_12 dip points_b_1 {
    pstat ex24_2_pre_i_`v' `v' if intervention==1, stats(min p25 p75 max mean N)
    pstat ex24_2_pre_p_`v' `v' if pseudo==1, stats(min p25 p75 max mean N)
}
capture drop temp*
generate temp1 = gameno if pseudo==1
egen temp2 = min(temp1), by(team season)
generate t_pseudo = gameno-temp2
replace t_pseudo = t_pseudo+1 if t_pseudo>=0 & t_pseudo<=38
capture drop temp*
replace t_event = t_pseudo if t_event==.
keep if (t_event>=-12 & t_event<=12)
generate treated = countinterv==1
preserve
collapse points, by(t_event treated)
egen t6 = cut(t_event), at(-12,-6,1,7,13)
egen p6a = mean(points), by(t6 treated)
forvalues g = 0/1 {
    foreach b in -12 -6 1 7 {
        local nm = cond(`b'<0, "m" + string(-`b'), "p" + string(`b'))
        quietly summarize p6a if t6==`b' & treated==`g'
        pnum ex24_2_event6 avg`g'_`nm' r(mean)
    }
}
restore
egen t6_event = cut(t_event), at(-12 -6 1 7 13)
collapse (mean) treated (mean) points6avg = points, by(teamseason t6_event)
egen t=group(t6_event)
xtset teamseason t
generate Dp6avg = points6avg - L.points6avg
generate before_7_12 = t6_event==-12
generate before_1_6 = t6_event==-6
generate after_1_6 = t6_event==1
generate after_7_12 = t6_event==7
generate treatedXbefore_7_12 = treated*before_7_12
generate treatedXbefore_1_6 = treated*before_1_6
generate treatedXafter_1_6 = treated*after_1_6
generate treatedXafter_7_12 = treated*after_7_12
regress Dp6avg after_1_6 after_7_12 if treated==1, cluster(teamseason)
pex ex24_3_fd_treated
regress Dp6avg after_1_6 after_7_12 if treated==0, cluster(teamseason)
pex ex24_3_fd_control
regress Dp6avg after_1_6 after_7_12 treated treatedXafter_1_6 treatedXafter_7_12, cluster(teamseason)
pex ex24_3_fd_both
xtreg points6avg before_7_12 after_1_6 after_7_12 if treated==1, fe cluster(teamseason)
pex ex24_3_fe_treated
xtreg points6avg before_7_12 after_1_6 after_7_12 if treated==0, fe cluster(teamseason)
pex ex24_3_fe_control
xtreg points6avg before_7_12 after_1_6 after_7_12 treatedXbefore_7_12 treatedXafter_1_6 treatedXafter_7_12, fe cluster(teamseason)
pex ex24_3_fe_both

* ---- 24.2 Haiti earthquake: synthetic control
use "$bk/haiti-earthquake-mod.dta", clear
generate dp=0
replace dp=1 if inlist(country, "Benin","Burkina Faso","Burundi" ,"Bangladesh"  ,"Cambodia","Cameroon" )
replace dp=1 if inlist(country, "Kenya"  	,"Kyrgyz Republic"  ,"Liberia","Madagascar"  ,"Mali","Moldova","Mozambique"  )
replace dp=1 if inlist(country, "Nicaragua" ,"Nepal"  ,"Rwanda","Senegal","Sierra Leone","Sudan","Tanzania","Togo","Uganda"  )
replace dp=1 if country=="Haiti"
keep if dp==1
sort country year
egen ccode = group(countrycode) if country!="Haiti"
replace ccode = ccode+1
replace ccode = 1 if country=="Haiti"
xtset ccode year
quietly summarize gdptb_us if ccode==1
pnum ex24_4_haiti N r(N) mean r(mean) min r(min) max r(max)
tempfile syn
set varabbrev on
* The book's command,
*   synth ..., trunit(1) trperiod(2010) xperiod(2004(1)2009) nested
* stops at an RMSPE of 0.0843 (also with allopt), which is not the minimum: the
* same search started again from the V it returned (customV) goes on to 0.0679.
* So this is not the default run: the search is restarted from its own V until
* the RMSPE falls by less than 1e-6, and the last fit is the reference.
local spec cons exp imp gcf land pop inf gdppc_w ///
  gdptb_us(2005) gdptb_us(2007) gdptb_us(2009), ///
  trunit(1) trperiod(2010) xperiod(2004(1)2009) unitnames(country)
synth gdptb_us `spec' nested
scalar rmspe0 = .
scalar rmspe1 = el(e(RMSPE), 1, 1)
while rmspe0 - rmspe1 > 1e-6 {
    matrix V = e(V_matrix)
    local v
    forvalues k = 1/`=rowsof(V)' {
        local v `v' `=V[`k', `k']'
    }
    synth gdptb_us `spec' nested customV(`v') keep("`syn'") replace
    scalar rmspe0 = rmspe1
    scalar rmspe1 = el(e(RMSPE), 1, 1)
    display as text "restart: RMSPE " as result rmspe1
}
set varabbrev off
matrix W = e(W_weights)
forvalues i = 1/`=rowsof(W)' {
    local c = W[`i', 1]
    pnum ex24_4_synth_w w`=`c'' W[`i',2]
}
matrix R = e(RMSPE)
pnum ex24_4_synth_fit rmspe R[1,1]
* not in the book: the same synth without nested (V from a regression; no search)
set varabbrev on
synth gdptb_us cons exp imp gcf land pop inf gdppc_w ///
  gdptb_us(2005) gdptb_us(2007) gdptb_us(2009), ///
  trunit(1) trperiod(2010) xperiod(2004(1)2009)
set varabbrev off
matrix W = e(W_weights)
forvalues i = 1/`=rowsof(W)' {
    local c = W[`i', 1]
    pnum ex24_5_synth_reg_w w`=`c'' W[`i',2]
}
matrix R = e(RMSPE)
pnum ex24_5_synth_reg_fit rmspe R[1,1]
* not in the book: equal predictor weights V (customV)
set varabbrev on
synth gdptb_us cons exp imp gcf land pop inf gdppc_w ///
  gdptb_us(2005) gdptb_us(2007) gdptb_us(2009), ///
  trunit(1) trperiod(2010) xperiod(2004(1)2009) customV(1 1 1 1 1 1 1 1 1 1 1)
set varabbrev off
matrix W = e(W_weights)
forvalues i = 1/`=rowsof(W)' {
    local c = W[`i', 1]
    pnum ex24_6_synth_cv_w w`=`c'' W[`i',2]
}
matrix R = e(RMSPE)
pnum ex24_6_synth_cv_fit rmspe R[1,1]
use "`syn'", clear
keep if _time<.
generate lndiffY = ln(_Y_treated) - ln(_Y_synthetic)
forvalues y = 2004/2015 {
    quietly summarize _Y_synthetic if _time==`y'
    pnum ex24_4_synth_y y`y' r(mean)
    quietly summarize lndiffY if _time==`y'
    pnum ex24_4_synth_gap g`y' r(mean)
}

parity_close
