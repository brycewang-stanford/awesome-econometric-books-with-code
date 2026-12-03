* Békés and Kézdi, Chapter 23 -- methods for panel data (ch23.do).
* After the authors' ch23-immunization-life.do and ch23-asia-ip-imports.do.
* The sums of lag coefficients tested with test are exported with lincom.
clear all
do bk_setup.do
parity_open ch23

* ---- 23.1 immunization
use "$bk/worldbank-immunization-panel.dta", clear
xtset c year
egen temp1=count(imm), by(c)
egen temp2=count(gdppc), by(c)
drop if temp1<20
drop if temp2<20
generate lnpop=ln(pop)
generate d_surv = d.surv
generate d_imm = d.imm
generate d_lngdppc=d.lngdppc
generate d_lnpop = d.lnpop
pstat ex23_1_d_surv d_surv, stats(N mean sd min p1 p5 p25 p50 p75 p95 p99 max)
pstat ex23_1_d_imm d_imm, stats(N mean sd min p1 p5 p25 p50 p75 p95 p99 max)
foreach v in surv imm pop lngdppc {
    quietly summarize `v'
    pnum ex23_1_summ N_`v' r(N) mean_`v' r(mean) sd_`v' r(sd) min_`v' r(min) max_`v' r(max)
}
egen avgpop=mean(pop), by(c)
xtreg surv imm i.year [w=avgpop] , fe cluster(c)
pex ex23_1_fe1
xtreg surv imm lngdppc lnpop i.year [w=avgpop], fe cluster(c)
pex ex23_1_fe2
xtreg surv imm lngdppc lnpop i.year , fe cluster(c)
pex ex23_1_fe3
xtreg surv imm lngdppc lnpop i.year [w=avgpop], fe
pex ex23_1_fe5
regress d_surv d_imm [w=pop], cluster(c)
pex ex23_1_fd
regress d_surv L(0/5).d_imm [w=pop], cluster(c)
pex ex23_1_fd_lags
generate d2_imm=d.d_imm
regress d_surv L5.d_imm L(0/4).d2_imm [w=pop], cluster(c)
pex ex23_1_fd_cum
regress d_surv L5.d_imm L(0/4).d2_imm F(1/3).d_imm [w=pop], cluster(c)
pex ex23_1_fd_leads
regress d_surv L5.d_imm L(0/4).d2_imm i.year [w=pop], cluster(c)
pex ex23_1_fd_year
regress d_surv L5.d_imm L(0/4).d2_imm L(0/5).d_lngdppc L(0/5).d_lnpop i.year [w=pop], cluster(c)
pex ex23_1_fd_ctrl
lincom d_lngdppc + L.d_lngdppc + L2.d_lngdppc + L3.d_lngdppc + L4.d_lngdppc + L5.d_lngdppc
plc ex23_1_sum_gdp
lincom d_lnpop + L.d_lnpop + L2.d_lnpop + L3.d_lnpop + L4.d_lnpop + L5.d_lnpop
plc ex23_1_sum_pop
regress d_surv L5.d_imm L(0/4).d2_imm i.year if d_lngdppc!=. [w=pop], cluster(c)
pex ex23_1_fd_year_s
areg d_surv L5.d_imm L(0/4).d2_imm L(0/5).d_lngdppc L(0/5).d_lnpop i.year [w=pop], cluster(c) absorb(c)
pex ex23_1_fd_fe

* ---- 23.2 Asian industrial production and US imports
use "$bk/asia-industry_tidy.dta", clear
keep if year>=1998
drop if year==1998 & month==1
drop if year==2018 & month>4
generate temp= ind_prod_const_sa if countrycode =="USA"
bys time: egen usa_ip_sa=max(temp)
drop temp
generate temp= ind_prod_const_sa if countrycode =="CHN"
bys time: egen chn_ip_sa=max(temp)
drop temp
generate ln_ip=ln( ind_prod_const_sa )
generate ln_usa_imports=ln(usa_imp_sa )
keep if ln_ip!=.
keep if inlist(countrycode, "MYS", "PHL", "SGP", "THA")
encode country , gen(cc)
sort cc time
xtset cc time
generate dln_ip = d.ln_ip
generate dln_usa_imports = d.ln_usa_imports
foreach v in dln_ip dln_usa_imports {
    quietly summarize `v' if countrycode=="THA"
    pnum ex23_2_tha N_`v' r(N) mean_`v' r(mean) sd_`v' r(sd) min_`v' r(min) max_`v' r(max)
}
regress dln_ip l(0/4)dln_usa_imports l(1/2)dln_ip if countrycode=="THA"
pex ex23_2_tha_dl
regress dln_ip l(4/4)dln_usa_imports l(0/3)d.dln_usa_imports l(1/1)dln_ip if countrycode=="THA"
pex ex23_2_tha_cum
newey dln_ip l(4/4)dln_usa_imports l(0/3)d.dln_usa_imports l(1/1)dln_ip if countrycode=="THA", lag(4)
pex ex23_2_tha_newey
foreach c in MYS PHL SGP {
    regress dln_ip l(4/4)dln_usa_imports l(0/3)d.dln_usa_imports l(1/1)dln_ip if countrycode=="`c'"
    local lc = lower("`c'")
    pex ex23_2_`lc'
}
generate Malaysia = cc==1
generate Philippines = cc==2
generate Singapore = cc==3
regress d.ln_ip l(4/4)dln_usa_imports l(0/3)d.dln_usa_imports l(1/1)dln_ip Malaysia Philippines Singapore
pex ex23_2_pooled

parity_close
