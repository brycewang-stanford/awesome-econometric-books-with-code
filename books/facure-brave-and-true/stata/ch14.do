* Facure, Chapter 14 -- Panel Data and Fixed Effects (ch14.do).
clear all
do fb_setup.do
parity_open ch14

fbcsv wage_panel.csv
regress lwage i.year
pex ex14_1
foreach v in lwage married expersq union hours {
    egen double m_`v' = mean(`v'), by(nr)
    gen double d_`v' = `v' - m_`v'
}
regress d_lwage d_married d_expersq d_union d_hours
pex ex14_2
xtset nr year
xtreg lwage expersq union married hours, fe vce(cluster nr)
pex ex14_3
regress lwage expersq union married hours black hisp educ
pex ex14_4
reghdfe lwage expersq union married hours, absorb(nr year) vce(cluster nr year)
pex ex14_7

clear
input mkt_costs purchase str2 city
5 12 C0
4 9 C0
3.5 7.5 C0
3 7 C0
10 9 C2
9.5 7 C2
9 6.5 C2
8 5 C2
4 15 C1
3 14.5 C1
2 14 C1
1 13 C1
8 11 C3
7 9.5 C3
6 8 C3
4 5 C3
end
encode city, gen(cityf)
regress purchase mkt_costs
pex ex14_5
* StatsPAI lists the factor terms of a formula first
regress purchase i.cityf mkt_costs
pex ex14_6

parity_close
