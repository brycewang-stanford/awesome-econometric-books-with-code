* McNulty, Handbook of Regression Modeling in People Analytics, Chapter 2 (ch02.do).
clear all
do hrpa_setup.do
parity_open ch02

import delimited using "$csv/salespeople.csv", clear asdouble
drop if missing(promoted, sales, customer_rate, performance)

foreach v in promoted sales customer_rate performance {
    quietly summarize `v'
    local m_`v' = r(mean)
    local s_`v' = r(sd)
    local lo_`v' = r(min)
    local hi_`v' = r(max)
}
pnum ex2_2 mean_promoted `m_promoted' sd_promoted `s_promoted' min_promoted `lo_promoted' max_promoted `hi_promoted' ///
    mean_sales `m_sales' sd_sales `s_sales' min_sales `lo_sales' max_sales `hi_sales' ///
    mean_customer_rate `m_customer_rate' sd_customer_rate `s_customer_rate' min_customer_rate `lo_customer_rate' max_customer_rate `hi_customer_rate' ///
    mean_performance `m_performance' sd_performance `s_performance' min_performance `lo_performance' max_performance `hi_performance'

summarize sales if sales < 500
psc ex2_1 r(mean)

parity_close
