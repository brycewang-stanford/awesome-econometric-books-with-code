* Bauwens, Lubrano and Richard (1999), Chapter 8 (ch08.do): the data.
* Reference for ch08_data.py.
clear all
do bld_setup.do
parity_open ch08

* 8.5.1 French consumption
import delimited using "$csv/france_consumption.csv", clear asdouble
generate double logc = ln(c)
generate double logy = ln(rd) - ln(pc)
foreach v in logc logy {
    quietly summarize `v' if !missing(rd)
    pnum ex8_1 mean_`v' r(mean) sd_`v' r(sd) min_`v' r(min) max_`v' r(max)
}
quietly count if !missing(rd)
pnum ex8_1 n r(N)

* 8.5.2 US GNP and IPI: Delta_4 of 100 log, monthly IPI averaged by quarter
import delimited using "$csv/usaipi.csv", clear asdouble
generate q = qofd(dofm(monthly(month, "YM")))
collapse (mean) ipi, by(q)
tempfile ipq
save `ipq'
import delimited using "$csv/usargdp.csv", clear asdouble
generate q = quarterly(quarter, "YQ")
merge 1:1 q using `ipq', nogenerate
tsset q
generate double lgdp = ln(gdp)
generate double lipi = ln(ipi)
generate double gnp4 = 100 * S4.lgdp
generate double ipi4 = 100 * S4.lipi
generate double gnp4next = F.gnp4
keep if !missing(gnp4)
generate row = _n
tempfile us
save `us'
import delimited using "$csv/fig5c8.csv", clear asdouble
generate row = _n
merge 1:1 row using `us', nogenerate
generate double a_same = abs(gnp4 - d4_gnp)
generate double a_shift = abs(gnp4next - d4_gnp)
generate double a_ipi = abs(ipi4 - d4_ipi)
foreach v in same shift ipi {
    quietly summarize a_`v'
    local m_`v' = r(max)
}
pnum ex8_2 gnp_same `m_same' gnp_shift `m_shift' ipi `m_ipi'

parity_close
