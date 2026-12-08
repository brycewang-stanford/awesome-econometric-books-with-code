* Tsay and Chen, Nonlinear Time Series Analysis, Chapter 1 (ch01.do).
clear all
do nts_setup.do
parity_open ch01

capture program drop pkeenan
program define pkeenan
    * pkeenan <id> <var> <m>: TSA's Keenan.test (AR without a constant)
    args id v m
    quietly regress `v' L(1/`m').`v', noconstant
    tempvar f f2
    quietly predict double `f' if e(sample), xb
    quietly gen double `f2' = `f'^2
    quietly regress `v' L(1/`m').`v' `f2', noconstant
    quietly test `f2'
    local df2 = e(df_r)
    local F = r(F) * (`df2' - 1) / `df2'
    pnum `id' F `F' p Ftail(1,`df2'-1,`F') N e(N)
end

capture program drop ptsay
program define ptsay
    * ptsay <id> <var> <m>: TSA's Tsay.test (partial F of the cross products)
    args id v m
    local prods
    forvalues i = 1/`m' {
        forvalues j = `i'/`m' {
            tempvar c`i'`j'
            quietly gen double `c`i'`j'' = L`i'.`v' * L`j'.`v'
            local prods `prods' `c`i'`j''
        }
    }
    quietly regress `v' L(1/`m').`v' `prods'
    quietly test `prods'
    pnum `id' F r(F) p r(p) N e(N)
end

ldcsv unrate
pkeenan ex1_4_keenan_unrate unrate 5
ptsay ex1_5_tsay_unrate unrate 5

* Engle's ARCH test, m = 10, on the SPY returns
ldcsv spy
quietly summarize spy
gen double a2 = (spy - r(mean))^2
regress a2 L(1/10).a2
pnum ex1_3_archlm F e(F) N e(N)

parity_close
