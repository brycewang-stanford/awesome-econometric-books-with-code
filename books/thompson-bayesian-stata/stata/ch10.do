* Thompson, Bayesian Analysis with Stata, Chapter 10 (ch10.do).
clear all
do bas_setup.do
parity_open ch10

* M1 in closed form: B(a + n) / B(a)
scalar lm1 = lngamma(25+439+151) + lngamma(20+326+171) + lngamma(5+83+73) - lngamma(50+848+395) ///
    - (lngamma(25) + lngamma(20) + lngamma(5) - lngamma(50))
pnum sec10_2_m1exact logm1 lm1

* 10.2 direct simulation (the book's code)
set obs 500000
set seed 546109
gen p1 = rgamma(25,1)
gen p2 = rgamma(20,1)
gen p3 = rgamma( 5,1)
gen sp = p1+p2+p3
replace p1 = p1/sp
replace p2 = p2/sp
replace p3 = p3/sp
gen theta = rnormal(0.7,0.5)
gen logp = 439*log(p1)+326*log(p2)+83*log(p3)
gen OR3 = exp(theta)
gen logp1 = logp + 151*log(p1)+171*log(p2)+73*log(p3)
gen OR2 = 1
gen sq = p1+OR2*p2+OR3*p3
gen logp2 = logp + 151*log(p1/sq)+171*log(OR2*p2/sq)+73*log(OR3*p3/sq)
replace OR2 = exp(theta/2)
replace sq = p1+OR2*p2+OR3*p3
gen logp3 = logp + 151*log(p1/sq)+171*log(OR2*p2/sq)+73*log(OR3*p3/sq)
replace OR2 = OR3
replace sq = p1+OR2*p2+OR3*p3
gen logp4 = logp + 151*log(p1/sq)+171*log(OR2*p2/sq)+73*log(OR3*p3/sq)
forvalues i = 1/4 {
    quietly summarize logp`i'
    local mx = r(max)
    gen double w`i' = exp(logp`i' - `mx')
    quietly summarize w`i'
    file write pfile "sec10_2_ml,logm`i'," %21.0g (`mx' + log(r(mean))) "," %21.0g (r(sd) / sqrt(r(N)) / r(mean)) _n
}

parity_close
