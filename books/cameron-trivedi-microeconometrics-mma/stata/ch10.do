* Cameron and Trivedi, Chapter 10.2.4 -- Newton-Raphson iterations for the
* Poisson-type objective Q(b) = ybar*exp(b) - exp(b)^2/2 (mma10p1gradient.do).
clear all
do mma_setup.do
parity_open ch10
local ymean 2
local b 0
forvalues j = 1/6 {
    local g = (`ymean' - exp(`b'))*exp(`b')
    local Q = `ymean'*exp(`b') - 0.5*exp(`b')^2
    pnum sec10_2_iter`j' b `b' g `g' Q `Q'
    local b = `b' + exp(-2*`b')*`g'
}
parity_close
