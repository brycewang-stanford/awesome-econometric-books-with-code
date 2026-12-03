* Hansen, Probability and Statistics for Economists, Chapter 12 (ch12.do):
* the Student t likelihood of Figures 12.4 and 12.6.
clear all
do hps_setup.do
parity_open ch12

cpsload
keep if hisp == 1 & female == 1 & experience <= 15 & experience >= 10
quietly summarize lwage
gen double y = lwage - r(mean)

* method-of-moments starting values
gen double y4 = y^4
quietly summarize y4
local mu4 = r(mean)
quietly summarize y
local v = r(Var)
pnum ex12_4_mom v2 `mu4'*`v'/(2*`mu4'-3*`v'^2) r (4*`mu4'-6*`v'^2)/(`mu4'-3*`v'^2)

* grid search and three Newton steps (the program's like, grad, hess)
mata:
y = st_data(., "y")
n = rows(y)
real scalar like(real rowvector b) {
    external real colvector y
    external real scalar n
    r = b[1]; v = b[2]
    return((n/2)*ln(pi()*v*r) - n*lngamma((1+r)/2) + n*lngamma(r/2) + ((1+r)/2)*sum(ln(1 :+ (y:^2)/(v*r))))
}
real colvector grad(real rowvector b) {
    external real colvector y
    external real scalar n
    r = b[1]; v = b[2]
    y2 = y:^2
    gv = n/(2*v) - ((r+1)/(2*r*(v^2)))*sum(y2:/(1 :+ y2/(r*v)))
    gr = (n/2)*(1/r - digamma((r+1)/2) + digamma(r/2)) + (1/2)*sum(ln(1 :+ y2/(r*v))) - ((r+1)/(2*v*(r^2)))*sum(y2:/(1 :+ y2/(r*v)))
    return((gr \ gv))
}
real matrix hess(real rowvector b) {
    external real colvector y
    external real scalar n
    r = b[1]; v = b[2]
    y2 = y:^2
    H = J(2, 2, 0)
    X2 = sum(y2:/(1 :+ y2/(r*v)))
    X4 = sum((y2:/(1 :+ y2/(r*v))):^2)
    H[1,1] = -X4*(1+1/r)/(r*(r*v)^2)/2 + X2/v/(r^3) - n/2/(r^2) - n*trigamma((r+1)/2)/4 + n*trigamma(r/2)/4
    H[2,1] = X2/2/((r*v)^2) - X4*(1/(r^2)+1/(r^3))/2/(v^3)
    H[1,2] = H[2,1]
    H[2,2] = -n/(2*v*v) + X2*(1+1/r)/(v^3) - X4*(1/r+1/(r^2))/(v^4)/2
    return(H)
}
real rowvector newt(real rowvector b) {
    return(b - (lusolve(hess(b), grad(b)))')
}
rs = 2.2 :+ 0.2*(0::89)
vs = 0.1 :+ 0.001*(0::400)
best = .
for (i = 1; i <= rows(rs); i++) {
    for (j = 1; j <= rows(vs); j++) {
        f = like((rs[i], vs[j]))
        if (f < best) {
            best = f
            x0 = (rs[i], vs[j])
        }
    }
}
st_matrix("G", (x0, best))
x3 = newt(newt(newt(x0)))
st_matrix("N3", (x3, like(x3)))
end
pnum ex12_4_grid r0 G[1,1] v0 G[1,2] like0 G[1,3]
pnum ex12_4_newton r N3[1,1] v N3[1,2] like N3[1,3]

* maximum likelihood
mlexp (lngamma(({r}+1)/2) - lngamma({r}/2) - 0.5*ln(_pi*{v}*{r}) ///
       - (({r}+1)/2)*ln(1 + y^2/({v}*{r}))), from(r `=G[1,1]' v `=G[1,2]')
pgmm ex12_4_mle

* GMM in the scores
gmm (-1/(2*{r}) + 0.5*digamma(({r}+1)/2) - 0.5*digamma({r}/2) - 0.5*ln(1 + y^2/({v}*{r})) ///
     + (({r}+1)/2)*(y^2/({v}*{r}^2))/(1 + y^2/({v}*{r})))                                  ///
    (-1/(2*{v}) + (({r}+1)/2)*(y^2/({v}^2*{r}))/(1 + y^2/({v}*{r}))),                      ///
    onestep winitial(identity) vce(robust) from(r `=N3[1,1]' v `=N3[1,2]') conv_vtol(1e-14) conv_ptol(1e-14)
pgmm ex12_4_gmm

parity_close
