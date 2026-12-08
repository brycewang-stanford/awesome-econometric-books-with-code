* Thompson, Bayesian Analysis with Stata, Chapter 12 (ch12.do).
clear all
do bas_setup.do
parity_open ch12

use "$bas/diabetes.dta", clear
foreach v of varlist AGE-S6 {
    egen double t = std(`v')
    drop `v'
    rename t `v'
}
regress Y AGE SEX BMI BP S1 S2 S3 S4 S5 S6
pex sec12_4_ols

* 12.4 the book's Bayesian lasso sampler (chapter12.do, lines 24-116, unchanged)
mata:
mata clear
mata set matastrict off
real matrix RIGAUSS(
   real scalar R,
   real scalar C,
   real scalar mu,
   real scalar lambda)
{
    N = rnormal(R,C,0,1)
    Y = N:*N
    X = mu:+0.5:*mu:*(mu:*Y-sqrt(4:*mu:*lambda:*Y:+mu:*mu:*Y:*Y)):/lambda
    U = runiform(R,C):< mu:/(mu:+X)
    V = U:*X :+ (1:-U):*(mu:*mu:/X)
    return(V)
}
void BLASSO(
   string scalar Yname,string scalar Xname,real scalar mmu,real scalar tmu,
   real scalar aphi,real scalar bphi,real scalar aomega,real scalar bomega,
   real scalar burnin,real scalar updates,real scalar thin,
   string scalar filename)
{
   Y = st_data(.,Yname)
   X = st_data(.,Xname)
   N = rows(Y)
   P = cols(X)
/*-----------------------
  Initial Values
-----------------------*/
   SSx = colsum(X:*X)   
   mu = sum(Y)/N
   phi = 1/(Y'*Y/N-mu*mu)
   B = J(P,1,0)
   T = J(P,1,1)
   omega = 1
   FIT = J(N,1,mu) 
/*-----------------------
  iterations
-----------------------*/
   fh = fopen(filename,"w")
   param = "mu,phi,omega"
   param = param + invtokens(",b":+strofreal(range(1,P,1)'))
   param = param + invtokens(",t":+strofreal(range(1,P,1)'))
   fput(fh,param)      
   for (iter=1;iter<=(burnin+updates);iter++) {
   /*-----------------------
    update B
   -----------------------*/
      for (j=1;j<=P;j++) {
         v = B[j]
         prc = T[j] + SSx[j]
         m = X[,j]'*(Y-FIT+v*X[,j])
         B[j] = rnormal(1,1,m/prc,1/sqrt(phi*prc))
         FIT = FIT + (B[j]-v):*X[,j]
      }
   /*-----------------------
    update MU
   -----------------------*/
      v = mu
      m = mmu*tmu + phi*sum(Y-FIT:+v)
      prc = N*phi+tmu
      mu = rnormal(1,1,m/prc,1/sqrt(prc))
      FIT = FIT :+ (mu - v)
   /*-----------------------
    update PHI
   -----------------------*/
      b = 2/bphi + (Y-FIT)'*(Y-FIT) + sum(T:*B:*B)
      a = N/2+P/2+aphi
      phi = rgamma(1,1,a,2/b)
   /*-----------------------
    update OMEGA
   -----------------------*/
      b = 1/bomega + sum(0.5:/T)
      a = P + aomega
      omega = rgamma(1,1,a,1/b)
   /*-----------------------
    update t
   -----------------------*/
      for (j=1;j<=P;j++) T[j] = RIGAUSS(1,1,sqrt(omega/(phi*B[j]*B[j])),omega)
   /*-----------------------
    save estimates
   -----------------------*/
      if( iter > burnin & mod(iter-burnin,thin) == 0 ) {
         theta = mu,phi,omega,B',T'       
         param = strofreal(mu[1]) + 
                  invtokens(",":+strofreal(theta[range(2,3+2*P,1)])) 
         fput(fh,param)
      }
   }
   fclose(fh)
}

end

* bayeslasso Y AGE-S6, mu(175 0.0004) phi(0.01 0.05) omega(0.04 25) burnin(1000) update(20000)
* (the measurements are standardised above, as bayeslasso does)
set seed 12012
tempfile draws
mata: BLASSO("Y", "AGE SEX BMI BP S1 S2 S3 S4 S5 S6", 175, 0.0004, 0.01, 0.05, 0.04, 25, 1000, 20000, 1, "`draws'")
import delimited using "`draws'", clear asdouble
* posterior means of the slopes and batch-means Monte Carlo standard errors (50 batches)
local names AGE SEX BMI BP S1 S2 S3 S4 S5 S6
gen batch = ceil(_n / (_N / 50))
forvalues j = 1/10 {
    local nm : word `j' of `names'
    quietly summarize b`j'
    local m = r(mean)
    preserve
    collapse (mean) bm = b`j', by(batch)
    quietly summarize bm
    local se = r(sd) / sqrt(r(N))
    restore
    file write pfile "sec12_4_lasso,`nm'," %21.0g (`m') "," %21.0g (`se') _n
}

parity_close
