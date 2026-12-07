library pgraph,maxlik;
graphset;
fonts ("simplex complex microb simgrma");
output file = c:\gauss\prg\\book\ch9\money\cres.out reset;
SPATH="c:\\gauss\\prg\\book\\ch9\\money"; @path for saving results@
datestr(0);;" at ";;timestr(0);
__title = "CVAR (BELGIUM MONEY DEMAND)";
print $__title;


/* Load and transform data */

load money[30,1] = c:\gauss\prg\book\ch9\money\money.dat;
load gnp[30,1] = c:\gauss\prg\book\ch9\money\gnp.dat;
load cpi[30,1] = c:\gauss\prg\book\ch9\money\cpi.dat;
load ir[30,1] = c:\gauss\prg\book\ch9\money\ir.dat;
m = ln(money)-ln(cpi); y = ln(gnp); r = ln(1+ir/100);

  @ Lags and first differences @

m1=lag1(m); dm=m-m1; dm1=lag1(dm);
y1=lag1(y); dy=y-y1; dy1=lag1(dy);
r1=lag1(r); dr=r-r1; dr1=lag1(dr);

  @ Z matrix @

zf=m1~y1~r1;
z = trimr(zf,2,0); clear zf;

  @ Y matrix @

yf=dm~dy~dr;
y = trimr(yf,2,0); clear yf;
t = rows(y); @number of observations@

  @ X matrix @

xf=ones(30,1)~dm1~dy1~dr1;
x = trimr(xf,2,0);

  @ Matrices used for computing the posterior density @

xxi = invpd(x'x);
w0 = z'*z-z'*x*xxi*x'*z;
ymy = y'*y-y'*x*xxi*x'*y;
ymz = y'*z-y'*x*xxi*x'*z;
w1 = w0-ymz'*inv(ymy)*ymz;
w2 = z'*y-z'*x*xxi*x'*y; @for results on alpha@
r = 1; @cointegration rank@
nx = cols(x);
l1 = (t-nx-r)/2;
ny = cols(y);
l0 = l1-ny/2;
beta = {-1, 1, -3};
"";"number of observations";;t;
"";"w0";;w0;
"";"w1";;w1;
"";"l0 l1";;l0~l1;
 "";"beta";;beta;


/* Posterior mode */

#include maxlik.ext;
maxset;
_mlparnm = "beta_y" | "beta_r";
teta_i = beta[2:3];               @starting values for maxlik@
"";"teta_i";;teta_i';
{teta_h,l,s,cov,retcode} = maxprt(maxlik(y,0,&lpost,teta_i));
save path=^spath teta_h;


/* Posterior results by Gibbs sampling */

   @@@ initialisations @@@

name = "\204b\202]y["~"\204b\202]r[";
k = cols(name);                    @number of parameters@
teta_inf ={0.5 -12};               @lower bounds of integration ranges@
teta_sup ={1.5   4};               @upper bounds of integration ranges@
M=33;                              @number of points for integration@
step = (teta_sup-teta_inf)/(m-1);  @increments@
step2 = 2*step;                    @see proc drawi@
step3 = step2/6;                   @see proc drawi@
teta_gr = zeros(m,k);              @abcissae of each parameter for integration@
i=1;
do while i<m+1;
  teta_gr[i,.] = teta_inf + (i-1)*step;
  i=i+1;
endo;
@load teta_h = c:\gauss\prg\book\ch9\money\teta_h.fmt;@
TETA_0 = teta_h;                   @initial conditioning values of Gibbs@
NDROP = 50;                        @# left out initial draws for final results@

   @@@ read table of draws @@@

load teta = c:\gauss\prg\book\ch9\money\TIRA1.fmt;
load cexp = c:\gauss\prg\book\ch9\money\TESC1.fmt;
load cvar = c:\gauss\prg\book\ch9\money\TVAC1.fmt;
N = rows(teta);
"";"BAYESIAN RESULTS BY GIBBS SAMPLING:";
"";"number of rows and columns of teta:";;rows(teta)~cols(teta);


   @@@ results on beta (moments) @@@

pomean = meanc(teta[ndrop+1:n,.]);
povcov = vcx(teta[ndrop+1:n,.]);
pamean = meanc(cexp[ndrop+1:n,.]);
pavcov = meanc(cvar[ndrop+1:n,.]) + diag(vcx(cexp[ndrop+1:n,.]));
"";"Gibbs specification:";
"initial value and integration bounds";;teta_0~teta_inf'~teta_sup';
"Trapezoidal rule with ";;m;;" points";
"number of draws used for results";;n-ndrop;
"";"Results on parameters of beta (from draws and cond. moments):";
"posterior means and st. dev.";;
pomean~sqrt(diag(povcov))~pamean~sqrt(pavcov);
"posterior correlation matrix";;corrvc(povcov);
pomean = meanc(teta[ndrop+1:n,.]);
povcov = vcx(teta[ndrop+1:n,.]);


   @@@ results on beta (densities) and prior @@@

prior = zeros(m,k);
prior[.,1] = uniforme(teta_gr[.,1],teta_inf[1],teta_sup[1]);
prior[.,2] = uniforme(teta_gr[.,2],teta_inf[2],teta_sup[2]);
load marg = c:\gauss\prg\book\ch9\money\MARG1.fmt;
marg = marg/n;
j=1;
do while j<k+1;
  title("Prior and posterior density of "$+name[j]);
  xy(teta_gr[.,j],marg[.,j]~prior[.,j]);
  "prior and posterior";;teta_gr[.,j]~marg[.,j]~prior[.,j];
  j=j+1;
endo;

   @@@ results on alpha (moments) @@@

na = r*ny; @dimension of alpha@
ac = zeros(n,na);
yy = y'y;
vap = zeros(n,na*(na+1)/2);
sc = zeros(n,ny);
dv = 2*l0 - 1;
vac = zeros(n,r);
b = beta;
i = 1;
do while i<n+1;
  @ b: beta matrix at draw i @
  b[2] = teta[i,1]; b[3] = teta[i,2];
  @ row i of ac: conditional exp. of vec(alpha') given b (alpha' is r*ny) @
  ac[i,.] = vec(invpd(b'w0*b)*b'w2)';
  @ row i of vap: vech of conditional variance of vec(alpha') given b @
  zt = z*b;
  wt = x~zt;
  wtwti = invpd(wt'wt);
  wtwt221i = wtwti[nx+1:nx+r,nx+1:nx+r]; @a scalar if r = 1@
  st = yy-y'wt*wtwti*wt'y;
  vap[i,.] = vech(st.*.wtwt221i)'/dv;
  @ for computing marginal densities of alpha below: @
  sc[i,.] = diag(st)';
  vac[i,1] = wtwt221i[1,1];
  i = i+1;
endo;
"";"Results on alpha:";
ma = meanc(ac);
ea = reshape(ma,ny,r);
"posterior mean";;ea;
ecv = meanc(vap);    @exp. of vech of cond. variance@
vce = vech(vcx(ac)); @vech of variance of cond. expectation@
vva = ecv + vce;     @vech of unconditional variance@
va = xpnd(vva);      @unconditional variance of vec(alpha')@
sa = sqrt(diag(va));
"posterior s.d.";;reshape(sa,ny,r);

   @@@ results on alpha (densities) @@@

@ names in the order of vec(alpha') @
nama = "\204a\202]11["~"\204a\202]21["~"\204a\202]31[";
npa = 67;               @number of points for marginals of alpha (must be odd)@
amarx = zeros(npa,na);  @abscissae of posterior marginal of alpha@
amary = zeros(npa,na);  @ordinates of marginal densities@
amarc = zeros(npa,na);  @ordinates of conditional densities@
ainf = (ma - 3.5*sa)';  @lower limits of abscissae@
asup = (ma + 3.5*sa)';  @upper limits of abscissae@
ah = (asup-ainf)/(npa-1);
amarx[1,.] = ainf;
j = 2;
do while j <= npa;
   amarx[j,.] = amarx[j-1,.] + ah;
   j = j+1;
endo;
nu = 2*l0 + 1;
i = 1;
do while i < n+1;
  j = 1; nj = 1;
  do while j < r+1;
    kk = 1;
    do while kk < ny+1;
       amarc[.,nj] = univt(amarx[.,nj],ac[i,nj],vac[i,j],sc[i,kk],nu);
       kk = kk+1; nj = nj+1;
    endo;
    j = j+1;
  endo;
  amary = amary + amarc;
  i = i+1;
endo;
amary = amary/n;
j = 1;
do while j <= na;
   title("Posterior density of "$+nama[j]);
   xy(amarx[.,j],amary[.,j]);
   "posterior of alpha";;j;
   amarx[.,j]~amary[.,j];
   j = j+1;
endo;

   @@@ convergence diagnostics (beta) @@@

incn = 50;
jmax = (n-ndrop)/incn;
index = seqa(1,1,jmax);
exconv = zeros(jmax,k);
sdconv = zeros(jmax,k);
j=1;
do while j<jmax+1;
  nj = ndrop + j*incn;
  exconv[j,.] = meanc(teta[ndrop+1:nj,.])';
  sdconv[j,.] = sqrt(diag(vcx(teta[ndrop+1:nj,.])))';
  j=j+1;
endo;
nac = 30; iac = seqa(0,1,nac+1);
acf = autocorr(teta[ndrop+1:n,.],nac);
j=1;
do while j<k+1;
  window(2,2,0);
  setwind(1);
  title("Convergence graph of mean of "$+name[j]);
  xy(index,exconv[.,j]);
  setwind(2);
  title("Convergence graph of s.d. of "$+name[j]);
  xy(index,sdconv[.,j]);
  setwind(3);
  title("Convergence graph of mean/s.d. of "$+name[j]);
  xy(index,exconv[.,j]./sdconv[.,j]);
  setwind(4);
  title("Autocorrelogram of draws of "$+name[j]);
  bar(iac,acf[.,j]);
  endwind;
  "";"autocorrelations of draws of";;j;;iac~acf[.,j];
  j=j+1;
endo;

end;


PROC LPOST(teta,x);
@ log of posterior density kernel at teta for data set x
result is a scalar @
  local q0,detq0,q1,detq1;
  beta[2] = teta[1]; beta[3] = teta[2];
  q0 = beta'w0*beta;
  q1 = beta'w1*beta;
  @ NB: for the next statement, the prior is proportional to 1 @
  retp ( l0*ln(q0)-l1*ln(q1) );
endp;


proc DENSITY(x,h);
@* transforms histogram x (abcsissae), h (frequencies) into normalized density
   by Trapezoidal rule of integration *@
  local n,w,intg;
  n = rows(x);
  w = .5 | ones(n-2,1) | .5;
  intg = (x[2]-x[1])*w'h;
  retp(h/intg);
endp;


PROC AUTOCORR(x,p);
  @ compute p autocorrelation coefficients for each column of x
    result in a (p+1 by cols(x) matrix) @

local n,k,j,i,xi,xl,r,ac;
n = rows(x);
k = cols(x);
xi = zeros(n,2);
ac = zeros(p+1,k);
j = 1;
do while j < k+1;
  xi[.,1] = x[.,j];
  ac[1,j] = 1;
  i = 1;
  do while i < p+1;
     xi[.,2] = lagn(xi[.,1],i);
     xl = trimr(xi,i,0);
     r = corrx(xl);
     ac[i+1,j] = r[1,2];
     i = i+1;
  endo;
  j = j+1;
endo;
retp (ac);
endp;


PROC UNIVT(x,bj,vj,s,nu);
@ compute univariate t density with parameters bj,(vj^-1)/s,nu at abscissae x
  kt is a part of the integrating constant of a t(nu), see A.18 of Appendix of
  Bayesian book
  Note: lnfact(n-1) = ln(gamma(n)) see GAUSS manual @

    local svj,kt;
    kt = exp( lnfact(0.5*(nu-2))-lnfact(0.5*(nu-1)) )*sqrt(pi);
    svj = 1/(s*vj);
    retp( (1+svj*(x-bj)^2)^(-.5*(nu+1))*sqrt(svj)/kt );
endp;

PROC UNIFORME(x,inf,sup);
retp(ones(rows(x),1)/(sup-inf));
endp;

PROC NORMALE(x,mu,sig);
retp( exp(-0.5*((x-mu)/sig)^2)/(sig*sqrt(2*pi)) );
endp;
