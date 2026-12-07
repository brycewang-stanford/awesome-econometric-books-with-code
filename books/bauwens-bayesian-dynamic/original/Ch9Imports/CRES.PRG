library pgraph,maxlik;
graphset;
fonts ("simplex complex microb simgrma");
output file = c:\gauss\prg\book\ch9\imports\cres.out reset;
SPATH="c:\\gauss\\prg\\book\\ch9\\imports"; @path for saving results@
datestr(0);;" at ";;timestr(0);
__title = "CVAR (BELGIUM IMPORTS)";
print $__title;


/* Load and transform data */

load x[] = c:\gauss\prg\cvar\gibbs\data.fmt;
y = reshape(x,8,81);
z=y';
im = z[.,1]; pdo=z[.,2]; yy=z[.,3]; exr=z[.,4]; pmu=z[.,5];
m=log(im); pd=log(pdo); pu=log(pmu); ex=log(exr); y=log(yy)-pd;
q1=z[.,6]; q2=z[.,7]; q3=z[.,8];


  @ Lags and first differences @

m1=lag1(m); dm=m-m1; dm1=lag1(dm); dm2=lagn(dm,2); dm3=lagn(dm,3);
y1=lag1(y); dy=y-y1; dy1=lag1(dy); dy2=lagn(dy,2); dy3=lagn(dy,3);
pu1=lag1(pu); dpu=pu-pu1; dpu1=lag1(dpu); dpu2=lagn(dpu,2); dpu3=lagn(dpu,3);
ex1=lag1(ex); dex=ex-ex1; dex1=lag1(dex); dex2=lagn(dex,2); dex3=lagn(dex,3);
pd1=lag1(pd); dpd=pd-pd1; dpd1=lag1(dpd); dpd2=lagn(dpd,2); dpd3=lagn(dpd,3);

  @ Z matrix @

pud1=pu1-pd1;
expud1=ex1+pud1;
zf=m1~y1~pud1~expud1~pd1;
clear z; z = trimr(zf,4,0);

  @ Y matrix @

yf=dm~dy~dpu~dex~dpd;
clear y; y = trimr(yf,4,0);
t = rows(y); @number of observations@

  @ X matrix @

xf=ones(81,1)~q1~q2~q3~dm1~dm2~dm3~dy1~dy2~dy3~dpu1~dpu2~dpu3~
   dex1~dex2~dex3~dpd1~dpd2~dpd3;
clear x; x = trimr(xf,4,0);

  @ Matrices used for computing the posterior density @

xxi = invpd(x'x);
w0 = z'*z-z'*x*xxi*x'*z;
ymy = y'*y-y'*x*xxi*x'*y;
ymz = y'*z-y'*x*xxi*x'*z;
w1 = w0-ymz'*inv(ymy)*ymz;
w2 = z'*y-z'*x*xxi*x'*y; @for results on alpha@
r = 2; @cointegration rank@
nx = cols(x);
l1 = (t-nx-r)/2;
ny = cols(y);
l0 = l1-ny/2;
b = {.22 -1, 0 1.06, .61 0, -1 -.32, -.02 .39};
"";"number of observations";;t;
"";"w0";;w0;
"";"w1";;w1;
"";"l0 l1";;l0~l1;
 "";"beta";;b;


/* Posterior mode */

#include maxlik.ext;
maxset;
_mlparnm = "beta_m" | "beta_y" | "beta_f" | "beta_d" |
           "gama_y" | "gama_f" | "gama_x" | "gama_d";
teta_i = {.22, 0., .61, -.02, 1.06, -.32, -.32, .39};
                         @starting values for maxlik@
"";"teta_i";;teta_i';
eteta = {0, 0, 0, 0, 1, 0, 0, 0};
md = {0, 100, 0, 100, 100, 100, 0, 0 };
mteta = diagrv(zeros(8,8),md);
l2 = (10+4)/2;
"eteta md";;eteta~md;
@"l2";;l2;@
{teta_h,l,s,cov,retcode} = maxprt(maxlik(y,0,&lpost,teta_i));
save path=^spath teta_h;


/* Posterior results by Gibbs sampling */

   @@@ initialisations @@@

name = "\204b\202]m["~"\204b\202]y["~"\204b\202]f["~"\204b\202]d["~
       "\204g\202]y["~"\204g\202]f["~"\204g\202]x["~"\204g\202]d[";
k = cols(name);                    @number of parameters@
teta_inf ={-.20 -.35 .25 -.3   .75 -.4 -1.3  -.2};
                                   @lower bounds of integration ranges@
teta_sup ={ .60  .35 .95  .3  1.3   .4   .85   1};
                                   @upper bounds of integration ranges@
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
@load teta_h = c:\gauss\prg\book\ch9\imports\teta_h.fmt;@
TETA_0 = teta_h;                   @initial conditioning values of Gibbs@
NDROP = 50;                        @# left out initial draws for final results@


   @@@ read table of draws @@@

load teta = c:\gauss\prg\book\ch9\imports\TIRA1.fmt;
load cexp = c:\gauss\prg\book\ch9\imports\TESC1.fmt;
load cvar = c:\gauss\prg\book\ch9\imports\TVAC1.fmt;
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
prior[.,2] = normale(teta_gr[.,2],0,.1);
prior[.,3] = uniforme(teta_gr[.,3],teta_inf[3],teta_sup[3]);
prior[.,4] = normale(teta_gr[.,4],0,.1);
prior[.,5] = normale(teta_gr[.,5],1,.1);
prior[.,6] = normale(teta_gr[.,6],0,.1);
prior[.,7] = uniforme(teta_gr[.,7],teta_inf[7],teta_sup[7]);
prior[.,8] = uniforme(teta_gr[.,8],teta_inf[8],teta_sup[8]);
load marg = c:\gauss\prg\book\ch9\imports\MARG1.fmt;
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
i = 1;
do while i<n+1;
  @ b: beta matrix at draw i @
  b[1,1] = teta[i,1]; b[2,1] = teta[i,2];
  b[3,1] = teta[i,3]; b[5,1] = teta[i,4];
  b[2,2] = teta[i,5]; b[3,2] = teta[i,6];
  b[4,2] = teta[i,7]; b[5,2] = teta[i,8];
  @ row i of ac: conditional exp. of vec(alpha') given b (alpha' is r*ny) @
  ac[i,.] = vec(invpd(b'w0*b)*b'w2)';
  @ row i of vap: vech of conditional variance of vec(alpha') given b @
  zt = z*b;
  wt = x~zt;
  wtwti = invpd(wt'wt);
  wtwt221i = wtwti[nx+1:nx+r,nx+1:nx+r];
  st = yy-y'wt*wtwti*wt'y;
  vap[i,.] = vech(st.*.wtwt221i)'/dv;
  @ for computing marginal densities of alpha below: @
  sc[i,.] = diag(st)';
  vac[i,1] = wtwt221i[1,1] -wtwt221i[1,2]^2/wtwt221i[2,2];
  vac[i,2] = wtwt221i[2,2] -wtwt221i[1,2]^2/wtwt221i[1,1];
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
nama = "\204a\202]11["~"\204a\202]12["~"\204a\202]21["~"\204a\202]22["~
       "\204a\202]31["~"\204a\202]32["~"\204a\202]41["~"\204a\202]42["~
       "\204a\202]51["~"\204a\202]52[";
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
nac = 50; iac = seqa(0,1,nac+1);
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
  b[1,1] = teta[1]; b[2,1] = teta[2];
  b[3,1] = teta[3]; b[5,1] = teta[4];
  b[2,2] = teta[5]; b[3,2] = teta[6];
  b[4,2] = teta[7]; b[5,2] = teta[8];
  q0 = b'w0*b; call chol(q0); detq0 = detl;
  q1 = b'w1*b; call chol(q1); detq1 = detl;
  q2 =  (teta-eteta)'mteta*(teta-eteta);
  @ NB: for the next statement, the prior is proportional to 1 @
  retp ( l0*ln(detq0)-l1*ln(detq1)-0.5*q2 );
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
