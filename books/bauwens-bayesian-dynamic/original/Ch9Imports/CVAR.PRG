library pgraph,maxlik;
graphset;
fonts ("simplex complex microb simgrma");
output file = c:\gauss\prg\\book\ch9\imports\cvar.out reset;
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
l1 = (t-cols(x)-r)/2;
l0 = l1-cols(y)/2;
beta = {.22 -1, 0 1.06, .61 0, -1 -.32, -.02 .39};
"";"number of observations";;t;
"";"w0";;w0;
"";"w1";;w1;
"";"l0 l1";;l0~l1;
 "";"beta";;beta;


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
"eteta md";;eteta~md;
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
save path=^spath teta_inf;
save path=^spath teta_sup;
M=33;                              @number of points for integration@
m1 = m;                            @for trapezoidal rule in proc drawi@
w = .5 | reshape(1,m-2,1) | .5;    @weights for trapezoidal rule (see drawi)@
cdf = zeros(m1,1);                 @see proc drawi@
step = (teta_sup-teta_inf)/(m-1);  @increments@
step2 = 2*step;                    @see proc drawi@
step3 = step2/6;                   @see proc drawi@
teta_gr = zeros(m,k);              @abcissae of each parameter for integration@
i=1;
do while i<m+1;
  teta_gr[i,.] = teta_inf + (i-1)*step;
  i=i+1;
endo;
poc = zeros(m,1);                  @to store conditional posterior values@
marg = zeros(m,k);                 @to average conditionals@
@ if there is a previous run: @
@load marg = c:\gauss\prg\book\ch9\imports\MARG1.fmt;@
f = zeros(m,k);
st = zeros(1,k);
ec = zeros(k,1);
vc = zeros(k,1);

@load teta_h = c:\gauss\prg\book\ch9\imports\teta_h.fmt;@
TETA_0 = teta_h;                   @initial conditioning values of Gibbs@
N = 10050;                         @# draws required@
NDROP = 50;                        @# left out initial draws for final results@
NS = 1;                            @# intermediate saves in Gibbs loop@
nr = floor(n/ns);                  @# drawings before next save@
n = ns*nr;                         @actual # draws@
teta = zeros(n,k);                 @table of draws for final results@
cexp = zeros(n,k);                 @table of conditional means@
cvar = zeros(n,k);                 @table of conditional variances@
compteur = zeros(1,k);


   @@@ Gibbs loop @@@

TETA_C = teta_0;
@update teta_c if we are not in first round@
@load previous = c:\gauss\prg\book\ch9\imports\T550.fmt;
TETA_C = previous[rows(previous),.]'; @
"teta_c";;teta_c;
"n=";;n;
datestr(0);;" at ";;timestr(0);

js = 1;
do while js < ns+1;
  j=1;
  jo=(js-1)*nr;
  do while j<nr+1;
    i=1;
    do while i<k+1;
      f[.,i] = condi(m,poc,i,teta_gr[.,i],teta_c);
      @ f[.,i]: m values of posterior conditional kernel of parameter i @
      {teta_c[i],f[.,i],ec[i],vc[i]} =
      drawi(m,teta_gr[.,i],f[.,i],step[i],step2[i],step3[i],cdf,i);
      @ update teta_c with draw of parameter i from its conditional posterior @
      i=i+1;
    endo;
    marg = marg + f;
    teta[jo+j,.] = teta_c';        @assign draw j to table of draws@
    cexp[jo+j,.] = ec';            @assign cond. exp. j to table of draws@
    cvar[jo+j,.] = vc';            @assign cond. var. j to table of draws@
    @"";"j";;j;@
    @"draw";;teta_c';@
    j=j+1;
  endo;
  TIRA1 = teta[1:js*nr,.];
  save path=^spath TIRA1;
  TESC1 = cexp[1:js*nr,.];
  save path=^spath TESC1;
  TVAC1 = cvar[1:js*nr,.];
  save path=^spath TVAC1;
  MARG1 = marg;
  save path=^spath MARG1;
  "";"js-th save done";;js;
  datestr(0);;" at ";;timestr(0);
  js = js+1;
endo;
"last draw";;teta_c;


   @@@ final results @@@

pomean = meanc(teta[ndrop+1:n,.]);
povcov = vcx(teta[ndrop+1:n,.]);
pamean = meanc(cexp[ndrop+1:n,.]);
pavcov = meanc(cvar[ndrop+1:n,.]) + diag(vcx(cexp[ndrop+1:n,.]));
"";"Posterior results by Gibbs:";
"initial value and integration bounds";;teta_0~teta_inf'~teta_sup';
"Trapezoidal rule with ";;m;;" points";
"number of draws used for results";;n-ndrop;
"posterior means and st. dev.";;
pomean~sqrt(diag(povcov))~pamean~sqrt(pavcov);
"posterior correlation matrix";;corrvc(povcov);

"hit ENTER";; var=cons;
marg = marg/n;
j=1;
do while j<k+1;
  @ window(2,2,0);
  setwind(1);
  title("Histogram appr. of post. density of "$+name[j]);
  {b,mid,freq} = histp(teta[ndrop+1:n,j],17);
  setwind(3); @
  title("Posterior density of "$+name[j]);
  xy(teta_gr[.,j],marg[.,j]);
  @endwind;@
  j=j+1;
endo;


end;


PROC LPOST(teta,x);
@ log of posterior density kernel at teta for data set x
result is a scalar @
  local q0,detq0,q1,detq1;
  beta[1,1] = teta[1]; beta[2,1] = teta[2];
  beta[3,1] = teta[3]; beta[5,1] = teta[4];
  beta[2,2] = teta[5]; beta[3,2] = teta[6];
  beta[4,2] = teta[7]; beta[5,2] = teta[8];
  q0 = beta'w0*beta; call chol(q0); detq0 = detl;
  q1 = beta'w1*beta; call chol(q1); detq1 = detl;
  q2 =  (teta-eteta)'mteta*(teta-eteta);
  @ NB: for the next statement, the prior is proportional to 1 @
  retp ( l0*ln(detq0)-l1*ln(detq1)-0.5*q2 );
endp;


PROC POST(teta);
@  posterior density kernel at teta for data set x
   result is a scalar @
  local q0,detq0,q1,detq1;
  beta[1,1] = teta[1]; beta[2,1] = teta[2];
  beta[3,1] = teta[3]; beta[5,1] = teta[4];
  beta[2,2] = teta[5]; beta[5,2] = teta[6];
  beta[4,2] = teta[7]; beta[5,2] = teta[8];
  q0 = beta'w0*beta; call chol(q0); detq0 = detl;
  q1 = beta'w1*beta; call chol(q1); detq1 = detl;
  q2 = (teta-eteta)'mteta*(teta-eteta);
  @ NB: for the next statement, the prior is N(eteta,inv(mteta)) @
  retp ( exp( l0*ln(detq0)-l1*ln(detq1)-0.5*q2) );
endp;


proc CONDI(m,poc,i,te,te_c);
@* conditional posterior of parameter i evaluated at m values in te,
   conditionally on values of other parameters given in te_c
   result is a vector of m values *@
  local j;
  j=1;
  do while j<m+1;
    te_c[i] = te[j,1];
    poc[j] = post(te_c);
    j=j+1;
  endo;
  retp(poc);
endp;


proc (4) = DRAWI(m,te,pdf,step,step2,step3,cdf,ii);
@* tabulate distribution function cdf at m points given in te, from density
   given in pdf at m1 points, and draws a single realization of the
   random variable by inverting the distribution numerically *@
local som,intg,ec,vc,i,u,cdfp,draw,var,inc;

  @ Trapezoidal rule @
  som = pdf + lag1(pdf);
  som[1] = 0;
  cdf = 0.5*step*cumsumc(som);
  intg = cdf[m];
  pdf = pdf/intg;
  som = w.*pdf.*te;
  ec = step*sumc(som);
  vc = step*sumc(som.*te) - ec^2;

  @* to check
  "";"i";ii;
  "tetai pdf cdf som";;te~pdf~cdf~som;
  "sumc(som) step ec vc";;sumc(som)~step~ec~vc;
  var = cons;
  window(2,2,0);
  setwind(1);
  title("Conditional pdf of "$+name[ii]); xy(te,pdf);
  setwind(3);
  title("Conditional cdf of "$+name[ii]); xy(te,cdf);
  endwind;
  *@

  @ draw a uniform number between 0 and cdf[m1] @
  u = rndu(1,1)*intg;

  @ now find between which values to interpolate @
  i = indnv(1,cdf.>u);

  @ and interpolate linearly @
  cdfp = cdf[i-1];
  draw = te[i-1] + (u-cdfp)*step/(cdf[i]-cdfp);
  retp (draw,pdf,ec,vc);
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

