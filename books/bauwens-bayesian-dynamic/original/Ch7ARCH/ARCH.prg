/*
  ARCH with 2 parameters (omega and alpha) and normal distribution 
  (for section 7.3.5 of book, model and results as in formula 7.43)
  for USD / DM with weighting as in proc pond(j) 
*/

library pgraph;
graphset;

output file = arch.out reset;
output on;
format 8,4;


load x[378,2] = excusdgm.dat;
nt = rows(x);
yt = x[.,1];
syt = stdc(yt);
yt = yt/syt;

"graphe de ys ?";rep = cons;
t = seqa(60,1/12,nt);
if rep $/= "";
xy(t,yt);
endif;

@compute elements for likelihoofd function@

p = 3;

t = t[p+1:nt];
ytt = yt[p+1:nt];
ys = ytt^2;
ycs = 0;
j = 1; do while j<=p;
    ycs = ycs + pond(j).*yt[p+1-j:nt-j]^2;
j=j+1; endo;

"   nt = ";;nt;
@ Calcul du kurtosis@
eytt = meanc(ytt);
kurt = 3*meanc(ytt^4)/(meanc(ytt^2)^2);
"mean and variance of yt  ";;eytt;;stdc(ytt)^2;;"  kurtosis : ";;kurt;
"yt was scaled by : ";;syt;


    alphainf = 0.15;
    alphasup = 0.75;
    omegainf  = 0.15;
    omegasup  = 0.65;

    npts = 33;

"        Integration by Simpson using ";;npts;;"  points";
" integration bounds inf and sup for alpha : ";;alphainf;;alphasup;
" int‚gration bounds inf and sup for omega : ";;omegainf;;omegasup;
" numbrer of lags on y^2                 : ";;p;
"";
"";
    call simp2(alphainf,alphasup,omegainf,omegasup,npts);

end;

proc pond(j);
    retp( 2*(p+1-j)/(p*(p+1)) );
endp;

proc lkld(alpha,omega);
    clearg ht,ss,yh;

        @dep  fix‚ en dehors@
        ht = omega + 2*alpha*ycs;
        ss = -0.5*sumc(ln(ht));
        yh = -0.5*sumc(ys./ht);

        retp( exp(ss+yh) );

endp;

proc(0) = simp2(cainf,casup,gainf,gasup,npts);
    clearg xf,i,j,intg,rep,nptg,nptc;
    clearg isga,hga,gas,ga,isg,ega,vga,mga;
    clearg isca,hca,cas,ca,isc,eca,vca,mca,cov,corr;
    clearg eht,vht,castrc,kurts,ekurt;

    nptg = npts;
    nptc = npts;
    xf = zeros(nptg,nptc);
    output off;

@               simpson rule over ga and ca @

    isga = (1|reshape(4~2,nptg-2,1)|1);
    hga = (gasup-gainf)/(nptg-1);
    gas = seqa(gainf,hga,nptg);

    isca = (1|reshape(4~2,nptc-2,1)|1);
    hca = (casup-cainf)/(nptc-1);
    cas = seqa(cainf,hca,nptc);

    ga = gainf;
    i = 1; do while i <= nptg;
    @pour patienter@ ga;;
        ca = cainf;

        j = 1; do while j <= nptc;

        xf[i,j] = lkld(ca,ga);

        ca = ca+hca;
        j = j+1; endo;
    ga = ga+hga;
    i = i+1; endo;
"";

    intg = sumc(sumc(xf.*isga).*isca)*hca*hga/9;
    xf = xf/intg;

    eca = sumc(sumc(xf.*isga).*isca.*cas)*hca*hga/9;
    vca = sumc(sumc(xf.*isga).*isca.*cas.*cas)*hca*hga/9;
    vca = vca-eca^2;
    mca = sumc(xf.*isga)*hga/3;

    ega = sumc(sumc(xf.*isga.*gas).*isca)*hca*hga/9;
    vga = sumc(sumc(xf.*isga.*gas.*gas).*isca)*hca*hga/9;
    vga = vga-ega^2;
    mga = sumc(xf'.*isca).*hca/3;

    cov = sumc(sumc(xf.*isga.*gas).*isca.*cas)*hca*hga/9;
    cov = cov-ega*eca;
    eht = ega + eca*ycs;
    vht = vga + 4*vca*ycs^2 + 4*cov*ycs;

    castrc = cas.*(cas.<sqrt(1/3));
    kurts = 3*(1+castrc).*(1-castrc)./(1-3*castrc^2);
    ekurt = sumc(sumc(xf.*isga).*isca.*kurts)*hca*hga/9;


output on;

    "E(alpha|y)         = ";;eca;
    "Sd(alpha|y)        = ";;sqrt(vca);
    "E(omega|y)         = ";;ega;
    "Sd(omega|y)        = ";;sqrt(vga);
    "Cov(alpha,omega|y) = ";;cov;;"  Corr(alpha,omega|y) = ";;
                                                       cov/(sqrt(vca*vga));
    "Kurtosis (truncated) = ";;ekurt;
" ";


    "Graphs (return = no)";;rep = cons;"";
    if rep $/= "";
        title("posterior density of omega");
        xy(gas,mga);
        title("posterior density of alpha");
        xy(cas,mca);
        title("posterior expectation of ht");
        xy(t,eht);

    _pnumht = 0.12;
@   _pdate = "";@
@   _pview = {1, 600, 400, 500};@
    _ptitlht = 0.18;
    _ptek= "garch.tkf";
    view(-20,20,20);
    gas=reshape(gas,nptg,1); cas=reshape(cas,1,nptc);
        xlabel("alpha");
        ylabel("omega");
        title("bivariate posterior density of alpha and omega");
    surface(cas,gas,xf);

@ pour passer a gnuplot @
output file = fig2c9.dat reset;
output on; screen off;

    ga = gainf;
    i = 1; do while i <= nptg;
        ca = cainf;

        j = 1; do while j <= nptc;

        ca;; ga;; xf[i,j];

        ca = ca+hca;
        j = j+1; endo;
    ga = ga+hga;
    "";
    i = i+1; endo;

output off;

@ pour la marginale de alpha (test no arch)@
output file = fig3c9.dat reset;
output on;
(cas')~mca;
output off;

@ pour la marginale de ht @
output file = fig4c9.dat reset;
output on;
t~eht;
output off; screen on;

endif;

retp;
endp;

