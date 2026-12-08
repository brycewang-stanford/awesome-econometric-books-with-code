* Sheppard, Chapter 22 (ch22.do): nonlinear least squares (§22.6) on the
* simulated sample of pye_data.draws_ch22(), from the notes' start values.
clear all
do pye_setup.do
parity_open ch22

pye_use draws_ch22
nl (y = {b0=10} + {b1=2}*X^{b2=1.5})
* every parameter is its own equation in e(b) (b0:_cons, ...), so pbse rather than pex
pbse sec22_6_nlls b0 _b[/b0] _se[/b0] b1 _b[/b1] _se[/b1] b2 _b[/b2] _se[/b2]
* e(r2) is centred here: nl finds that b0 acts as a constant
pnum sec22_6_nlls_fit rss e(rss) rmse e(rmse) r2 e(r2)

parity_close
