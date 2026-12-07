Import demand and prices example (Chapter 9, section 9.3.5.2)
-------------------------------------------------------------

Modified on April 26, 2002 (many files were missing)

What is in the Ch9Money.zip file:

CVAR.PRG and CRES.PRG: Gauss programs that do the griddy-Gibbs computation that gives the results in Table 9.3 
and Table 9.4 and the graphs of Figures 9.2 and 9.3. They use the DATA.FMT file which is a GAUSS format file 
containing the data. 

CVAR.PRG applies the griddy-Gibbs algorithm to generate the draws and produces partial results (those for the beta 
coefficients, i.e. of the cointegrating vector). It saves some files with draws and other results needed to finalize 
the results. These files are 
TIRA1.FMT (basic draws of the beta coefficients), 
TESC1.FMT (conditional expectations), 
TVAC1.FMT (conditional variances), 
MARG1.FMT (conditional densities), 
(they are .FMT files, i.e. Gauss format binary files.)

These files are read by CRES.PRG, a program that finalizes the results (in particular for computing results for the 
beta coefficients and then the alpha coefficients), and produces graphs.

You must first run CVAR.PRG, then run CRES.PRG.
CRES.OUT is the output that one gets from execution of CRES.PRG, with all the results. 



