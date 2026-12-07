Money demand equation example (Chapter 9, section 9.3.5.1)
----------------------------------------------------------
Modified on April 26, 2002 (files were missing in part 1 below)

There are two things in ths Ch9Money.zip file

1) CVAR.PRG and CRES.PRG: Gauss programs that do the griddy-Gibbs computation that gives the results in Table 9.1 
(truncated flat prior) and Table 9.2. This uses the 4 files CPI.DAT, GNP.DAT, IR.DAT, and MONEY.DAT that 
contain each series.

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
CVAR.OUT and CRES.OUT are the output files that one gets from execution of these programs. 

2) BMBOOK.DAT is a BRP executable input file that does all the computations of the poly-t 1-1 (flat prior) 
and 2-1 (Student prior) in Table 9.1. BOOKBM.OUT is the output that you get from execution. 

BRP.EXE is an executable program that you can execute using XBRP.BAT. The program is difficult to use because 
it relies on fixed formats, but with the example, you should be able to use it. If you wish to get a user's manual 
of BRP, sen an email to bauwens@core.ucl.ac.be (I don't have it in electronic form, only on paper, since it is more 
than 20 years old).

