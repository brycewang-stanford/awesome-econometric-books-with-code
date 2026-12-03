* MMA27P2MILINEAR.SAS  January 2007 for SAS version 8.2
*                      based on mi.sas

********** OVERVIEW OF MMA27P2MILINEAR.SAS **********

* SAS Program 
* copyright C 2005 by A. Colin Cameron and Pravin K. Trivedi 
* used for "Microeconometrics: Methods and Applications" 
* by A. Colin Cameron and Pravin K. Trivedi (2005)
* Cambridge University Press

* Chapter 27.8.1 p.936-937

* This program creates the fifth column of Table 27.2
* This is for case
*  1: 10% missing rho=0.64 for Table 27.2 and mma27linear1.asc  
*    using data created using MMA27P1LINEAR.DO
* and for 1,000 Markov Chain repetitions after burn in.

* THE OUTPUT DIFFERS FROM THAT GIVEN IN THE BOOK
* BECAUSE A DIFFERENT SEED WSA USED LEADING TO DIFFERENT DATA SET.

* For different number of repititions change niter below
* For different tables change the data set

***********************************************************;
*****   MULTIPLE IMPUTATION BY SAS PROC MI   **************;
***********************************************************;

/* set parameters */

%let missingdata = mma27linear1.asc; 
    /* The name of the dataset produced by Stata */
    /* For case 2, use mma27linear2.asc, etc.    */
%let newdata = mma27linear1;   
    /* The name of the SAS dataset to be created */
    /* For case 2, use mma27linear2, etc.*/ 
%let ana=ana1;     
    /* The intermediate dataset for MI analysis */
    /* For case 2, use ana2, etc.*/

%let niter = 1000;   /* Length of MCMC - values used were 10, 1000, 5000 and 10000 */
%let nimpute = 10;   /* Number of imputaions, set to be 10 here */
%let nbiter = 500;   /* Number of burn-in replications, set to 500 here */

/* Load the data */

data &newdata;            
  infile "&missingdata";
  input y x1missing x2missing; 
run;

/* Multiple imputation */

proc mi data=&newdata out=&ana seed=1401 nimpute=&nimpute;
  var y x1missing x2missing;
  MCMC nbiter=&nbiter niter=&niter;
run;

/* Regression analysis for each imputation */

proc reg data=&ana outest=estimate covout;
  model y=x1missing x2missing;
  by _imputation_;
run;

/* Combine individual analysis to one final result*/

proc mianalyze data=estimate; 
  var intercept x1missing x2missing;
run;


