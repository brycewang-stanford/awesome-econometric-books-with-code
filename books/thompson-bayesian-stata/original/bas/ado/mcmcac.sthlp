{smcl}
{* *! version 1.0.0  dec2012}{...}
{cmd:help mcmcac} 
{hline}

{title:Title}

{p2colset 5 15 17 2}{...}
{p2col :{hi:mcmcac} {hline 2}}Autocorrelation plots{p_end}
{p2colreset}{...}


{title:Syntax}

{phang2}
{cmd:mcmcac}
{varlist} 
{ifin}
[{cmd:,} {it:options}]

{synoptset 22}{...}
{synopthdr}
{synoptline}
{synopt:{opt pac}}plot partial autocorrelation plots{p_end}
{synopt:{opt acopt:ions(string)}}options passed directly to {helpb ac} or
{helpb pac}{p_end}
{synopt:{opt gopt:ions(string)}}any {helpb twoway_options:twoway} options to
affect rendition of the individual plots{p_end}
{synopt:{opt cgopt:ions(string)}}any {helpb graph combine} options to affect
rendition of combining plots{p_end}
{synopt:{cmdab:s:ave(}{it:string}{cmd:, replace)}}{cmd:.dta} file for saving the autocorrelations{p_end}
{synoptline}
{p2colreset}{...}


{title:Description}

{pstd}
{cmd:mcmcac} plots the autocorrelations or partial autocorrelations using the
Stata commands {helpb ac} or {helpb pac}. If the varlist contains more than
one parameter, the separate plots are combined within a single plot using
{helpb graph combine}.


{title:Options}

{phang}
{opt pac} specifies to plot partial autocorrelations rather than the default
autocorrelations.

{phang}
{opt acoptions(string)} are any of the options documented in
{helpb ac} or {helpb pac}. 

{phang}
{opt goptions(string)} are any of the {helpb twoway_options:twoway} options
for controlling the plots of each set of correlations. 

{phang}
{opt cgoptions(string)} are any of the {helpb graph combine} options to
control the combining of the plots. 

{phang}
{cmd:save(}{it:string}{cmd:, replace)} specifies the Stata data file
({cmd:.dta}) for saving the autocorrelations from each plot.


{title:Example}

{phang}
{cmd:. mcmcac alpha beta, goptions(scheme(s1mono))}{p_end}


{title:Author}

{pstd}
John Thompson{break}
Department of Health Sciences{break}
University of Leicester, UK{break}

{pstd}
Please report any errors to
{browse "mailto:john.thompson@le.ac.uk":john.thompson@le.ac.uk}.
{p_end}
