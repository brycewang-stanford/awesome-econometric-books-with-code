{smcl}
{* January 17, 2026 @ 17:36:12 UK}{...}
{vieweralsosee "[R] kdensity" "help kdensity"}{...}
{marker title}{...}
{title:Title}

    {bf:denscomp} {hline 2} Comparing density estimates in one graph


{marker syntax}{...}
{title:Syntax}

{p 8 15 2}
{cmd:denscomp}
{varname}
{ifin}{cmd:,} {opth by(varname)}
[{opt at(#)} {it:twoway_options}]


{title:Description}

{p 4 4 2}
{cmd:denscomp} uses {helpb kdensity} to estimate densities of {varname}
for categories of {cmd:by()}. 


{title:Options}

{phang}{opth by(varname)} is mandatory.  It is used to separate density
estimation for each category of the variable in the parentheses. 

{phang}{opt at(#)} is an integer value that controls at how many
levels the densities are estimated. 


{title:Example}

{pstd}Setup{p_end}
{phang2}{cmd:. use data1}{p_end}
{phang2}{cmd:. generate linc = log(inc)}{p_end}

{pstd}Estimate densities of {cmd:linc} for categories of {cmd:emp}{p_end}
{phang2}{cmd:. denscomp linc, by(emp)}{p_end}
