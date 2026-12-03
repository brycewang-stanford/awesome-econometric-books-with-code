{smcl}
{* *! version 1.0.0  14nov2012}{...}
{title:Title}

{p2colset 5 17 19 2}{...}
{p2col :{hi:varbench} {hline 2}}Obtain forecast benchmarks{p_end}
{p2colreset}{...}


{title:Syntax}

{p 8 11 2}
{cmd:varbench} {depvarlist}
[{cmd:,}
{opth l:ags(numlist)} 
{opth s:teps(numlist)}
{opt sta:rt(string)}
{opt e:nd(string)}
{opt p:refix(string)}]


{title:Description}

{pstd}
{cmd:varbench} is used to compare forecasts.


{title:Options}

{phang}
{opth lags(numlist)} specifies the lags to include in the univariate
autoregression and vector autoregression models.  You must specify each of the
lags you want included.  For example, {cmd:lags(1 2 3 4)} will include the
first four lags of each of the dependent variables, but {cmd:lags(4)} will
include only the fourth lag.

{phang}
{opth steps(numlist)} specifies the horizon of the forecasts you would like to
compare.  For example, {cmd:steps(2 4 8)} directs {cmd:varbench} to compare
the root mean squared errors of the 2-step-ahead, 4-step-ahead, and
8-step-ahead forecasts from each method.

{phang}
{opt start(string)} and {opt end(string)} options specify the sample periods
to use for updating estimates.  For example, {cmd:start(tq(1985q1)} indicates
that the initial estimates will include observations from the beginning of the
dataset through the first quarter of 1985, and the indicated step-ahead
forecasts will be calculated from that point and saved.  Similarly,
{cmd:end(tq(2000q4))} indicates that the final estimates will be based on
observations from the beginning of the dataset through the fourth quarter of
2000.  Use the {cmd:start()} and {cmd:end()} options wisely.  They determine
the time it takes for {cmd:varbench} to run.

{phang}
{opt prefix(string)} specifies a variable prefix for variables created by
{cmd:varbench}.  {cmd:varbench} will try several prefixes unlikely to occur in
your dataseprefixest, but it may fail to find a name that does not already
exist.  In that event, you can specify a prefix that you know will work.


{title:Author}

{pstd}Sean Becketti{p_end}
{pstd}Fannie Mae{p_end}
{pstd}Washington, DC{p_end}
