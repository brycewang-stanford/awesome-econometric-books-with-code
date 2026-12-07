
DATA of Chapter 8
-----------------

The file Ch8.zip contains the data (no programs) for the applications in Chapter 8.


Consumption function for France (section 8.5.1)
-----------------------------------------------

There are 3 series:
-C: real consumption, in C.DAT
-RD: nominal disposible income, in RD.DAT
-PC: price index to deflate RD, in PC.DAT
Log of real disposable income is defined as log Y = log RD - log PC

In each data file, there are 184 quarterly observations corresponding to the period 1946.1 to 1991.4 (46 years).
Missing values are coded as -9999.990000 (there 12 missing observations for RD at the beginning).
The data were provided by Guy Laroque (INSEE).


United States business cycle asymmetries (section 8.5.2)
--------------------------------------------------------

The file FIG5C8.DAT contains 133 observations in a table of 3 columns:
-column 1 corresponds to the year and quarter  (e.g. 61.00 for the first quarter of 1961)
-column 2 contains \Delta_4 GNP, the annual difference (quarter after quarter) of US real GNP 
(computed from original series from OECD, US real GNP at 1987 prices, seasonally adjusted, see file USARGDP.DAT)
seasonally adjustes
-column 3 contains \Delta_4 IPI, the annual difference (quarter after quarter) of IPI
(computed from original series from OECD, IPI, monthly data, see file USAIPI.DAT)
NB: the monthly data of USAIPI.DAT were transformed to quarterly data by averaging.

These data served to draw Figure 8.5, p 254.
The data are from 1961.1 to 1994.1 quarterly (33 years*4 + 1 quarter = 133)
Because of the \Delta_4 operation the first year is lost (compare number of observations in original .DAT 
and in FIG5C8.DAT).