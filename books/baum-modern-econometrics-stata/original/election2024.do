set more off
clear all
import excel using "cpr2024.xlsx", firstrow
describe
summarize
note: accessed from https://www.cookpolitical.com/vote-tracker/2024/electoral-college/subscriber
*save election2024full, replace

keep State Harris Trump Other Total Margin_Change Turnout_Change EV
note: accessed from https://www.cookpolitical.com/vote-tracker/2024/electoral-college/subscriber
*save election2024, replace

g d_share = Harris / (Total-Other)
lab var d_share "Democratic vote share, 2024"
g en = _n
scatter d_share en,msize(small) mlab(State) mlabsize(vsmall) mlabp(6) xlab(,nolab notick) xti("") yline(0.5) ylab(#9)



