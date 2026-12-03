* Gaillac and L'Hour, Chapter 5 -- double selection (Section 5.4, ch05_ds.do)
* and the LaLonde job-training application (Section 5.5, ch05_lalonde.do).
clear
do gl_setup.do
parity_open ch05
do ch05_ds.do
do ch05_lalonde.do
parity_close
