* Barrett, D'Agostino McGowan and Gerke, Causal Inference in R, Chapter 4 --
* DAGs (ch04.do). Reads the data simulated by ch04_dags.py.
clear all
do cir_setup.do
parity_open ch04

circsv ch04_podcast sim
regress exam podcast
pex ex4_1
regress exam podcast mood prepared
pex ex4_2
regress exam podcast prepared
pex ex4_3

parity_close
