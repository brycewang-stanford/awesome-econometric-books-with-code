* Regression and Other Stories, Chapter 6 -- Stata reference run.
do ros_setup.do
parity_open ch06
rosuse earnings
regress earn height
pex sec6_1_earn_height
regress earnk height male
pex sec6_2_earnk_height_male
rosuse heights
regress daughter_height mother_height
pex sec6_3_pearson_lee
parity_close
