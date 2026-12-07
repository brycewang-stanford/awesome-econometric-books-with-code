// Scatterplots for user specified correlations
// --------------------------------------------
// kkstata@web.de

version 19.5
set more off

if "`1'"!="" local print `1'

// Check if python and required packages are installed
quietly {
	local exit 0
	python query
	if r(initialized)!=1 {
		noisily display "{err} This do-file requires Python to be installed. Please install Python for `c(os)'"
		local exit 1
	}

	foreach pck in numpy matplotlib ipywidgets IPython {
		capture python which `pck'
		if _rc {
			noisily display "{err} Module {res}`pck'{err} not installed; Install using PIP"
			local exit 1
		}
	}
	if `exit'==1 {
		exit
	}
}			

python
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.widgets import Slider
import ipywidgets as widgets
from IPython.display import display
from sfi import Macro

# Function to update the regression line based on the a and b
def update_plot(a,b):
    ax.clear()

    # Print or show?
    print = Macro.getLocal('print')
    
    # Scatter plot
    xdata = np.array([1,2,3,4,5])
    ydata = np.array([3,2,4,3.4,7])
    ax.scatter(xdata, ydata, facecolor='black', s=250, edgecolors='black')
    
    # Regression line
    x = np.linspace(0, 6, 10)
    y = a + b * x
    ax.plot(x, y, color='red', linestyle='solid', label='Regression line')

    # Residuals
    RSS = np.sum((ydata - (a + b*xdata))**2)

    ax.set_title(f'Sum of squared residuals: {RSS:.2f}')
    ax.legend()
    ax.set_xticks([0,1,2,3,4,5,6])
    ax.set_yticks([0,1,2,3,4,5,6,7,8])
    ax.set_xlim([-0.5, 6.5])
    ax.set_ylim([-0.5, 8.5])

    if (print == '' ):
        plt.draw()
    else:
        plt.savefig(print)

# Create initial plot
fig, ax = plt.subplots()
plt.subplots_adjust(left=0.1, right=0.9, bottom=0.25)

initial_a = 4
initial_b = 0
update_plot(initial_a,initial_b)

# Add sliders
ax_slider1 = plt.axes([0.2, 0.15, 0.65, 0.03], facecolor='lightgoldenrodyellow')
slider1 = Slider(ax_slider1, 'Change b_0', -0.5, 8.5, valinit=initial_a)

ax_slider2 = plt.axes([0.2, 0.1, 0.65, 0.03], facecolor='lightgoldenrodyellow')
slider2 = Slider(ax_slider2, 'Change b_1', -2, 2, valinit=initial_b)

# Define functions to be called when the sliders are moved
def slider1_update(val):
    update_plot(slider1.val,slider2.val)

slider1.on_changed(slider1_update)

# Define functions to be called when the sliders are moved
def slider2_update(val):
    update_plot(slider1.val,slider2.val)

slider2.on_changed(slider2_update)

# Display the plot (if not printed)

print = Macro.getLocal('print')
if (print == '' ):
   plt.show()
end

exit


