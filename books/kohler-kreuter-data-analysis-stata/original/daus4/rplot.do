// Scatterplots for user specified correlations
// --------------------------------------------
// kkstata@web.de

version 19.5
set more off

python
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.widgets import Slider
import ipywidgets as widgets
from IPython.display import display

# Function to update the scatter plot based on the correlation value
def update_plot(correlation):
    ax.clear()

    # Generate random data with the specified correlation
    data = np.random.multivariate_normal([0, 0], [[1, correlation], [correlation, 1]], 500)
    
    # Scatter plot
    ax.scatter(data[:, 0], data[:, 1], facecolor='none', s=150, edgecolors='black')
    
    # Regression line
    x = np.linspace(min(data[:, 0]), max(data[:, 0]), 500)
    y = correlation * x
    ax.plot(x, y, color='red', linestyle='solid', label='Regression line')
    
    ax.set_title(f'Scatterplot with regression line (r = {correlation:.2f})')
    ax.legend()
    ax.set_xticks([-3,-2,-1,0,1,2,3])
    ax.set_yticks([-3,-2,-1,0,1,2,3])
    ax.set_xlim([-3.5, 3.5])
    ax.set_ylim([-3.5, 3.5])
    plt.draw()


# Create initial plot
fig, ax = plt.subplots()
plt.subplots_adjust(left=0.1, right=0.9, bottom=0.25)

initial_correlation = 0.5
update_plot(initial_correlation)

# Add slider
ax_slider = plt.axes([0.2, 0.1, 0.65, 0.03], facecolor='lightgoldenrodyellow')
slider = Slider(ax_slider, 'Change r', -1.0, 1.0, valinit=initial_correlation)

# Define the function to be called when the slider is moved
def slider_update(val):
    update_plot(slider.val)

slider.on_changed(slider_update)

# Display the plot
plt.show()
end

exit

