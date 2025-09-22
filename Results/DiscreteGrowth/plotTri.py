import sys, os
import matplotlib.pyplot as plt
import numpy as np
from mpl_toolkits.mplot3d import Axes3D
plt.rc('text', usetex=True)
plt.rc('font', family='Times New Roman')
plt.rcParams['text.latex.preamble'] = r'\usepackage{amsmath}'


fig = plt.figure(figsize=(20, 16))
ax = fig.add_subplot(111, projection='3d')

diffusion_anisotropy_range = np.linspace(0.5, 1.0, 50)
dislocation_bias_range = np.linspace(1.0, 1.5, 50)
production_bias_range = np.linspace(0, 0.5, 50)
dad_mesh, db_mesh = np.meshgrid(diffusion_anisotropy_range, dislocation_bias_range)

# Plotting the plane where Production Bias = 0.4
production_bias_value = 0.4  # Fixed Production Bias
production_plane = production_bias_value * np.ones_like(dad_mesh)
ax.plot_surface(dad_mesh, db_mesh, production_plane,
                color='#8E44AD', alpha=0.5, edgecolor='none')

# Plotting the plane where Dislocation Bias = 1.2
dislocation_bias_value = 1.2  # Fixed Dislocation Bias
dislocation_plane = dislocation_bias_value * np.ones_like(dad_mesh)
ax.plot_surface(dad_mesh, dislocation_plane, production_bias_range.reshape(-1, 1).repeat(50, axis=1),
                color='#1ABC9C', alpha=0.5, edgecolor='none')

# Setting axis limits and labels
ax.set_xlim(0.5, 1.0)  # DAD range
ax.set_ylim(1.0, 1.5)  # Dislocation Bias range
ax.set_zlim(0, 0.5)    # Production Bias range
ax.set_xlabel('Diffusion Anisotropy Difference [p$^m$]', fontsize=40, labelpad=25)
ax.set_ylabel('Dislocation Bias [Z$_B$]', fontsize=40, labelpad=25)
ax.set_zlabel('Production Bias [f$_{2i}$]', fontsize=40, labelpad=25)

ax.tick_params(axis='x', labelsize=30)
ax.tick_params(axis='y', labelsize=30)
ax.tick_params(axis='z', labelsize=30)

# Adjust the viewing angle to match your preference and remove the title
ax.view_init(elev=20, azim=-60)
plt.savefig('/home/matthewmaron/Documents/DiscreteGrowthPaper/Figures/TriPlot_Bias.pdf', format='pdf', dpi=1500, transparent=True)

plt.show()
