import sys, string, os
import matplotlib.pyplot as plt
from scipy.interpolate import griddata
from mpl_toolkits.mplot3d import Axes3D
from matplotlib import ticker
import numpy as np
import pandas as pd
import seaborn as sns
import math
sys.path.insert(0, 'lib')
plt.rc('text', usetex=True)
plt.rc('font', family='Times New Roman')
plt.rcParams['text.latex.preamble'] = r'\usepackage{amsmath}'
from readNodesMod2 import *
from readFile import *
from readF import *
import re


def list_subfolders(folder_path):
    subfolders = []
    # Iterate through the items in the directory
    for item in os.listdir(folder_path):
        item_path = os.path.join(folder_path, item)
        if os.path.isdir(item_path):
            subfolders.append(item)
    return subfolders
    
def getNodeData(folderName):
    F=np.loadtxt(folderName+'/F/F_0.txt');
    print(folderName+'/F/F_0.txt has size ' + str(np.shape(F)));
    Pos=[];
    Velo=[];
    ClimbScalar=[];
    A=np.empty(np.size(F[:,0]))
    n=0;
    for runID in F[:,0]:
        nd=readNODEStxt(folderName+'/evl/evl_'+str(int(runID)))
        Pos.append(nd.nodesPos);
        Velo.append(nd.nodesV);
        ClimbScalar.append(nd.nodesClimbVScalar);
        A[n]=np.mean(nd.loopsArea);
        n=n+1;
    return F[:,1], Pos, Velo, ClimbScalar, A;

###########################################################################################
#def computeFactor(desiredRatio , T, Emc):
#    kb = 8.617333262e-5
#    return Emc + kb*T*np.log(desiredRatio**6)
################### Compute Ema and Emc such that Effective Ratio Stays the Same ############
#kb = 8.617333262e-5
#T = 553
#Emc = 0.2
#Ema = computeFactor(0.5,T,Emc)
#print("Em_a: ", Ema)
#
#Dc = (8.1882e-10*np.exp(-Emc/kb/T))
#Da = (8.1882e-10*np.exp(-Ema/kb/T))
#print("Bias Ratio: ", (Dc/Da)**(1/6) )
#print("Effective Diffusion Coefficient: ", Dc**(1/3) * Da**(2/3) )

###########################################################################################

Folder = 'DADvPB_iLoop'
LoopType = 'interstitial'
# Folder = 'DADvPB_vLoop'
# LoopType = 'vacancy'


dataFolder = str(pathlib.Path().resolve()) + '/MoDELib2/' + Folder;
fileNames = list_subfolders(dataFolder)
print(fileNames)

k_B_eV_K = 8.617333262e-5 # [eV/K]
T = 553

SimulationBias = []
SimulationDAD = []
SimulationiFraction= []
nodevelo_l = []
nodevelo_v = []
ba_ratio = []
AreaRate =[]
StrainRateA = []
StrainRateC = []
for i,k in enumerate(fileNames):
    print("READING FILE ",k)
    datafolder = dataFolder+'/'+str(k)
    F,Flabels=readFfile(datafolder)
    
    matfilepath = dataFolder + '/' + k + '/Zr3.txt'; #directory of material file
    DoseRate = get_scalar(matfilepath,'doseRate_dpaPerSec')
    mu0_SI = get_scalar(matfilepath,'mu0_SI')
    rho_SI = get_scalar(matfilepath,'rho_SI')
    b_SI = get_scalar(matfilepath,'b_SI')
    v_dd2SI=np.sqrt(mu0_SI/rho_SI);
    t_dd2SI=b_SI/v_dd2SI;
    #print("Shear Wave Speed: ",v_dd2SI,", Time Units DDD: ",t_dd2SI)
    
    plastic_strain_rateA = getFarray(F,Flabels,'dotBetaP_11 [cs/b]');
    plastic_strain_rateC = getFarray(F,Flabels,'dotBetaP_33 [cs/b]');
    StrainRateA.append(plastic_strain_rateA[2]*t_dd2SI);
    StrainRateC.append(plastic_strain_rateC[2]*t_dd2SI);

    Em_eV = get_matrix(matfilepath, 'mobileSpeciesEnergyMigration_eV') # [eV]
    Ef_eV = get_vector(matfilepath, 'mobileSpeciesEnergyFormation_eV') # [eV]
    D0_SI = get_matrix(matfilepath, 'mobileSpeciesD0_SI') # [m^2/s]
    Di_a = D0_SI[2,0] * math.exp( -Em_eV[2,0] / k_B_eV_K / T ) # Diffusion in <a>
    Di_c = D0_SI[2,5] * math.exp( -Em_eV[2,5] / k_B_eV_K / T ) # Diffusion in <c>
    ZMatrix = get_matrix(matfilepath, 'elasticBias') # [-]
    cascadeFraction = get_vector(matfilepath, 'mobileSpeciesCascadeFractions') # [-]

    SimulationBias.append(ZMatrix[0,1]) # Bias
    SimulationDAD.append(round((Di_c/Di_a)**(1/6), 1)) # DAD
    SimulationiFraction.append(cascadeFraction[2])
    t, Pos, Velo, ClimbScalar, A  = getNodeData(dataFolder + '/' + k) # Node information
    A = np.nan_to_num(A, nan=0.0)
    
    print(k)
    print("Bias:",ZMatrix[0,1])
    print("DAD:",round((Di_c/Di_a)**(1/6), 1))
    print("Area",A)
    print("Area Change:", (A[2]-A[0])*b_SI*b_SI*1e18)
    
    # Get area rate
    AreaRate.append( (A[29]-A[0])*b_SI*b_SI*1e18 );

    # Get position for time step / Compute b/a at the final time step
    Position_Final = Pos[29]
    length_b = np.sqrt( (Position_Final[18][0]*b_SI-Position_Final[0][0]*b_SI)**2 +
                        (Position_Final[18][1]*b_SI-Position_Final[0][1]*b_SI)**2 +
                        (Position_Final[18][2]*b_SI-Position_Final[0][2]*b_SI)**2 )
    length_a = np.sqrt( (Position_Final[9][0]*b_SI-Position_Final[27][0]*b_SI)**2 +
                        (Position_Final[9][1]*b_SI-Position_Final[27][1]*b_SI)**2 +
                        (Position_Final[9][2]*b_SI-Position_Final[27][2]*b_SI)**2 )
    ba_ratio.append(length_b/length_a)

print(ba_ratio)
# Difference between the two node velocities
nodevelo_diff = []
for i in range(len(nodevelo_l)):
    nodevelo_diff.append( (nodevelo_l[i][0] - nodevelo_l[i][1]) + (nodevelo_v[i][0] - nodevelo_v[i][1]) )

# Flatten arrays for data frame
SimulationBias = np.array(SimulationBias).flatten()
SimulationDAD = np.array(SimulationDAD).flatten()
SimulationiFraction = np.array(SimulationiFraction).flatten()
ba_ratio=np.array(ba_ratio).flatten()
AreaRate=np.array(AreaRate).flatten()
StrainRateA=np.array(StrainRateA).flatten()
StrainRateC=np.array(StrainRateC).flatten()


# DataFrame
data = pd.DataFrame({
    'DAD': SimulationDAD,
    'PB': SimulationiFraction,
})

print("DAD values:", data['DAD'].unique())
print("PB values:", data['PB'].unique())

################## 2D Plot ###########################################
# Create grid for DAD and Bias
grid_x, grid_y = np.mgrid[
    data['DAD'].min():data['DAD'].max():500j,
    data['PB'].min():data['PB'].max():500j
]
# Interpolate AreaRate & b/a ratio over the grid
grid_z_area_rate = griddata(
    (data['DAD'], data['PB']),
    AreaRate,
    (grid_x, grid_y),
    method='linear'
)
grid_z_ba_ratio = griddata(
    (data['DAD'], data['PB']),
    ba_ratio,
    (grid_x, grid_y),
    method='cubic'
)

# 2D contour plot of AreaRate vs DAD and Bias
plt.figure(figsize=(20, 16))
contour = plt.contourf(grid_x, grid_y, grid_z_area_rate, levels=50, cmap='viridis')

# Add contour line for AreaRate = 0 & isolines for constant b/a ratios
area_rate_zero_line = plt.contour(grid_x, grid_y, grid_z_area_rate, levels=[0], colors='white', linewidths=2)
plt.clabel(area_rate_zero_line, inline=True, fontsize=30, fmt=r'$\Delta$A = 0', manual=[(0.7, 0.3)])

if LoopType == 'interstitial': # Add isolines for specified b/a ratios
    ba_ratio_levels = [1.1, 1.2, 1.3, 1.4, 1.5]
    ba_ratio_lines = plt.contour(grid_x, grid_y, grid_z_ba_ratio, levels=ba_ratio_levels, colors='k', linewidths=1.5)

    # Specify positions for each label along the isoline at y=1.25 and respective x-positions
    x_positions = [0.55, 0.56, 0.6, 0.65, 0.73]  # Example x-positions; adjust as needed for alignment
    y_positions = [0.35, 0.3, 0.25, 0.2, 0.15]
    label_positions = list(zip(x_positions, y_positions))
    plt.clabel(ba_ratio_lines, inline=True, fontsize=30, fmt=r'b/a = %.1f', manual=label_positions)

# Labels for shrinking and growing regions
if LoopType == 'interstitial':
    x_text_right = grid_x.max() - 0.2 * (grid_x.max() - grid_x.min())  # growing x
    y_text_right = grid_y.mean() + 0.1 * (grid_y.max() - grid_y.min())  # growing y
    x_text_left = grid_x.min() + 0.1 * (grid_x.max() - grid_x.min())  # shrinking x
    y_text_left = grid_y.mean() + 0.3 * (grid_y.max() - grid_y.min())  # shrinking y
    shrinking_label_pos = (x_text_left, y_text_left)
    growing_label_pos = (x_text_right, y_text_right)
elif LoopType == 'vacancy':
    x_text_right = grid_x.max() - 0.25 * (grid_x.max() - grid_x.min())  # shrinking x
    y_text_right = grid_y.mean() - 0.1 * (grid_y.max() - grid_y.min()) # shrinking y
    x_text_left = grid_x.min() + 0.25 * (grid_x.max() - grid_x.min())  # growing x
    y_text_left = grid_y.mean() + 0.15 * (grid_y.max() - grid_y.min())  # growing y
    shrinking_label_pos = (x_text_right, y_text_right)
    growing_label_pos = (x_text_left, y_text_left)
plt.text(
    shrinking_label_pos[0], shrinking_label_pos[1], 'Shrinking',
    verticalalignment='center', horizontalalignment='left',
    fontsize=40, color='white', weight='bold'
)
plt.text(
    growing_label_pos[0], growing_label_pos[1], 'Growing',
    verticalalignment='center', horizontalalignment='right',
    fontsize=40, color='white', weight='bold'
)

################### Edit Plot ###########################################
textfont = 40 #Use for x axis and y axis labels
axisfont = 30 #Use for anottations, xticks and yticks, legends
legendfont = 30

# Add and customize colorbar for AreaRate
cbar = plt.colorbar(contour, label=r'Change in Area [nm$^2$]')
cbar.set_label(r'Change in Area [nm$^2$]', fontsize=textfont)  # Increase label font size
cbar.ax.tick_params(labelsize=axisfont)  # Increase tick label font size
cbar.ax.yaxis.set_major_formatter(ticker.ScalarFormatter(useMathText=True))
cbar.ax.yaxis.get_offset_text().set_fontsize(axisfont)  # Adjust offset text font size

# Customize Plot
plt.xlabel(r'DAD $p^m$', fontsize=textfont)
plt.ylabel(r'Production Bias [f$_{2i}$]', fontsize=textfont)
plt.tick_params(axis = 'both', which = 'major', direction='in', bottom=True, left=True, top=True, right=True, labelsize = axisfont)
plt.tick_params(axis = 'both', which = 'minor', direction='in', bottom=True, left=True, top=True, right=True, labelsize = axisfont)
plt.grid(True, linestyle='dotted')


plt.savefig('/home/matthewmaron/Documents/DiscreteGrowthPaper/Figures/DADvPB_'+LoopType+'.pdf', format='pdf', dpi=1500, transparent=True)
# plt.savefig('/home/matthewmaron/Documents/DiscreteGrowthPaper/Figures/DADvPB_'+LoopType+'.eps', format='eps', dpi=1500)
plt.show()
