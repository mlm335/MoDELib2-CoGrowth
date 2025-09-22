import sys, string, os
import matplotlib.pyplot as plt
import numpy as np
import math
sys.path.insert(0, 'lib')
plt.rc('text', usetex=True)
plt.rc('font', family='Times New Roman')
plt.rcParams['text.latex.preamble'] = r'\usepackage{amsmath}'
from readNodesMod2 import *
from readFile import *
from readF import *
import re
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
import seaborn as sns
from itertools import combinations
from matplotlib import cm  # For color mapping
from matplotlib.cm import get_cmap

##########################################################################################
def getNodeData(folderName):
    F=np.loadtxt(folderName+'/F/F_0.txt');
    print(folderName+'/F/F_0.txt has size ' + str(np.shape(F)));
    LoopNum=[];
    LoopNodeNum=[];
    LoopNodePos=[];
    n=0;
    for runID in F[:,0]:
        nd=readNODEStxt(folderName+'/evl/evl_'+str(int(runID)))
        LoopNum.append(nd.loopNumber);
        LoopNodeNum.append(nd.loopNodeNumber);
        LoopNodePos.append(nd.loopNodePos);
        n=n+1;
    return F[:,1], LoopNum, LoopNodeNum, LoopNodePos;

##########################################################################################
def getLoopData(folderName):
    F = np.loadtxt(folderName + '/F/F_0.txt')
    print(folderName + '/F/F_0.txt has size ' + str(np.shape(F)))
    LoopNum = []
    LoopNorm = []
    LoopBurger = []
    for runID in F[:, 0]:
        nd = readNODEStxt(folderName + '/evl/evl_' + str(int(runID)))
        LoopNum.extend(nd.loopsNumber)
        LoopNorm.extend(nd.loopsNormal)
        LoopBurger.extend(nd.loopsBurger)
    return np.array(LoopNum), np.array(LoopNorm), np.array(LoopBurger)

##########################################################################################
def separate_loop_positions_for_runID(loopNumber, loopNodePos):
    loopNumber = np.asarray(loopNumber, dtype=int)
    loopNodePos = np.asarray(loopNodePos)
    loop_positions = {}
    unique_loops = np.unique(loopNumber)
    for loop in unique_loops:
        indices = np.where(loopNumber == loop)[0]
        loop_positions[loop] = loopNodePos[indices]
    return loop_positions

##########################################################################################
def add_burgers_and_normal_to_loops(loop_data, dataFolder):
    print("Creating Dictionary: Loop ID, Node Positions, Loop Burgers, Loop Normal")
    loopsNumber, normal_vector, burger_vector = getLoopData(dataFolder)
    loopsNumber = loopsNumber.astype(int)
    for loop_number in loop_data.keys():
        if loop_number in loopsNumber:
            # Find the matching index
            loop_index = int(np.where(loopsNumber == loop_number)[0][0])
            # Add Burgers vector and Normal vector to the loop_data
            loop_data[loop_number] = {
                'positions': loop_data[loop_number],  # Retain the existing positions
                'burger_vector': burger_vector[loop_index],
                'normal_vector': normal_vector[loop_index]
            }
        else:
            # Handle missing loop numbers
            print(f"Warning: Loop number {loop_number} not found in loopsNumber.")
            loop_data[loop_number] = {
                'positions': loop_data[loop_number],  # Retain the existing positions
                'burger_vector': None,
                'normal_vector': None
            }
    return loop_data

##########################################################################################
def filter_aInterstitialLoops(loop_data):
    print("Grabbing only <a> Interstitial Loops")
    filtered_data = {}
    for loop_number, data in loop_data.items():
        b = np.array(data['burger_vector'])
        n = np.array(data['normal_vector'])
        if np.dot(b, n) < 0:  # Condition for aInterstitialLoops
            filtered_data[loop_number] = data
    return filtered_data

##########################################################################################
def filter_cVacancyLoops(loop_data):
    print("Grabbing only <c> Vacancy Loops")
    filtered_data = {}
    for loop_number, data in loop_data.items():
        b = np.array(data['burger_vector'])
        n = np.array(data['normal_vector'])
        if np.dot(b, n) > 0:  # Condition for cVacancyLoops
            filtered_data[loop_number] = data
    return filtered_data

##########################################################################################
def compute_loops_data(loop_data):
    print("Computing Loop Ellipticity and Center")
    loop_axes_info = {}
    for loop, data in loop_data.items():
        positions = np.array(data['positions'])  # Access positions directly from dictionary
        num_nodes = positions.shape[0]
        if num_nodes < 2:
            loop_axes_info[loop] = {
                'major_axis': 0,
                'minor_axis': 0,
                'ellipticity': np.nan,
                'center': None
            }
            continue
        max_distance = -np.inf
        farthest_pair = None
        # Find the major axis (farthest distance)
        for i, j in combinations(range(num_nodes), 2):
            distance = np.linalg.norm(positions[i] - positions[j])
            if distance > max_distance:
                max_distance = distance
                farthest_pair = (i, j)
        major_axis = max_distance
        # Compute the minor axis
        if farthest_pair is not None:
            # Get points defining the major axis
            p1 = positions[farthest_pair[0]]
            p2 = positions[farthest_pair[1]]
            # Vector along the major axis
            major_axis_vector = p2 - p1
            major_axis_unit = major_axis_vector / np.linalg.norm(major_axis_vector)
            # Calculate perpendicular distances
            max_perpendicular_distance = -np.inf
            farthest_node = None
            for pos in positions:
                # Vector from p1 to the current node
                vec = pos - p1
                # Projection of vec onto the major axis
                projection_length = np.dot(vec, major_axis_unit)
                projection = projection_length * major_axis_unit
                # Perpendicular distance
                perpendicular_distance = np.linalg.norm(vec - projection)
                if perpendicular_distance > max_perpendicular_distance:
                    max_perpendicular_distance = perpendicular_distance
                    farthest_node = pos
            # Minor axis is twice the maximum perpendicular distance
            minor_axis = 2 * max_perpendicular_distance
            # Projected point (center of minor axis)
            if farthest_node is not None:
                projected_point = p1 + np.dot(farthest_node - p1, major_axis_unit) * major_axis_unit
            else:
                projected_point = None
            # Major axis midpoint
            major_midpoint = (p1 + p2) / 2
            # Loop center: average of the major axis midpoint and the projected point
            if projected_point is not None:
                center = (major_midpoint + projected_point) / 2
            else:
                center = major_midpoint  # Default to major axis midpoint
        else:
            minor_axis = 0
            center = None  # This should not happen if the loop has nodes
        # Compute ellipticity
        ellipticity = major_axis / minor_axis  if minor_axis > 0 else np.inf
        # Store results for this loop
        loop_axes_info[loop] = {
            'major_axis': major_axis,
            'minor_axis': minor_axis,
            'ellipticity': ellipticity,
            'center': center
        }
    return loop_axes_info

##########################################################################################
def plot_loop_data(aloop_data, cloop_data, runIDs, dose_rates):
    print("Creating plots for loop data")
    textfont = 36 #Use for x axis and y axis labels
    axisfont = 30 #Use for anottations, xticks and yticks
    legendfont = 22
    # Initialize the figure and subplots
    #fig, axes = plt.subplots(1, 3, figsize=(16, 8), sharey=False)
    
    fig1, ax1 = plt.subplots(figsize=(9, 11))
    fig2, ax2 = plt.subplots(figsize=(9, 11))
    fig3, ax3 = plt.subplots(figsize=(9, 11))

    color_red=["#FFA07A","#FF4500","#B22222"]
    color_blue =["#B0E0E6","#00BFFF","#6A5ACD"]
    
    # Plot cLoops Major Axis Length vs Z-position
    #ax1 = axes[0]
    for idx, runID in enumerate(runIDs):
        dose = dose_rates[idx]
        #color_blue = cmap_blue(0.2 + idx * 0.8 / len(runIDs))
        for loop, data in cloop_data[idx].items():
            z_position = data["center"][2]  # Z position of center
            major_axis_length = data["major_axis"]
            if idx==0:
                ax1.axvline(np.array(major_axis_length).mean()*b_SI*1e9,color=color_blue[idx],ymin=0,ymax=1,linestyle="--",zorder=1)
            else:
                ax1.scatter(
                    major_axis_length*b_SI*1e9,
                    z_position*b_SI*1e6,
                    color=color_blue[idx],
                    alpha=1.0,zorder=2
                )
        ax1.scatter([], [], color=color_blue[idx], label=f"{dose} dpa " + r'$\langle c \rangle^{\mathcal{L}}$')
    ax1.set_ylabel(r'Position in $\langle c \rangle$ axis [$\mu$m]',fontsize=textfont)
    ax1.set_xlabel(r'Major Axis Length [nm]',fontsize=textfont)
    ax1.tick_params(axis='both', which='major', direction='in', bottom=True, left=True, top=True, right=True, labelsize=axisfont)
    ax1.legend(loc='upper right', fontsize=legendfont)
    ax1.grid(True, linestyle=':')
    ax1.set_ylim(0,1)
    
    # Plot aLoops Major Axis Length vs Z-position
    #ax2 = axes[1]
    for idx, runID in enumerate(runIDs):
        #color_red = cmap_red(0.3 + idx * 0.7 / len(runIDs))
        dose = dose_rates[idx]
        for loop, data in aloop_data[idx].items():
            z_position = data["center"][2]  # Z position of center
            major_axis_length = data["major_axis"]
            if idx==0:
                ax2.axvline(np.array(major_axis_length).mean()*b_SI*1e9,color=color_red[idx],ymin=0,ymax=1,linestyle="--",
                zorder=1)
            else:
                ax2.scatter(
                    major_axis_length*b_SI*1e9,
                    z_position*b_SI*1e6,
                    color=color_red[idx],
                    alpha=1.0,zorder=2
                )
        ax2.scatter([], [], color=color_red[idx], label=f"{dose} dpa " + r'$\langle a \rangle^{\mathcal{L}}$')
    ax2.set_xlabel(r'Major Axis Length [nm]',fontsize=textfont)
    ax2.tick_params(axis='both', which='major', direction='in', bottom=True, left=True, top=True, right=True, labelsize=axisfont)
    ax2.legend(loc='upper right', fontsize=legendfont)
    ax2.grid(True, linestyle=':')
    ax2.set_ylim(0,1)
    
    # Second subplot: Ellipticity vs Z-position (aLoops only)
    #ax3 = axes[2]
    for idx, runID in enumerate(runIDs):
        #color_red = cmap_red(0.3 + idx * 0.7 / len(runIDs))
        dose = dose_rates[idx]
        # Plot aLoops ellipticity
        for loop, data in aloop_data[idx].items():
            z_position = data["center"][2]  # Z position of center
            ellipticity = data["ellipticity"]
            if idx==0:
                ax3.axvline(np.array(ellipticity).mean(),color=color_red[idx],ymin=0,ymax=1,linestyle="--",zorder=1)
            else:
                ax3.scatter(
                    ellipticity,
                    z_position*b_SI*1e6,
                    color=color_red[idx],
                    alpha=1.0,zorder=2
                )
        ax3.scatter([], [], color=color_red[idx], label=f"{dose} dpa " + r'$\langle a \rangle^{\mathcal{L}}$')
    ax3.set_xlabel("Ellipticity [b/a]",fontsize=textfont)
    ax3.tick_params(axis='both', which='major', direction='in', bottom=True, left=True, top=True, right=True, labelsize=axisfont)
    ax3.legend(loc='upper right', fontsize=legendfont)
    ax3.grid(True, linestyle=':')
    ax3.set_ylim(0,1)
    
    #plt.tight_layout()
    #fig.savefig(os.path.join('/Users/matthewmaron/Desktop', 'LoopData_5e20.pdf'))
    fig1.savefig(os.path.join('/Users/matthewmaron/Desktop', '2.5e20_cloop.pdf'))
    fig2.savefig(os.path.join('/Users/matthewmaron/Desktop', '2.5e20_aloop.pdf'))
    fig3.savefig(os.path.join('/Users/matthewmaron/Desktop', '2.5e20_ellipticity.pdf'))

    plt.show()

##########################################################################################
##########################################################################################
##########################################################################################

# Path to Data Folder  
datafolder = str(pathlib.Path().resolve()) + '/MoDELib2/MultipleLoops/2.5e20_p0.7_Z1.2';
F,Flabels=readFfile(datafolder)

# Material File Information 
matfilepath = datafolder + '/Zr3.txt'; #directory of material file
DoseRate = get_scalar(matfilepath,'doseRate_dpaPerSec') #dose rate
b_SI = get_scalar(matfilepath,'b_SI')
mu0_SI = get_scalar(matfilepath,'mu0_SI')
rho_SI = get_scalar(matfilepath,'rho_SI')
b_SI = get_scalar(matfilepath,'b_SI')
v_dd2SI=np.sqrt(mu0_SI/rho_SI);
t_dd2SI=b_SI/v_dd2SI;

# Grab Loop Node Informtaion
t, LoopNum, LoopNodeNum, LoopNodePos = getNodeData(datafolder)

# Plotting Inputs
runIDs = [0,20,40]  # Example list of runIDs
doses = [np.round(t[runID] * t_dd2SI * DoseRate, 2) for runID in runIDs]
aloop_data_by_run = [compute_loops_data(filter_aInterstitialLoops(add_burgers_and_normal_to_loops(separate_loop_positions_for_runID(LoopNum[runID], LoopNodePos[runID]), datafolder))) for runID in runIDs]
cloop_data_by_run = [compute_loops_data(filter_cVacancyLoops(add_burgers_and_normal_to_loops(separate_loop_positions_for_runID(LoopNum[runID], LoopNodePos[runID]), datafolder))) for runID in runIDs]


plot_loop_data(aloop_data_by_run, cloop_data_by_run, runIDs, doses)
