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
import matplotlib.pyplot as plt
import seaborn as sns
from itertools import combinations
from matplotlib import cm  # For color mapping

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


def separate_loop_positions_for_runID(loopNumber, loopNodePos):
    loopNumber = np.asarray(loopNumber, dtype=int)
    loopNodePos = np.asarray(loopNodePos)
    loop_positions = {}
    unique_loops = np.unique(loopNumber)
    for loop in unique_loops:
        indices = np.where(loopNumber == loop)[0]
        loop_positions[loop] = loopNodePos[indices]
    return loop_positions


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


def filter_aInterstitialLoops(loop_data):
    print("Grabbing only <a> Interstitial Loops")
    filtered_data = {}
    for loop_number, data in loop_data.items():
        b = np.array(data['burger_vector'])
        n = np.array(data['normal_vector'])
        if np.dot(b, n) < 0:  # Condition for aInterstitialLoops
            filtered_data[loop_number] = data
    return filtered_data


def compute_axes_for_all_loops(loop_data):
    print("Computing Loop Ellipticity")
    loop_axes_info = {}
    for loop, data in loop_data.items():
        positions = np.array(data['positions'])  # Access positions directly from dictionary
        num_nodes = positions.shape[0]
        if num_nodes < 2:
            loop_axes_info[loop] = {'major_axis': 0, 'minor_axis': 0, 'ellipticity': np.nan}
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
            perpendicular_distances = []
            for pos in positions:
                # Vector from p1 to the current node
                vec = pos - p1
                # Projection of vec onto the major axis
                projection_length = np.dot(vec, major_axis_unit)
                projection = projection_length * major_axis_unit
                # Perpendicular distance
                perpendicular_distance = np.linalg.norm(vec - projection)
                perpendicular_distances.append(perpendicular_distance)
            # Minor axis is twice the maximum perpendicular distance
            minor_axis = 2 * max(perpendicular_distances)
        else:
            minor_axis = 0  # This should not happen if the loop has nodes
        # Compute ellipticity
        ellipticity = minor_axis / major_axis  if minor_axis > 0 else np.inf
        # Store results for this loop
        loop_axes_info[loop] = {
            'major_axis': major_axis,
            'minor_axis': minor_axis,
            'ellipticity': ellipticity
        }
    return loop_axes_info


def plot_major_axis_vs_ellipticity(all_loop_axes, output_file=None):
    # Extract data for plotting
    major_axes = []
    ellipticities = []
    for loop, axes in all_loop_axes.items():
        major_axes.append(axes['major_axis'])
        ellipticities.append(axes['ellipticity'])
    # Convert to numpy arrays for plotting
    major_axes = np.array(major_axes)
    ellipticities = np.array(ellipticities)
    # Filter out invalid data (e.g., np.inf or NaN ellipticity)
    valid_indices = ~np.isinf(ellipticities) & ~np.isnan(ellipticities)
    major_axes = major_axes[valid_indices]
    ellipticities = ellipticities[valid_indices]
    # Plot Major Axis vs Ellipticity
    plt.figure(figsize=(12, 8))
    plt.scatter(major_axes*b_SI*1e9, ellipticities, color='blue', alpha=0.7, edgecolor='black', s=100)
    plt.xlabel(r'Major Axis Length [nm]', fontsize=20)
    plt.ylabel(r'Ellipticity ($\frac{\mathrm{Major\ Axis}}{\mathrm{Minor\ Axis}}$)', fontsize=20)
    plt.grid(True, linestyle='dotted', alpha=0.7)
    plt.tick_params(axis='both', which='major', direction='in', labelsize=16)
    plt.tight_layout()
    # Save and show the plot
    if output_file:
        plt.savefig(output_file, format='pdf', dpi=300)
    plt.show()

##########################################################################################
##########################################################################################
##########################################################################################

# Path to Data Folder  
datafolder = str(pathlib.Path().resolve()) + '/MoDELib2/MultipleLoops/5e20_p0.7_Z1.2';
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

# Specify Plotting Options
runIDs = [0,20,40]  # Example list of runIDs
colors = cm.get_cmap('tab10', len(runIDs))  # Using a colormap with distinct colors
plt.figure(figsize=(12, 8))


for idx, runID in enumerate(runIDs):
    print("READING runID ", runID)
    dose = np.round(t[runID]*t_dd2SI*DoseRate, 2)
    loopNumber_runID = LoopNum[runID]
    loopNodePos_runID = LoopNodePos[runID]

    # Call separate_loop_positions_for_runID
    separated_positions = separate_loop_positions_for_runID(loopNumber_runID, loopNodePos_runID)

    # Add Burgers and Normal Data to each Loop in Dictionary
    updated_loop_data = add_burgers_and_normal_to_loops(separated_positions, datafolder)

    # Filter to only include aInterstitialLoops
    filtered_loop_data = filter_aInterstitialLoops(updated_loop_data)

    # Compute axes for all loops
    all_loop_axes = compute_axes_for_all_loops(filtered_loop_data)

    # Extract data for plotting
    major_axes = []
    ellipticities = []
    for loop, axes in all_loop_axes.items():
        major_axes.append(axes['major_axis'])
        ellipticities.append(axes['ellipticity'])

    # Convert to numpy arrays for plotting
    major_axes = np.array(major_axes)
    ellipticities = np.array(ellipticities)

    # Filter out invalid data (e.g., np.inf or NaN ellipticity)
    valid_indices = ~np.isinf(ellipticities) & ~np.isnan(ellipticities)
    major_axes = major_axes[valid_indices]
    ellipticities = ellipticities[valid_indices]

    # Plot with a unique color for this runID
    plt.scatter(
        major_axes * b_SI * 1e9, ellipticities,
        color=colors(idx),  # Assign color based on index
        alpha=0.7, edgecolor='black', s=100, label=f'{dose} dpa'
    )


# Customize the plot
plt.xlabel(r'Major Axis Length [nm]', fontsize=20)
plt.ylabel(r'Ellipticity', fontsize=20)
plt.grid(True, linestyle='dotted', alpha=0.7)
plt.tick_params(axis='both', which='major', direction='in', labelsize=16)
plt.tight_layout()
plt.legend(fontsize=14)  # Add legend to differentiate RunIDs
plt.savefig(os.path.join(datafolder, 'BA_Ratio.pdf'))

plt.show()
