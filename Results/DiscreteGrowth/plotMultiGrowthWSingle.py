# Some useful functions
import numpy as np
import math, sys, string, os
from matplotlib import pyplot as plt
from matplotlib import rc
import pandas as pd
import matplotlib.patches as patches
from os import listdir
from os.path import isfile, join
print(os.environ['PATH'])
plt.rcParams['font.sans-serif']=['Times New Roman']
plt.rcParams['font.family'] = ['Times New Roman']
plt.rcParams['text.usetex'] = True
rc('text', usetex=True)
rc('font', family='serif')
sys.path.append('lib')
sys.path.append('../../../MaterialsLibrary')
import pathlib
from readF import *
from readFile import *
from readNodesMod2 import *

##########################################################################################
def getAverageLoopData(folderName):
    print("Getting Average Loop Data")
    F=np.loadtxt(folderName+'/F/F_0.txt');
    print(folderName+'/F/F_0.txt has size ' + str(np.shape(F)));
    R=np.empty(np.size(F[:,0]))
    A=np.empty(np.size(F[:,0]))
    n=0;
    for runID in F[:,0]:
        evl=readNODEStxt(folderName+'/evl/evl_'+str(int(runID)))
        c=np.mean(evl.nodesPos, axis=0)
        C=np.tile(c,[evl.nodesPos.shape[0],1])
        nodesC=evl.nodesPos-C;
        nodesR=np.sqrt(np.sum(np.square(nodesC),axis=1))
        R[n]=np.mean(nodesR);
        A[n]=np.mean(evl.loopsArea);
        n=n+1;
    return F[:,1], R, A;

##########################################################################################
def getLoopData(folderName):
    print("Getting Loop Data")
    F=np.loadtxt(folderName+'/F/F_0.txt');
    print(folderName+'/F/F_0.txt has size ' + str(np.shape(F)));
    A=[];
    b=[];
    norm=[];
    n=0;
    for runID in F[:,0]:
        evl=readNODEStxt(folderName+'/evl/evl_'+str(int(runID)))
        A.append(evl.loopsArea);
        b.append(evl.loopsBurger);
        norm.append(evl.loopsNormal);
        n=n+1;
    return F[:,1], A, b, norm;
    
##########################################################################################
def filteredAverageAreas(A, b, n):
    cVacancyLoopsArea = []
    cInterstitialLoopsArea = []
    aVacancyLoopsArea = []
    aInterstitialLoopsArea =[]
    for i in range(len(b)):
        if b[i][2] != 0 and np.dot(b[i],n[i]) > 0:
            cVacancyLoopsArea.append(A[i])
        elif b[i][2] != 0 and np.dot(b[i],n[i]) < 0:
            cInterstitialLoopsArea.append(A[i])
        elif np.dot(b[i],n[i]) > 0:
            aVacancyLoopsArea.append(A[i])
        else:
            aInterstitialLoopsArea.append(A[i])
    return np.mean(cVacancyLoopsArea), np.mean(cInterstitialLoopsArea), np.mean(aVacancyLoopsArea), np.mean(aInterstitialLoopsArea)

##########################################################################################
def plotBandsBetweenFiles(folder, file_names, p_values, colors, ax, single_file='none'):
    grouped_files = {p: [] for p in p_values}
    for file in file_names:
        for p in p_values:
            if p in file:
                grouped_files[p].append(file)
    legend_handles = []
    for i, p in enumerate(p_values):
        print(f"Processing {p} files...")
        files = grouped_files[p]
        if len(files) != 2:
            raise ValueError(f"Expected exactly two files for {p}, but found {len(files)}.")

        file_z11 = next(f for f in files if 'Z1.1' in f)
        file_z13 = next(f for f in files if 'Z1.3' in f)

        data_folder_z11 = folder + '/' + file_z11
        F_z11, Flabels_z11 = readFfile(data_folder_z11)
        t_z11 = getFarray(F_z11, Flabels_z11, 'time [b/cs]')
        betaP33_z11 = getFarray(F_z11, Flabels_z11, 'betaP_33')
        betaP11_z11 = getFarray(F_z11, Flabels_z11, 'betaP_11')
        betaP22_z11 = getFarray(F_z11, Flabels_z11, 'betaP_22')
        trace_z11 = getFarray(F_z11, Flabels_z11, 'tr(betaP)')

        data_folder_z13 = folder + '/' + file_z13
        F_z13, Flabels_z13 = readFfile(data_folder_z13)
        t_z13 = getFarray(F_z13, Flabels_z13, 'time [b/cs]')
        betaP33_z13 = getFarray(F_z13, Flabels_z13, 'betaP_33')
        betaP11_z13 = getFarray(F_z13, Flabels_z13, 'betaP_11')
        betaP22_z13 = getFarray(F_z13, Flabels_z13, 'betaP_22')
        trace_z13 = getFarray(F_z13, Flabels_z13, 'tr(betaP)')
        
        mat_filepath = data_folder_z11 + '/Zr3.txt'
        DoseRate = get_scalar(mat_filepath, 'doseRate_dpaPerSec')
        mu0_SI = get_scalar(mat_filepath, 'mu0_SI')
        rho_SI = get_scalar(mat_filepath, 'rho_SI')
        b_SI = get_scalar(mat_filepath, 'b_SI')
        v_dd2SI = np.sqrt(mu0_SI / rho_SI)
        t_dd2SI = b_SI / v_dd2SI
        
        dpa_z11 = t_z11 * t_dd2SI * DoseRate
        dpa_z13 = t_z13 * t_dd2SI * DoseRate

        # Without Subtract Trace
        ax.fill_between(dpa_z11, betaP33_z11, betaP33_z13, color=colors[i], alpha=0.2)
        ax.fill_between(dpa_z11, (betaP11_z11+betaP22_z11)/2, (betaP11_z13+betaP22_z13)/2, color=colors[i], alpha=0.2)
        ax.plot(dpa_z11, betaP33_z11, color=colors[i], linestyle='-', linewidth=2)
        ax.plot(dpa_z13, betaP33_z13, color=colors[i], linestyle='-', linewidth=2)
        ax.plot(dpa_z11, (betaP11_z11+betaP22_z11)/2, color=colors[i], linestyle='-', linewidth=2)
        ax.plot(dpa_z13, (betaP11_z13+betaP22_z13)/2, color=colors[i], linestyle='-', linewidth=2)
        midpoint_idx = 30
        ax.plot(dpa_z11[midpoint_idx], betaP33_z11[midpoint_idx], color=colors[i], marker='o', markersize=8, linestyle='none')
        ax.plot(dpa_z11[midpoint_idx], 0.5*(betaP11_z11+betaP22_z11)[midpoint_idx], color=colors[i], marker='o', markersize=8, linestyle='none')
        ax.plot(dpa_z13[midpoint_idx], betaP33_z13[midpoint_idx], color=colors[i], marker='^', markersize=8, linestyle='none')
        ax.plot(dpa_z13[midpoint_idx], 0.5*(betaP11_z13+betaP22_z13)[midpoint_idx], color=colors[i], marker='^', markersize=8, linestyle='none')
        legend_handles.append(plt.Line2D([], [], color=colors[i], marker='o', linestyle='-', label=f'p$^m$={p.split("p")[1]}, Z$_B^i$=1.1'))
        legend_handles.append(plt.Line2D([], [], color=colors[i], marker='^', linestyle='-', label=f'p$^m$={p.split("p")[1]}, Z$_B^i$=1.3'))
        # Subtract Trace
#        ax.fill_between(dpa_z11, betaP33_z11-trace_z11/3, betaP33_z13-trace_z13/3, color=colors[i], alpha=0.2)
#        ax.fill_between(dpa_z11, betaP11_z11-trace_z11/3, betaP11_z13-trace_z13/3, color=colors[i], alpha=0.2)
#        ax.plot(dpa_z11, betaP33_z11-trace_z11/3, color=colors[i], linestyle='-', linewidth=2)
#        ax.plot(dpa_z13, betaP33_z13-trace_z13/3, color=colors[i], linestyle='-', linewidth=2)
#        ax.plot(dpa_z11, betaP11_z11-trace_z11/3, color=colors[i], linestyle='-', linewidth=2)
#        ax.plot(dpa_z13, betaP11_z13-trace_z13/3, color=colors[i], linestyle='-', linewidth=2)
#        midpoint_idx = 30
#        ax.plot(dpa_z11[midpoint_idx], betaP33_z11[midpoint_idx]-trace_z11[midpoint_idx]/3, color=colors[i], marker='o', markersize=8, linestyle='none')
#        ax.plot(dpa_z13[midpoint_idx], betaP33_z13[midpoint_idx]-trace_z13[midpoint_idx]/3, color=colors[i], marker='^', markersize=8, linestyle='none')
#        ax.plot(dpa_z11[midpoint_idx], betaP11_z11[midpoint_idx]-trace_z11[midpoint_idx]/3, color=colors[i], marker='o', markersize=8, linestyle='none')
#        ax.plot(dpa_z13[midpoint_idx], betaP11_z13[midpoint_idx]-trace_z13[midpoint_idx]/3, color=colors[i], marker='^', markersize=8, linestyle='none')
#        legend_handles.append(plt.Line2D([], [], color=colors[i], marker='o', linestyle='-', label=f'p$^m$={p.split("p")[1]}, Z$_B^i$=1.1'))
#        legend_handles.append(plt.Line2D([], [], color=colors[i], marker='^', linestyle='-', label=f'p$^m$={p.split("p")[1]}, Z$_B^i$=1.3'))
        # Single Line
        if single_file != 'none':
            print(f"Processing single file: {single_file}")
            single_file_path = folder + '/' + single_file
            F_single, Flabels_single = readFfile(single_file_path)
            t_single = getFarray(F_single, Flabels_single, 'time [b/cs]')
            betaP33_single = getFarray(F_single, Flabels_single, 'betaP_33')
            betaP11_single = getFarray(F_single, Flabels_single, 'betaP_11')
            betaP22_single = getFarray(F_single, Flabels_single, 'betaP_22')

            mat_filepath = single_file_path + '/Zr3.txt'
            DoseRate = get_scalar(mat_filepath, 'doseRate_dpaPerSec')
            mu0_SI = get_scalar(mat_filepath, 'mu0_SI')
            rho_SI = get_scalar(mat_filepath, 'rho_SI')
            b_SI = get_scalar(mat_filepath, 'b_SI')
            v_dd2SI = np.sqrt(mu0_SI / rho_SI)
            t_dd2SI = b_SI / v_dd2SI
            dpa_single = t_single * t_dd2SI * DoseRate
            ax.plot(dpa_single, betaP33_single, color='black', linestyle='--')
            ax.plot(dpa_single, 0.5*(betaP11_single+betaP22_single), color='black', linestyle='--')
            ax.plot(dpa_single[midpoint_idx], betaP33_single[midpoint_idx], color='black', marker='x', markersize=8, linestyle='none')
            ax.plot(dpa_single[midpoint_idx], 0.5*(betaP11_single+betaP22_single)[midpoint_idx], color='black', marker='x', markersize=8, linestyle='none')
    legend_handles.append(plt.Line2D([], [], color='black', marker='x', linestyle='--', label=f'p$^m$=0.7, Z$_B^i$=1.2'))

    ax.set_xlabel(r'Irradiation Dose [dpa]', fontsize=textfont)
    ax.set_ylabel(r'Growth Strain', fontsize=textfont)
    ax.grid(True, linestyle=':')
    ax.legend(handles=legend_handles, loc='lower left', fontsize=18)
    ax.set_xlim(0, 2)
    ax.set_ylim(-5e-5,4e-5)
    plt.axhline(y=0, color='k', linestyle='--', linewidth=0.75)
    ax.tick_params(axis='both', which='major', direction='in', bottom=True, left=True, top=True, right=True, labelsize=axisfont)
    ax.tick_params(axis='both', which='minor', direction='in', bottom=True, left=True, top=True, right=True, labelsize=axisfont)
    ax.ticklabel_format(style='sci', axis='both', scilimits=(0, 0))
    ax.yaxis.get_offset_text().set_fontsize(16)


####################################################################################################
####################################################################################################
####################################################################################################

# Example usage
fig, ax = plt.subplots(figsize=(12, 7))
textfont = 26 #Use for x axis and y axis labels
axisfont = 24 #Use for anottations, xticks and yticks, legends

# Data folder and file names
dataFolder = str(pathlib.Path().resolve()) + '/MoDELib2/MultipleLoops'
fileNames = ['2.5e20_p0.6_Z1.1', '2.5e20_p0.6_Z1.3', '2.5e20_p0.7_Z1.1', '2.5e20_p0.7_Z1.3', '2.5e20_p0.8_Z1.1', '2.5e20_p0.8_Z1.3']
fileNames = ['5e20_p0.6_Z1.1', '5e20_p0.6_Z1.3', '5e20_p0.7_Z1.1', '5e20_p0.7_Z1.3', '5e20_p0.8_Z1.1', '5e20_p0.8_Z1.3']
#fileNames = ['1e21_p0.6_Z1.1', '1e21_p0.6_Z1.3', '1e21_p0.7_Z1.1', '1e21_p0.7_Z1.3', '1e21_p0.8_Z1.1', '1e21_p0.8_Z1.3']

singleFile = '2.5e20_p0.7_Z1.2'
singleFile = '5e20_p0.7_Z1.2'
#singleFile= '1e21_p0.6_Z1.2'

pValues = ['p0.6', 'p0.7', 'p0.8']
colors = ['royalblue','forestgreen','firebrick']

plotBandsBetweenFiles(dataFolder, fileNames, pValues, colors, ax, singleFile)
#fig.savefig(os.path.join(dataFolder, 'GrowthStrain_1e21.pdf'))
fig.savefig(os.path.join('/Users/matthewmaron/Desktop', 'GrowthStrain_5e20.pdf'))


plt.show()

