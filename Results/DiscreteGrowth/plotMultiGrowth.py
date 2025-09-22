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
def plotGrowthStrainMultiple(folder, file_names, legend_names, colors, markers, ax, add_midpoint_marker=False):
    print("Plotting Plastic Strains")
    dpa_all = []; betaP11 = []; betaP33 = []; time = []; trBP = [];
    for k, x in enumerate(file_names):
        print("READING",str(x))
        data_folder = folder + '/' + str(x)
        # Read simulation data
        F, Flabels = readFfile(data_folder)
        t = getFarray(F, Flabels, 'time [b/cs]')
        betaP_11 = getFarray(F, Flabels, 'betaP_11')
        betaP_33 = getFarray(F, Flabels, 'betaP_33')
        traceP = getFarray(F, Flabels, 'tr(betaP)')
        betaP11.append(betaP_11)
        betaP33.append(betaP_33)
        time.append(t)
        trBP.append(traceP)
        # Material properties
        mat_filepath = data_folder + '/Zr3.txt'
        DoseRate = get_scalar(mat_filepath, 'doseRate_dpaPerSec')
        mu0_SI = get_scalar(mat_filepath, 'mu0_SI')
        rho_SI = get_scalar(mat_filepath, 'rho_SI')
        b_SI = get_scalar(mat_filepath, 'b_SI')
        # Conversion to DPA
        v_dd2SI = np.sqrt(mu0_SI / rho_SI)
        t_dd2SI = b_SI / v_dd2SI
        dpa_all.append(t * t_dd2SI * DoseRate)
    # Plotting
    l = len(betaP11)
    print('There are ', l, ' simulations being plotted')
    for i in range(l):
        # Plot lines
#        ax.plot(dpa_all[i], betaP11[i], color=colors[i], linewidth=2)
#        ax.plot(dpa_all[i], betaP33[i], color=colors[i], linewidth=2)
        
        ax.plot(dpa_all[i], betaP11[i]-trBP[i]/3, color=colors[i], linewidth=2)
        ax.plot(dpa_all[i], betaP33[i]-trBP[i]/3, color=colors[i], linewidth=2)
        
#        ax.plot(dpa_all[i], trBP[i],color=colors[i],linestyle="--")
        if add_midpoint_marker:
            midpoint_idx = len(dpa_all[i]) // 2
            ax.plot(
                dpa_all[i][midpoint_idx],
                betaP11[i][midpoint_idx]-trBP[i][midpoint_idx]/3,
                marker=markers[i],
                markersize=8,
                color=colors[i],
                label=f'{legend_names[i]}'
            )
            ax.plot(
                dpa_all[i][midpoint_idx],
                betaP33[i][midpoint_idx]-trBP[i][midpoint_idx]/3,
                marker=markers[i],
                markersize=8,
                color=colors[i]
            )
#            ax.plot(
#                dpa_all[i][midpoint_idx],
#                trBP[i][midpoint_idx],
#                marker=markers[i],
#                markersize=8,
#                color=colors[i]
#            )
    # Add gridlines and formatting
    ax.set_xlabel(r'Irradiation Dose [dpa]', fontsize=18)
    ax.set_ylabel(r'Plastic Strain', fontsize=18)
    plt.axhline(y=0, color='k', linestyle='-', linewidth=0.75)
    ax.grid(True, linestyle=":")
    ax.set_xlim(0,2)
    ax.legend(loc='upper left', fontsize=axisfont)
    for item in ([ax.xaxis.label, ax.yaxis.label]):
        item.set_fontsize(textfont)
    ax.tick_params(axis='both', which='major', direction='in', bottom=True, left=True, top=True, right=True, labelsize=axisfont)
    ax.tick_params(axis='both', which='minor', direction='in', bottom=True, left=True, top=True, right=True, labelsize=axisfont)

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
def plotLoopTypesMultiple(folder, file_names, legend_names, markers, ax):
    print("Plotting Loop Size Evolution")
    for k, x in enumerate(file_names):
        print("READING",str(x))
        data_folder = folder + '/' + str(x)
        # Load material properties
        matfilepath = data_folder + '/Zr3.txt'
        DoseRate = get_scalar(matfilepath, 'doseRate_dpaPerSec')
        mu0_SI = get_scalar(matfilepath, 'mu0_SI')
        rho_SI = get_scalar(matfilepath, 'rho_SI')
        b_SI = get_scalar(matfilepath, 'b_SI')
        v_dd2SI = np.sqrt(mu0_SI / rho_SI)
        t_dd2SI = b_SI / v_dd2SI
        # Compute loop data
        t, R, A = getAverageLoopData(data_folder)
        t2, A2, b2, n2 = getLoopData(data_folder)
        # Classify loop types
        aveCVac = []  # Vacancy c loops
        aveAInt = []  # Interstitial a loops
        print("Filtering Loop Types")
        for i in range(len(A2)):
            cVacancyLoopMeanArea, _, _, aInterstitialLoopMeanArea = filteredAverageAreas(A2[i], b2[i], n2[i])
            aveCVac.append(cVacancyLoopMeanArea)
            aveAInt.append(aInterstitialLoopMeanArea)
        # Convert areas to radii
        CVacArea = np.array(aveCVac) * b_SI * b_SI * 1e18  # Convert to nm²
        AIntArea = np.array(aveAInt) * b_SI * b_SI * 1e18  # Convert to nm²
        CVacRadius = np.sqrt(CVacArea / np.pi)  # Convert to radius
        AIntRadius = np.sqrt(AIntArea / np.pi)  # Convert to radius
        # Plot the loop types
        ax.plot(t*t_dd2SI*DoseRate, CVacRadius, color='darkblue')
        ax.plot(t*t_dd2SI*DoseRate, AIntRadius, color='firebrick')
        # Add a single marker at the midpoint; Find the midpoint index
        midpoint_idx = len(t) // 2
        ax.plot(
            t[midpoint_idx]*t_dd2SI*DoseRate,
            CVacRadius[midpoint_idx],
            marker=markers[k],
            markersize=10,
            color='darkblue',
            label=f'{legend_names[k]} Vacancy loops'
        )
        ax.plot(
            t[midpoint_idx]*t_dd2SI*DoseRate,
            AIntRadius[midpoint_idx],
            marker=markers[k],
            markersize=10,
            color='firebrick',
            label=f'{legend_names[k]} Interstitial Loops'
        )
    ax.set_xlabel(r'Irradiation Dose [dpa]', fontsize=20)
    ax.set_ylabel(r'Average Loop Radius [nm]', fontsize=20)
    ax.tick_params(axis='both', which='major', direction='in', bottom=True, left=True, top=True, right=True, labelsize=16)
    ax.legend(loc='upper left', fontsize=16)
    ax.grid(True, linestyle=':')
    ax.set_xlim(0)
    ax.set_ylim(bottom=0)

####################################################################################################
####################################################################################################
####################################################################################################

# Example usage
fig, ax = plt.subplots(figsize=(12, 8))
textfont = 28 #Use for x axis and y axis labels
axisfont = 26 #Use for anottations, xticks and yticks, legends

## Data folder and file names
dataFolder = str(pathlib.Path().resolve()) + '/MoDELib2/MultipleLoopsZeroTrace'

fileNames = ['5e20_p0.8_Z1.1', '5e20_p0.8_Z1.3']
legendNames = ['p0.8 Z1.1', 'p0.8 Z1.3']
colors = ['r','r']
markers = ['o','^']

#colors = ['royalblue','forestgreen','firebrick']
plotGrowthStrainMultiple(dataFolder, fileNames, legendNames, colors, markers, ax, True)

#fig.savefig(os.path.join(dataFolder, 'GrowthStrain_1e21.pdf'))


#dataFolder = str(pathlib.Path().resolve()) + '/MoDELib2/MultipleLoops'
#fileNames = ['5e20_p0.6_Z1.2']
#plotGrowthStrainMultiple(dataFolder,fileNames,fileNames,['red'],['x'],ax,'false')




#fig1, ax1 = plt.subplots(figsize=(12, 8))
#fig2, ax2 = plt.subplots(figsize=(12, 8))
#textfont = 32 #Use for x axis and y axis labels
#axisfont = 30 #Use for anottations, xticks and yticks, legends
#
##DataFolders
#dataFolder = str(pathlib.Path().resolve())+'/MoDELib2/MultipleLoops'
#
#fileNames = ['5e20_p0.6_Z1.1','5e20_p0.6_Z1.3','5e20_p0.7_Z1.1','5e20_p0.7_Z1.3','5e20_p0.8_Z1.1','5e20_p0.8_Z1.3'];
#legendNames = [r'p$^m$=0.6, Z$_B$=1.2',r'p$^m$=0.7, Z$_B$=1.2',r'p$^m$=0.8, Z$_B$=1.2']
#
#colori = ['royalblue','forestgreen','firebrick','purple','m','orange']
#markers = ['o', 's', '^','o', 's', '^']
#
#
#plotGrowthStrainMultiple(dataFolder, fileNames, legendNames, colori, markers, ax1, add_midpoint_marker=True)
#plotLoopTypesMultiple(dataFolder, fileNames, legendNames, markers, ax2)
#
#fig1.savefig(os.path.join(dataFolder, 'GrowthStrain_5e20_Z1.2.pdf'))
#fig2.savefig(os.path.join(dataFolder, 'AverageRadius_1e20_2.5e20_Z1.2.pdf'))

plt.show()
####################################################################################################
####################################################################################################
####################################################################################################




# # Figure axes
# plt.subplots_adjust(bottom=0.15,top=0.95,left=0.17,right = 0.95, wspace=0.05)

# # Get simulation data
# dpa_all = []; betaP11 =[]; betaP33 =[]; time =[]
# for k,x in enumerate(fileNames):
#     datafolder = dataFolder+'/'+str(x)
#     F,Flabels=readFfile(datafolder)
#     t = getFarray(F,Flabels,'time [b/cs]');
#     betaP_11 = getFarray(F,Flabels,'betaP_11'); 
#     betaP_33 = getFarray(F,Flabels,'betaP_33');

#     betaP11.append(betaP_11);
#     betaP33.append(betaP_33);
#     time.append(t);

#     matfilepath = datafolder + '/Zr3.txt'; 
#     DDfilepath = datafolder+'/inputFiles/DD.txt'
#     DoseRate = get_scalar(matfilepath,'doseRate_dpaPerSec') 
#     mu0_SI = get_scalar(matfilepath,'mu0_SI')
#     rho_SI = get_scalar(matfilepath,'rho_SI')
#     b_SI = get_scalar(matfilepath,'b_SI')
#     v_dd2SI=np.sqrt(mu0_SI/rho_SI);
#     t_dd2SI=b_SI/v_dd2SI;
#     print(t_dd2SI)

#     dpa = t*t_dd2SI*DoseRate
#     dpa_all.append(dpa)


# l=len(betaP11); print('There are ', l, ' simulations being plotted');
# for i in range(0,l):
#         ax.plot(dpa_all[:][i],betaP11[:][i],color=colori[i],linewidth=2, label=legendNames[i]);
#         ax.plot(dpa_all[:][i],betaP33[:][i],color=colori[i],linewidth=2)

# # Plot Editing
# plt.axhline(y=0, color='k', linestyle='-', linewidth=0.75);
# ax.set_xlim(0,3)
# ax.set(xlabel=r'Irradiation Dose (dpa)', ylabel=r'Beta P');
# #plt.yticks(np.arange(-0.08, 0.07, 0.02))
# plt.xticks(np.arange(0, 4, 1.0))
# ax.grid(True,linestyle=":")
# ax.legend(loc='lower left',fontsize=axisfont);
# for item in ([ax.xaxis.label, ax.yaxis.label]): item.set_fontsize(textfont)
# ax.tick_params(axis = 'both', which = 'major', direction='in', bottom=True, left=True, top=True, right=True, labelsize = axisfont)
# ax.tick_params(axis = 'both', which = 'minor', direction='in', bottom=True, left=True, top=True, right=True, labelsize = axisfont)

##################################################
# Save Figures
##################################################
# plt.savefig(dataFolder + '/allLoops.pdf', format='pdf', dpi=1200)







# #### EXPERIMENTAL DATA ####
# EXPIa=np.array([[0.1245,1.3249],[0.3034,1.1033],[0.6301,1.163],[0.8557,1.0831],
#     [1.3613,1.4861],[1.5946,1.3451],[1.7191,1.4055],[2.5514,1.3048],[2.7381,1.2645],
#     [3.7105,1.6474],[4.4417,2.0101],[4.6283,2.5945],[5.7174,2.9572],
#     [6.0596,2.9773],[6.1141,3.1184],[6.6197,3.4207],[7.2887,4.3073],[8.1677,5.1537]])  #IODIDE PURITY a # x dpa y strain
# EXPIc=np.array([[ 0.1400,-0.1461],[0.3034,-0.4081],[0.6379, -0.4081],[1.2368,-0.7103],
#     [1.5013,-0.8111],[1.6180,-0.6902],[2.1936,-0.6902],[2.6059,-1.3149],
#     [3.1037,-1.1537],[3.5860,-1.2544],[4.2083,-1.0126]]) #IODIDE PURITY c # x dpa y strain
# EXPZa=np.array([[0.1245,0.5189],[0.2723,0.7406],[0.4745,0.8816],[0.6845,1.1234],[1.0346,1.4660],[1.2757,1.5063],
#     [1.5013,1.2645],[1.6024,1.0428],[1.9758,1.4660],[2.3492,1.2645],[3.1271,1.7884],
#     [3.3293,1.8690],[3.6482,2.1310],[3.9594,2.1713],[4.4261,2.3325],[4.6283,2.1713],
#     [5.6940,2.4332],[5.9507,2.9370], [6.4719,2.8766],[6.6430,3.1385],[6.7753,3.1788]])  #Zone Refined a # x dpa y strain units e-4
# EXPZc=np.array([[0.1478,-0.4282],[0.2800,-0.2267],[0.6145,-0.7909],[0.8634,-0.7506],[1.3613,-0.7506],
#     [1.4935,-0.6297],[1.8124,-0.7708],[2.1625,-0.8917],[2.3647,-0.7103],[3.4693,-1.0126]]) #Zone Refined c # x dpa y strain units e-4
# # Plot experimental data
# ax.scatter(EXPIa[:,0],EXPIa[:,1]*10**-2,color="firebrick",marker="s",s=80);
# ax.scatter(EXPZa[:,0],EXPZa[:,1]*10**-2,color="orange",marker="s",s=80);
# ax.scatter(EXPIc[:,0],EXPIc[:,1]*10**-2,color="firebrick",marker="s",s=80);
# ax.scatter(EXPZc[:,0],EXPZc[:,1]*10**-2,color="orange",marker="s",s=80);
