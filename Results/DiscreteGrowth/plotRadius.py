import sys, string, os
import matplotlib.pyplot as plt
import numpy as np
import math
sys.path.insert(0, '../lib')
plt.rc('text', usetex=True)
plt.rc('font', family='Times New Roman')
plt.rcParams['text.latex.preamble'] = r'\usepackage{amsmath}'
from readNodes import *
from readFile import *
from readF import *
import re
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

    
def getNodeData(folderName):
    F=np.loadtxt(folderName+'/F/F_0.txt');
    print(folderName+'/F/F_0.txt has size ' + str(np.shape(F)));
    Pos=[];
    Velo=[];
    VeloOld=[];
    ClimbScalar=[];
    A=np.empty(np.size(F[:,0]))
    n=0;
    for runID in F[:,0]:
        nd=readEVLtxt(folderName+'/evl/evl_'+str(int(runID)))
        Pos.append(nd.nodesPos);
        Velo.append(nd.nodesV);
        VeloOld.append(nd.nodesVOld);
        ClimbScalar.append(nd.nodesClimbVScalar);
        A[n]=np.mean(nd.loopsArea);
        n=n+1;
    return F[:,1], Pos, Velo, VeloOld, ClimbScalar, A;

##########################################################################################
fileNames = ['vLoop_1e-7_p0.5_Z1.0','vLoop_1e-7_p0.5_Z1.0_NoInteractions','vLoop_1e-8_p0.5_Z1.0','vLoop_1e-8_p0.5_Z1.0_NoInteractions',]
label = [r'Vacancy Loop $G_0$ = 1e-7',r'Vacancy Loop $G_0$ = 1e-7, No Interactions',r'Vacancy Loop $G_0$ = 1e-8',r'Vacancy Loop $G_0$ = 1e-8, No Interactions']
marker = ['v','o','x','>','d','+']
color = ['firebrick','firebrick','royalblue','royalblue']

fig1, ax1 = plt.subplots(figsize=(12, 8))

Folder = 'DoseRate'
dataFolder = str(pathlib.Path().resolve()) + '/' + Folder;


print()
for i,k in enumerate(fileNames):
    print("READING ", k)
    datafolder = dataFolder+'/'+str(k)
    F,Flabels=readFfile(datafolder)
    
    plastic_strain_rate = getFarray(F,Flabels,'dotBetaP_11 [cs/b]');
    
    matfilepath = dataFolder + '/' + k + '/Zr_MAT.txt'; #directory of material file
    
    CDTimeStep = get_scalar(matfilepath,'CDtimeStep')
    DoseRate = get_scalar(matfilepath,'G0_SI')
    mu0_SI = get_scalar(matfilepath,'mu0_SI')
    rho_SI = get_scalar(matfilepath,'rho_SI')
    b_SI = get_scalar(matfilepath,'b_SI')
    v_dd2SI=np.sqrt(mu0_SI/rho_SI);
    t_dd2SI=b_SI/v_dd2SI;
    print("Shear Wave Speed:",v_dd2SI,"Time Units DDD:",t_dd2SI)
    print("Dose Rate:",DoseRate)
    print("FOLDER BEING PLOTTED:",k)

    Em_eV = get_matrix(matfilepath, 'Em_eV') # [eV]
    Ef_eV = get_vector(matfilepath, 'Ef_eV') # [eV]
    D0_SI = get_matrix(matfilepath, 'D0_SI') #[m^2/s]
    ZMatrix = get_matrix(matfilepath, 'ZMatrix') #[-]

    ##################### simulation data ###############################
    t, Pos, Velo, VeloOld, ClimbScalar, A  = getNodeData(dataFolder + '/' + k)
    
    start = 0
    everyOther = 1
    
    # Get every other data points ( set to 2 if glide is every other step )
    timeClimb = t[start::everyOther]
    Area = A[start::everyOther]*b_SI*b_SI
    R = np.array ( np.sqrt( A[start::everyOther]*b_SI*b_SI/math.pi) ) # [m]

    # Plot time vs Loop Area
    ax1.plot(timeClimb*t_dd2SI, R, color = color[i])
    ax1.scatter(timeClimb*t_dd2SI, R, color=color[i],marker=marker[i],label=label[i])



####################################################################
textfont = 24 #Use for x axis and y axis labels
axisfont = 20 #Use for anottations, xticks and yticks, legends

ax1.set(xlabel=r'Time [s]', ylabel=r'Radius [m]');
ax1.legend(loc="upper left")
ax1.grid()
ax1.legend(fontsize=15);
for item in ([ax1.xaxis.label, ax1.yaxis.label]): item.set_fontsize(textfont)
ax1.tick_params(axis = 'both', which = 'major', direction='in', bottom=True, left=True, top=True, right=True, labelsize = axisfont)
ax1.tick_params(axis = 'both', which = 'minor', direction='in', bottom=True, left=True, top=True, right=True, labelsize = axisfont)

plt.show()
