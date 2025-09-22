import sys, string, os
import matplotlib.pyplot as plt
import numpy as np
plt.rc('text', usetex=True)
plt.rc('font', family='Times New Roman')
plt.rcParams['text.latex.preamble'] = r'\usepackage{amsmath}'
sys.path.insert(0, 'lib')
from readNodesMod2 import *
from readFile import *
from readF import *


def getAverageLoopData(folderName):
    F=np.loadtxt(folderName+'/F/F_0.txt');
    print(folderName+'/F/F_0.txt has size ' + str(np.shape(F)));
    R=np.empty(np.size(F[:,0]))
    A=np.empty(np.size(F[:,0]))
    n=0;
    for runID in F[:,0]:
        #print(int(runID))
        evl=readNODEStxt(folderName+'/evl/evl_'+str(int(runID)))
        c=np.mean(evl.nodesPos, axis=0)
        C=np.tile(c,[evl.nodesPos.shape[0],1])
        nodesC=evl.nodesPos-C;
        nodesR=np.sqrt(np.sum(np.square(nodesC),axis=1))
        R[n]=np.mean(nodesR);
        A[n]=np.mean(evl.loopsArea);
        n=n+1;
    return F[:,1], R, A;
    

def getLoopData(folderName):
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


def plotLoopHistogramEvolution(folderName, runIDs, colors, alphas, bins):
    fig, ax = plt.subplots(figsize=(12, 10))
    F=np.loadtxt(folderName+'/F/F_0.txt');
    for i, runID in enumerate(runIDs):
        color = colors[i]
        alpha = alphas[i]
        bin = bins[i]
        time = F[runID,1]*t_dd2SI
        dose = np.round(time*DoseRate)
        evl = readNODEStxt(folderName + '/evl/evl_' + str(int(runID)))
        loop_areas = evl.loopsArea.flatten() * b_SI * b_SI * 1e18  # Convert to nm² if necessary
        loop_radii = np.sqrt(loop_areas/np.pi)
        if bin==1:
            bin_range = (loop_radii[0] - 1, loop_radii[0] + 1)
            ax.hist(loop_radii, bins=bin, color=color, alpha=alpha, range=bin_range,
                    label=f'{dose} dpa', edgecolor='black')
        else:
            # dynamic range for non-identical values
            bin_range = (min(loop_radii), max(loop_radii))
            ax.hist(loop_radii, bins=bin, color=color, alpha=alpha, range=bin_range,
                    label=f'{dose} dpa', edgecolor='black')
    ax.set_xlabel('Loop Radius (nm)', fontsize=20)
    ax.set_ylabel('Count', fontsize=20)
    ax.tick_params(axis = 'both', which = 'major', direction='in', bottom=True, left=True, top=True, right=True, labelsize = 16)
    ax.legend(fontsize=20)
    ax.grid(True, linestyle=':')
    fig.savefig(os.path.join(folderName, 'Histogram_Evolution.pdf'))


def plotSeparateLoopTypeHistograms(folderName, runIDs, vacancy_colors, interstitial_colors, alphas, bins):
    fig1, ax_vac = plt.subplots(figsize=(12, 10))
    fig2, ax_int = plt.subplots(figsize=(12, 10))
    F = np.loadtxt(folderName + '/F/F_0.txt')
    nVloops = []; nIloops =[]
    for i, runID in enumerate(runIDs):
        alpha = alphas[i]
        bin = bins[i]
        time = F[runID, 1] * t_dd2SI
        dose = np.round(time * DoseRate,2)
        evl = readNODEStxt(folderName + '/evl/evl_' + str(int(runID)))
        loop_areas = evl.loopsArea.flatten() * b_SI * b_SI * 1e18  # Convert to nm² if necessary
        loop_radii = np.sqrt(loop_areas / np.pi)
        # Classify loops based on the Burger vector (b)
        vacancy_radii = [
            r for r, b, n in zip(loop_radii, evl.loopsBurger, evl.loopsNormal)
            if b[2] != 0 and np.dot(b, n) > 0
        ]
        interstitial_radii = [
            r for r, b, n in zip(loop_radii, evl.loopsBurger, evl.loopsNormal)
            if np.dot(b, n) < 0
        ]
        nVloops.append(np.size(vacancy_radii))
        nIloops.append(np.size(interstitial_radii))
        # Vacancy Loops Histogram
        if len(vacancy_radii) > 0:
            color = vacancy_colors[i % len(vacancy_colors)]
            if bin == 1:
                bin_range = (vacancy_radii[0] - 0.3, vacancy_radii[0] + 0.3)
            else:
                bin_range = (min(vacancy_radii), max(vacancy_radii))
            ax_vac.hist(vacancy_radii, bins=bin, color=color, alpha=alpha, range=bin_range,
                        label=f'{dose} dpa', edgecolor='black')
        # Interstitial Loops Histogram
        if len(interstitial_radii) > 0:
            color = interstitial_colors[i % len(interstitial_colors)]
            if bin == 1:
                bin_range = (interstitial_radii[0] - 0.5, interstitial_radii[0] + 0.5)
            else:
                bin_range = (min(interstitial_radii), max(interstitial_radii))
            ax_int.hist(interstitial_radii, bins=bin, color=color, alpha=alpha, range=bin_range,
                        label=f'{dose} dpa', edgecolor='black')
        
    ax_vac.set_xlabel('Loop Radius (nm)', fontsize=20)
    ax_vac.set_ylabel('Count', fontsize=20)
    ax_vac.legend(fontsize=16)
    ax_vac.grid(True, linestyle=':')
    ax_vac.set_ylim(0, nVloops[0]+5)
    ax_int.set_xlabel('Loop Radius (nm)', fontsize=20)
    ax_int.set_ylabel('Count', fontsize=20)
    ax_int.legend(fontsize=16)
    ax_int.grid(True, linestyle=':')
    ax_int.set_ylim(0, nIloops[0]+50)
#    plt.tight_layout()
    fig1.savefig(os.path.join(folderName, 'Vac_Loop_Histogram.pdf'))
    fig2.savefig(os.path.join(folderName, 'Int_Loop_Histogram.pdf'))
    plt.show()

def plotAverageLoopRadiusMultipleFolders(simFolders, labels, markers, color, outputFile=None):
    fig, ax = plt.subplots(figsize=(12, 8))
    
    for folder, label, marker in zip(simFolders, labels, markers):
        t, R, A = getAverageLoopData(folder)
        radius = np.sqrt(A * b_SI * b_SI * 1e18 / np.pi)
        midpoint_idx = len(t) // 4
        ax.plot(t * t_dd2SI * DoseRate, radius, color = color, linestyle='-')
        ax.plot(t[midpoint_idx] * t_dd2SI * DoseRate, radius[midpoint_idx], 
                marker=marker, markersize=10, color = color, label=f"{label}")

    ax.set_xlabel(r'Irradiation Dose [dpa]', fontsize=20)
    ax.set_ylabel(r'Average Loop Radius [nm]', fontsize=20)
    ax.tick_params(axis='both', which='major', direction='in', bottom=True, left=True, top=True, right=True, labelsize=16)
    ax.legend(loc='upper left', fontsize=16)
    ax.grid(True, linestyle=':')
    ax.set_xlim(0)
    ax.set_ylim(bottom=0)
    for item in ([ax.xaxis.label, ax.yaxis.label]): 
        item.set_fontsize(20)

    if outputFile:
        fig.savefig(outputFile)
    plt.show()

####################################################################
Simfolder = '/Users/matthewmaron/Documents/MoDELib2/Results/DiscreteGrowth/MoDELib2/MultipleLoops/5e20_p0.7_Z1.2'


####################################################################
dataFolder = str(pathlib.Path().resolve());
matfilepath = Simfolder + '/Zr3.txt'; #directory of material file
DoseRate = get_scalar(matfilepath,'doseRate_dpaPerSec') #dose rate
mu0_SI = get_scalar(matfilepath,'mu0_SI')
rho_SI = get_scalar(matfilepath,'rho_SI')
b_SI = get_scalar(matfilepath,'b_SI')
v_dd2SI=np.sqrt(mu0_SI/rho_SI);
t_dd2SI=b_SI/v_dd2SI;
print("Shear Wave Speed:",v_dd2SI)
print("Time Units DDD:",t_dd2SI)

####################################################################
####################################################################
####################################################################

t,R,A =getAverageLoopData(Simfolder)
t2,A2,b2,n2 =getLoopData(Simfolder)

aveCVac = []; aveCInt = []; aveAVac =[]; aveAInt =[];
for i in range(len(A2)):
    cVacancyLoopMeanArea, cInterstitalLoopMeanArea, aVacancyLoopMeanArea, aInterstitialLoopMeanArea = filteredAverageAreas(A2[i], b2[i], n2[i])
    aveCVac.append(cVacancyLoopMeanArea)
    aveCInt.append(cInterstitalLoopMeanArea)
    aveAVac.append(aVacancyLoopMeanArea)
    aveAInt.append(aInterstitialLoopMeanArea)
    
fig1, ax1 = plt.subplots(figsize=(12, 10))
radius = np.sqrt(A*b_SI*b_SI*1e18/np.pi)
ax1.plot(t*t_dd2SI*DoseRate, radius,'k',label='Average Radius')

ax1.set(xlabel=r'Irradiation Dose [dpa]', ylabel=r'Average Loop Radius [nm]');
ax1.tick_params(axis = 'both', which = 'major', direction='in', bottom=True, left=True, top=True, right=True, labelsize = 20)
for item in ([ax1.xaxis.label, ax1.yaxis.label]): item.set_fontsize(20)
ax1.legend(loc='upper left',fontsize=16)
ax1.grid(True, linestyle=':')
ax1.set_xlim(0)

####################################################################
CVacArea = np.array(aveCVac)*b_SI*b_SI*1e18
AIntArea = np.array(aveAInt)*b_SI*b_SI*1e18
CIntArea = np.array(aveCInt)*b_SI*b_SI*1e18
AVacArea = np.array(aveAVac)*b_SI*b_SI*1e18
CVacRadius = np.sqrt(CVacArea/np.pi)
AIntRadius = np.sqrt(AIntArea/np.pi)
CIntRadius = np.sqrt(CIntArea/np.pi)
AVacRadius = np.sqrt(AVacArea/np.pi)

fig2, ax2 = plt.subplots(figsize=(12, 8))
#ax2.plot(t*t_dd2SI*DoseRate, radius,'k',label='Total Average Radius')
ax2.plot(t*t_dd2SI*DoseRate, CVacRadius,'b',label=r'$\langle c \rangle$ Vacancy loops')
ax2.plot(t*t_dd2SI*DoseRate, AIntRadius,'firebrick',label=r'$\langle a \rangle$ Interstitial loops')
#ax2.plot(t*t_dd2SI*DoseRate, CIntRadius ,'orange',label=r'$\langle c \rangle$ Interstitial loops')
#ax2.plot(t*t_dd2SI*DoseRate, AVacRadius ,'c',label=r'$\langle a \rangle$ Vacancy loops')

ax2.set(xlabel=r'Irradiation Dose [dpa]', ylabel=r'Average Loop Radius [nm]');
ax2.tick_params(axis = 'both', which = 'major', direction='in', bottom=True, left=True, top=True, right=True, labelsize = 20)
for item in ([ax2.xaxis.label, ax2.yaxis.label]): item.set_fontsize(20)
ax2.legend(loc='upper left',fontsize=16)
ax2.set_xlim(0,2)
ax2.grid(True, linestyle=':')

####################################################################
selected_runIDs = [0,20,40]
vac_colors = ['darkblue','royalblue','c']  
int_colors = ['red','firebrick','salmon']
alphas = [0.6, 0.6, 0.3] 
bins = [1,10,10]
#plotLoopHistogramEvolution(Simfolder, selected_runIDs, int_colors, alphas, bins)
plotSeparateLoopTypeHistograms(Simfolder, selected_runIDs, vac_colors, int_colors, alphas, bins)

#fig1.savefig(os.path.join(Simfolder, 'AveRadius_Evolution.pdf'))
#fig2.savefig(os.path.join(Simfolder, 'TotalAveRadius_Evolution.pdf'))


####################################################################
# simFolders = [
#     '/home/matthewmaron/Documents/DiscreteGrowthPaper/MoDELib2/MultipleLoops/p0.7_80i_20v/cVLoops_2e19',
#     '/home/matthewmaron/Documents/DiscreteGrowthPaper/MoDELib2/MultipleLoops/p0.7_80i_20v/cVLoops_5e19',
# ]
# labels = [r'20 $\langle c \rangle$ Vacancy Loops', r'50 $\langle c \rangle$ Vacancy Loops']
# simFolders = [
#     '/home/matthewmaron/Documents/DiscreteGrowthPaper/MoDELib2/MultipleLoops/p0.7_80i_20v/aILoops_8e19',
#     '/home/matthewmaron/Documents/DiscreteGrowthPaper/MoDELib2/MultipleLoops/p0.7_80i_20v/aILoops_2e20',
# ]  
# labels = [r'80 $\langle a \rangle$ Interstitial Loops', r'200 $\langle a \rangle$ Interstitial Loops']
# markers = ['v','o','s']
# plotAverageLoopRadiusMultipleFolders(simFolders, labels, markers, 'firebrick', outputFile='/home/matthewmaron/Documents/DiscreteGrowthPaper/MoDELib2/MultipleLoops/InterstitialComparison.pdf')
####################################################################

plt.show()

