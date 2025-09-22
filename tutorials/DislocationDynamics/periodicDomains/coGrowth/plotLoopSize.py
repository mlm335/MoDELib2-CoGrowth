import sys, string, os
import matplotlib.pyplot as plt
import numpy as np
import pathlib
plt.rc('text', usetex=True)
plt.rc('font', family='Times New Roman')
plt.rcParams['text.latex.preamble'] = r'\usepackage{amsmath}'
sys.path.insert(0, '../../../../python')
from readEVL import *
from readFile import *
from readF import *
    

def getLoopData(folderName):
    F=np.loadtxt(folderName+'/F/F_0.txt');
    print(folderName+'/F/F_0.txt has size ' + str(np.shape(F)));
    A=[];
    b=[];
    norm=[];
    n=0;
    for runID in F[:,0]:
        evl=readEVLtxt(folderName+'/evl/evl_'+str(int(runID)))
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




####################################################################
dataFolder = str(pathlib.Path().resolve());
print("Data Folder:",dataFolder)
matfilepath = dataFolder + '/../../MaterialsLibrary/Zr-BMD19.txt'; #directory of material file
print("Material File:",matfilepath)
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

t,A,b,n =getLoopData(dataFolder)

aveCVacArea=np.zeros(len(t)); aveCIntArea=np.zeros(len(t)); aveAVacArea=np.zeros(len(t)); aveAIntArea=np.zeros(len(t));
for i in range(len(t)):
    cVacancyLoopMeanArea, cInterstitalLoopMeanArea, aVacancyLoopMeanArea, aInterstitialLoopMeanArea = filteredAverageAreas(A[i], b[i], n[i])
    aveCVacArea[i] = cVacancyLoopMeanArea*b_SI*b_SI*1e18 
    aveCIntArea[i] = cInterstitalLoopMeanArea*b_SI*b_SI*1e18 
    aveAVacArea[i] = aVacancyLoopMeanArea*b_SI*b_SI*1e18 
    aveAIntArea[i] = aInterstitialLoopMeanArea*b_SI*b_SI*1e18
aveCVacRadius = np.sqrt(aveCVacArea/np.pi)
aveAIntRadius = np.sqrt(aveAIntArea/np.pi)
aveCIntRadius = np.sqrt(aveCIntArea/np.pi)
aveAVacRadius = np.sqrt(aveAVacArea/np.pi)

fig1, ax1 = plt.subplots(figsize=(12, 10))
#ax1.plot(t*t_dd2SI*DoseRate, aveCVacRadius,'b',label=r'$\langle c \rangle$ Vacancy loops')
ax1.plot(t*t_dd2SI*DoseRate, aveAIntRadius,'firebrick',label=r'$\langle a \rangle$ Interstitial loops')
#ax1.plot(t*t_dd2SI*DoseRate, aveCIntRadius ,'orange',label=r'$\langle c \rangle$ Interstitial loops')
ax1.plot(t*t_dd2SI*DoseRate, aveAVacRadius ,'c',label=r'$\langle a \rangle$ Vacancy loops')

ax1.set(xlabel=r'Irradiation Dose [dpa]', ylabel=r'Average Loop Radius [nm]');
ax1.tick_params(axis = 'both', which = 'major', direction='in', bottom=True, left=True, top=True, right=True, labelsize = 20)
for item in ([ax1.xaxis.label, ax1.yaxis.label]): item.set_fontsize(20)
ax1.legend(loc='upper left',fontsize=16)
ax1.grid(True, linestyle=':')
ax1.set_xlim(0)
fig1.savefig("fig1.pdf", bbox_inches='tight')

####################################################################

plt.show()

