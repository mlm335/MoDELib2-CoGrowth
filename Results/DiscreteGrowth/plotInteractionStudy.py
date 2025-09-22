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
import matplotlib.lines as mlines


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
    pos=[];
    n=0;
    for runID in F[:,0]:
        evl=readNODEStxt(folderName+'/evl/evl_'+str(int(runID)))
        A.append(evl.loopsArea);
        b.append(evl.loopsBurger);
        norm.append(evl.loopsNormal);
        pos.append(evl.loopsPos)
        n=n+1;
    return F[:,1], A, b, norm, pos;
    

####################################################################
Simfolder = '/Users/matthewmaron/Documents/MoDELib2-CD/Results/DiscreteGrowth/MoDELib2/InteractionStudy_5um/'
#filenames=['0nmSingleLoop','500nmSeperation','200nmSeperation','50nmSeperation','10nmSeperation']
#label=['Single Loop','d = 500nm','d = 200nm','d = 50nm','d = 10nm']
#color = ['k', '#1f77b4', '#2ca02c', '#9467bd','#7f7f7f']
filenames=['0nmSingleLoop','200nmSeperation','50nmSeperation','10nmSeperation']
label=['Single Loop','d = 200nm','d = 50nm','d = 10nm']
color = ['k', '#2ca02c', '#9467bd','#7f7f7f']

average_line = mlines.Line2D([], [], color='black', linestyle='-', label='Average')
center_line = mlines.Line2D([], [], color='black', linestyle=':', label='Center Loop')

####################################################################
fig1, ax1 = plt.subplots(figsize=(14, 8))
for idx, filename in enumerate(filenames):
    dataFolder = Simfolder+filename;
    matfilepath = Simfolder + filename + '/Zr3.txt'; #directory of material file
    DoseRate = get_scalar(matfilepath,'doseRate_dpaPerSec') #dose rate
    mu0_SI = get_scalar(matfilepath,'mu0_SI')
    rho_SI = get_scalar(matfilepath,'rho_SI')
    b_SI = get_scalar(matfilepath,'b_SI')
    v_dd2SI=np.sqrt(mu0_SI/rho_SI);
    t_dd2SI=b_SI/v_dd2SI;
    print("Shear Wave Speed:",v_dd2SI)
    print("Time Units DDD:",t_dd2SI)

    t,R_ave,A_ave =getAverageLoopData(dataFolder)
    radius_ave = np.sqrt(A_ave * b_SI * b_SI * 1e18 / np.pi)
    ax1.plot(t*t_dd2SI*DoseRate,radius_ave,color=color[idx],label=label[idx],linewidth=2)
    
    t2,A2,b2,n2,pos =getLoopData(dataFolder)

    # For 3 um box
#    box_center = 4639 # 1um center
#    if filename != '0nmSingleLoop':
#        Area = np.array(A2)
#        pos_array = np.array(pos)
#        # Find the index where the center loop is
#        matching_indices = []
#        for run_idx, pos in enumerate(pos_array):
#            match = np.where(np.round(pos,0) == box_center)
#            if match[0].size > 0:  # If a match is found
#                matching_indices.append((run_idx, match[0][0]))
#        area_center=[]
#        # Extract areas corresponding to the found indices
#        for run_idx, row_idx in matching_indices:
#            area_at_match = Area[run_idx][row_idx]
#            area_center.append(area_at_match)
#            print(f"Run {run_idx}, Row {row_idx}: Area = {area_at_match}")
#        radiusCenter = np.sqrt(np.array(area_center) * b_SI * b_SI * 1e18 / np.pi)
#        ax1.plot(t*t_dd2SI*DoseRate,radiusCenter,color=color[idx],linestyle=":",linewidth=2)
    
    # For 5 um box
    if filename != '0nmSingleLoop':
        print(A2)
#        Area = np.array(A2[:][0])
        Area = []
        # Center Loop Area
#        matching_indices = []
        for run_idx, A in enumerate(A2):
            Area.append(A2[run_idx][0])
#            match = np.where(np.round(pos,0) == box_center)
#            if match[0].size > 0:  # If a match is found
#                matching_indices.append((run_idx, match[0][0]))
#        area_center=[]
#        # Extract areas corresponding to the found indices
#        for run_idx, row_idx in matching_indices:
#            area_at_match = Area[run_idx][row_idx]
#            area_center.append(area_at_match)
#            print(f"Run {run_idx}, Row {row_idx}: Area = {area_at_match}")
        A = np.array(Area)
        radiusCenter = np.sqrt(A * b_SI * b_SI * 1e18 / np.pi)
        ax1.plot(t*t_dd2SI*DoseRate,radiusCenter,color=color[idx],linestyle=":",linewidth=2)

textfont = 28 #Use for x axis and y axis labels
axisfont = 24 #Use for anottations, xticks and yticks
legendfont = 16
    
ax1.set(xlabel=r'Irradiation Dose [dpa]', ylabel=r'Loop Radius [nm]');
ax1.tick_params(axis = 'both', which = 'major', direction='in', bottom=True, left=True, top=True, right=True, labelsize = axisfont)
for item in ([ax1.xaxis.label, ax1.yaxis.label]): item.set_fontsize(textfont)
#ax1.legend(loc='upper left',fontsize=16)
    
    # Add a legend for the solid lines
legend1 = ax1.legend(loc='upper left', fontsize=legendfont, title="Average", title_fontsize=legendfont)
ax1.add_artist(legend1)  # Add the first legend as an artist

# Add a second legend for the dotted lines
ax1.legend(handles=[center_line], loc='lower left', fontsize=legendfont, title_fontsize=legendfont)

ax1.grid(True, linestyle=':')
ax1.set_xlim(0,0.6)
ax1.set_ylim(5,40)

fig1.savefig(os.path.join('/Users/matthewmaron/Documents/MoDELib2-CD/Results/DiscreteGrowth/Figures/InteractionStudy', 'Interactions.pdf'))
#fig1.savefig(os.path.join(Simfolder+'../../Figures', 'Interactions.pdf'))

plt.show()
