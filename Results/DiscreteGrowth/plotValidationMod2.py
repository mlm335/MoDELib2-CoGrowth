import sys, string, os
import matplotlib.pyplot as plt
import numpy as np
import math
from matplotlib.lines import Line2D
from matplotlib.legend_handler import HandlerTuple
sys.path.insert(0, 'lib')
plt.rc('text', usetex=True)
plt.rc('font', family='Times New Roman')
plt.rcParams['text.latex.preamble'] = r'\usepackage{amsmath}'
from readNodesMod2 import *
from readFile import *
from readF import *
import re

    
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
    
    
def getPeachKoehler(folderName):
    F = np.loadtxt(os.path.join(folderName, 'F', 'F_0.txt'))
    PkForce = []
    for runID in F[:, 0]:
        file_path = os.path.join(folderName, 'evl', f'ddaux_{int(runID)}.txt')
        with open(file_path, 'r') as file:
            first_number = int(file.readline().strip())
            second_number = int(file.readline().strip())
            for _ in range(first_number + 7 - 2):
                file.readline()
            magVelo = [];
            for _ in range(second_number):
                line = file.readline().strip()
                line = re.split(r'\s+', line)
                magVelo.append( np.sqrt(float(line[20])**2 + float(line[21])**2 + float(line[22])**2) )
            PkForce.append(np.mean(magVelo))
    return np.array(PkForce)
    
k_B_eV_K = 8.617333262e-5 # [eV/K]
k_B_J_K = 1.3806452e-23 #[J/K]
        
####################################################################
fileNames = ['vLoop_0','vLoop_1e-7','vLoop_1e-5',
             'iLoop_0','iLoop_1e-7','iLoop_1e-5']
#fileNames = ['vLoop_0','vLoop_1e-7','vLoop_1e-5']
marker = ['o','v']
colorInd = ['b','g','r','b','g','r']
markerDose = ['v','o','X','v','o','X',]
color = ['royalblue','royalblue','royalblue','firebrick','firebrick','firebrick']
Dose =[r'$G_0$ = 0 dpa/s', r'$G_0$ = $10^{-7}$ dpa/s', r'$G_0$ = $10^{-5}$ dpa/s',
       r'$G_0$ = 0 dpa/s', r'$G_0$ = $10^{-7}$ dpa/s', r'$G_0$ = $10^{-5}$ dpa/s']
####################################################################
fig1, ax1 = plt.subplots(figsize=(12,8)) # Individual Velocities for Vacancy Loops
fig2, ax2 = plt.subplots(figsize=(12,8)) # Individual Velocities for Interstitial Loops
fig3, ax3 = plt.subplots(figsize=(12,8)) # Radius vs Time for both
fig4, ax4 = plt.subplots(figsize=(12,8)) # Net Climb Velocity vs Time for both
####################################################################

Folder = 'MoDELib2/Validation'
dataFolder = str(pathlib.Path().resolve()) + '/' + Folder;
print(dataFolder)

for i,k in enumerate(fileNames):
    matfilepath = dataFolder + '/' + k + '/Zr2.txt'; #directory of material file
    print("Material File Path: ", matfilepath, " for simulation ", k)
    DoseRate = get_scalar(matfilepath,'doseRate_dpaPerSec')
    mu0_SI = get_scalar(matfilepath,'mu0_SI')
    rho_SI = get_scalar(matfilepath,'rho_SI')
    b_SI = get_scalar(matfilepath,'b_SI')
    v_dd2SI=np.sqrt(mu0_SI/rho_SI);
    t_dd2SI=b_SI/v_dd2SI;
    print("Shear Wave Speed:",v_dd2SI,"Time Units DDD:",t_dd2SI)
    print("Dose Rate:",DoseRate)

    ##################### Simulation data ###############################
    t, Pos, Velo, ClimbScalar, A  = getNodeData(dataFolder + '/' + k)
    
    start = 0
    startFilter = 0
    everyOther = [1,1,1,1,1,1]
    scatterSingle = [40,80,120,40,80,120]
    scatterSingle2 = [71,100,120,116,169,210]

    # Average Nodal Climb Velocity of the Loop
    nodalVClimb = []
    nodalIClimb = []
    for array in ClimbScalar:
        if array.size > 0:
            vClimb = array[:, 0]
            iCLimb = array[:, 1]
            # Filter out None or NaN values
            valid_vCLimb = [value for value in vClimb if not np.isnan(value)]
            valid_iCLimb = [value for value in iCLimb if not np.isnan(value)]
            nodalVClimb.append(np.mean(valid_vCLimb))
            nodalIClimb.append(np.mean(valid_iCLimb))
    
    
    # Get every other data points ( set to 2 if glide is every other step )
    timeClimb = t*t_dd2SI
    Area = A*b_SI*b_SI
    R = np.array ( np.sqrt(A*b_SI*b_SI/math.pi) )
    v_climb_array = np.array(nodalVClimb)*v_dd2SI
    i_climb_array = np.array(nodalIClimb)*v_dd2SI
    dataLength = len(i_climb_array)
    netClimbVelo = ( v_climb_array[start:dataLength] - i_climb_array[start:dataLength] )

    # Adjust to Plot for scatter data
    timeClimb_scatter = timeClimb[start::everyOther[i]]
    R_scatter = R[start::everyOther[i]]
    v_climb_array_scatter = v_climb_array[start::everyOther[i]]
    i_climb_array_scatter = i_climb_array[start::everyOther[i]]
    dataLength_scatter = len(i_climb_array_scatter)
    netClimbVelo_scatter =  ( v_climb_array_scatter[start:dataLength_scatter] - i_climb_array_scatter[start:dataLength_scatter] )
    
    # Plot time vs individual velocities
    if i in [0,1,2]:
        ax1.plot(timeClimb[start:dataLength], v_climb_array[start:dataLength], color = colorInd[i])
        ax1.plot(timeClimb[start:dataLength], i_climb_array[start:dataLength], color = colorInd[i])
        ax1.scatter(timeClimb[start:dataLength], v_climb_array[start:dataLength], color=colorInd[i], marker=marker[0], label='Vacancy Contribution')
        ax1.scatter(timeClimb[start:dataLength], i_climb_array[start:dataLength], color=colorInd[i], marker=marker[1], label='Interstitial Contribution')
    elif i in [3,4,5]:
        ax2.plot(timeClimb[start:dataLength], v_climb_array[start:dataLength], color = colorInd[i])
        ax2.plot(timeClimb[start:dataLength], i_climb_array[start:dataLength], color = colorInd[i])
        ax2.scatter(timeClimb[start:dataLength], v_climb_array[start:dataLength], color=colorInd[i], marker=marker[0], label='Vacancy Contribution')
        ax2.scatter(timeClimb[start:dataLength], i_climb_array[start:dataLength], color=colorInd[i], marker=marker[1], label='Interstitial Contribution')

    D0_SI = get_matrix(matfilepath, 'mobileSpeciesD0_SI') # [m^2/s]
    Em_eV = get_matrix(matfilepath, 'mobileSpeciesEnergyMigration_eV') # [eV]
    T = 553 # [K]
    t_star = (3093*b_SI)**2 / (D0_SI[0,0] * math.exp( -Em_eV[0,0] / k_B_eV_K / T ))
    # Plot Time vs Loop Radius
    ax3.plot(timeClimb[start:dataLength]/t_star, R[start:dataLength]/b_SI, color = color[i])
    ax3.scatter(timeClimb[scatterSingle[i]]/t_star, R[scatterSingle[i]]/b_SI, s=200, color=color[i], marker=markerDose[i])

    # Plot Net Climb Velocity vs Loop Radius
    ax4.plot( R[start:dataLength]/b_SI, np.abs(netClimbVelo)/v_dd2SI, color = color[i])
    ax4.scatter( R[scatterSingle2[i]]/b_SI, np.abs(netClimbVelo[scatterSingle2[i]]/v_dd2SI),s=200, color=color[i], marker=markerDose[i])

####################################################################
    if i==0 or i==3:
        Em_eV = get_matrix(matfilepath, 'mobileSpeciesEnergyMigration_eV') # [eV]
        Ef_eV = get_vector(matfilepath, 'mobileSpeciesEnergyFormation_eV') # [eV]
        D0_SI = get_matrix(matfilepath, 'mobileSpeciesD0_SI') # [m^2/s]
        b_SI = get_scalar(matfilepath,'b_SI') # [m]

        # Atomic Volume [m^3]
        ca = np.sqrt(8 / 3)
        Va = (((np.sqrt(3) * 3 / 2) * (ca) * b_SI ** 3) / 6) # * 10  # [m^3]  # ** 27  # nm^3
        
        r_disloc = 2*b_SI # [m]
        T = 553 # [K]
        Dv = D0_SI[0,0] * math.exp( -Em_eV[0,0] / k_B_eV_K / T )
        Di = D0_SI[1,0] * math.exp( -Em_eV[1,0] / k_B_eV_K / T )
        cv0 = math.exp( -Ef_eV[0] / k_B_eV_K / T )
        ci0 = math.exp( -Ef_eV[1] / k_B_eV_K / T )
        R = np.array ( np.sqrt( A[0:dataLength]*b_SI*b_SI/math.pi) ) # [m]
        mu0_SI = get_scalar(matfilepath,'mu0_SI') # [Pa/K]
        nu = get_scalar(matfilepath,'nu') # [-]


        print('Migration Energy Vacancy [eV]:', Em_eV[0,0])
        print('Migration Energy Interstitial [eV]:', Em_eV[1,0])
        print('Formation Energy Vacancy [eV]:', Ef_eV[0])
        print('Formation Energy Interstitial [eV]:', Ef_eV[1])
        print('Isotropic Vacancy Pre-exponential Diffusion Coeff [-]', D0_SI[0,0])
        print('Isotropic Interstitial Pre-exponential Diffusion Coeff [-]', D0_SI[1,0])
        print('Burgers Vectore [m]',b_SI)
        print('Volume of one atom [m^3]:',Va)
        print('Dislocation Core Radius [m]:', r_disloc)
        print('kb [eV/K]:', k_B_eV_K)
        print('T [K]:', T)
        print('Dv [m^2/s]:', Dv , 'Di [m^2/s]:', Di)
        print('cv0 [-]:', cv0 , 'ci0 [-]:', ci0)
        print('Loop Radius [m]:', R)
        print('Modulus [Pa/K]:', mu0_SI)
        print('Poisson [-]:', nu)

        ##################### Analytical Expression ###########################

        # Analytic peach koehler force
        fcl = [];
        for j in range(len(R)):
            fcl.append( ( mu0_SI*b_SI*b_SI ) *  ( math.log( 8*R[j] / r_disloc) - 1 ) / ( 4 * math.pi * (1 - nu) * R[j] ) )
        analyticPK = np.array(fcl);
        loopRa = np.array(R)
        LoopArea = np.array(Area[start:dataLength])

        # Data from Code
        #PkForce = getPeachKoehler(k)
        #pkClimb = np.array(PkForce[start:dataLength]*mu0_SI*b_SI)
        # Compute with taylor expansion
        #vClimb = -(2*np.pi*Va * (Dv*cv0 - Di*ci0) * pkClimb) / (b_SI*b_SI*k_B_J_K * T * np.log( 8*loopRa / r_disloc*3) )
        #ax3.plot( LoopArea, np.abs(vClimb), color='orange',label='Taylor Expansion Analytical Climb Velocity')

        # Compute without taylor expansion
        Const = 2*np.pi / ( b_SI*np.log(8*loopRa/r_disloc) ) / 1.35
        if i in [3,4,5]:
            # Interstitial Loop
            cv_eq = cv0*np.exp( - (analyticPK*Va) / (b_SI*k_B_J_K*T) )
            ci_eq = ci0*np.exp( (analyticPK*Va) / (b_SI*k_B_J_K*T) )
            totalClimbVelocity = Const*(  Dv*cv0 - Dv*cv_eq - Di*ci0 + Di*ci_eq )
            ax4.plot( loopRa/b_SI, np.abs(totalClimbVelocity)/v_dd2SI, color='k')
        else:
            # Vacancy Loop
            cv_eq = cv0*np.exp( (analyticPK*Va) / (b_SI*k_B_J_K*T) )
            ci_eq = ci0*np.exp( -(analyticPK*Va) / (b_SI*k_B_J_K*T) )
            totalClimbVelocity = Const*(  Dv*cv0 - Dv*cv_eq - Di*ci0 + Di*ci_eq )
            ax4.plot( loopRa/b_SI, np.abs(totalClimbVelocity)/v_dd2SI, color='k',label='Analytical Climb Velocities')
        
       
        

####################################################################
textfont = 24 #Use for x axis and y axis labels
axisfont = 20 #Use for anottations, xticks and yticks, legends
legendfont = 20


ax1.set(xlabel=r'Time [s]', ylabel=r'Individual Climb Velocity [m/s]');
ax1.grid(True, linestyle='dotted')
ax1.legend(fontsize=legendfont);
for item in ([ax1.xaxis.label, ax1.yaxis.label]): item.set_fontsize(textfont)
ax1.xaxis.offsetText.set_fontsize(legendfont)
ax1.yaxis.offsetText.set_fontsize(legendfont)
ax1.tick_params(axis = 'both', which = 'major', direction='in', bottom=True, left=True, top=True, right=True, labelsize = axisfont)
ax1.tick_params(axis = 'both', which = 'minor', direction='in', bottom=True, left=True, top=True, right=True, labelsize = axisfont)
ax1.set_xlim(0)
#ax1.set_ylim(0,4e-21)

# Custom legend entries combining both 'Vacancy' and 'Interstitial' markers side by side for each dose rate
legend_combined = [
    (Line2D([0], [0], marker='v', color='w', markerfacecolor='royalblue', markersize=10, linestyle='None'),
     Line2D([0], [0], marker='v', color='w', markerfacecolor='firebrick', markersize=10, linestyle='None')),
    
    (Line2D([0], [0], marker='o', color='w', markerfacecolor='royalblue', markersize=10, linestyle='None'),
     Line2D([0], [0], marker='o', color='w', markerfacecolor='firebrick', markersize=10, linestyle='None')),
    
    (Line2D([0], [0], marker='X', color='w', markerfacecolor='royalblue', markersize=10, linestyle='None'),
     Line2D([0], [0], marker='X', color='w', markerfacecolor='firebrick', markersize=10, linestyle='None'))
]
legend_lines = [
    Line2D([0], [0], color='royalblue', lw=2, label=r'Vacancy $\langle c \rangle$ Loop'),
    Line2D([0], [0], color='firebrick', lw=2, label=r'Interstitial $\langle a \rangle$ Loop')
    ,Line2D([0], [0], color='k', lw=2, label=r'Analytical Climb Velocities')
]

# Add the legends
legend1_ax3 = ax3.legend(handles=legend_lines, fontsize=legendfont, loc='lower left')
ax3.add_artist(legend1_ax3)  # Manually add the first legend
legend2_ax3 = ax3.legend(handles=legend_combined, labels=[r'$G_0$ = 0 dpa/s', r'$G_0$ = $10^{-7}$ dpa/s', r'$G_0$ = $10^{-5}$ dpa/s'],
                         handler_map={tuple: HandlerTuple(ndivide=None)}, fontsize=legendfont, loc='upper right')
legend1_ax4 = ax4.legend(handles=legend_lines, fontsize=legendfont, loc='upper left')
ax4.add_artist(legend1_ax4)
legend2_ax4 = ax4.legend(handles=legend_combined, labels=[r'$G_0$ = 0 dpa/s', r'$G_0$ = $10^{-7}$ dpa/s', r'$G_0$ = $10^{-5}$ dpa/s'],
                         handler_map={tuple: HandlerTuple(ndivide=None)}, fontsize=legendfont, loc='upper right')


ax3.set(xlabel=r'Time [$t/t^{\star}$]', ylabel=r'Loop Radius [$R/b$]');
ax3.grid(True, linestyle='dotted')
for item in ([ax3.xaxis.label, ax3.yaxis.label]): item.set_fontsize(textfont)
ax3.xaxis.offsetText.set_fontsize(legendfont)
ax3.yaxis.offsetText.set_fontsize(legendfont)
ax3.tick_params(axis = 'both', which = 'major', direction='in', bottom=True, left=True, top=True, right=True, labelsize = axisfont)
ax3.tick_params(axis = 'both', which = 'minor', direction='in', bottom=True, left=True, top=True, right=True, labelsize = axisfont)
ax3.set_xlim(0)
ax3.set_ylim(5)


ax4.invert_xaxis()
ax4.set(xlabel=r'Loop Radius [$R/b$]', ylabel=r'Net Climb Velocity [$v/cs$]');
ax4.grid(True, linestyle='dotted')
for item in ([ax4.xaxis.label, ax4.yaxis.label]): item.set_fontsize(textfont)
ax4.xaxis.offsetText.set_fontsize(legendfont)
ax4.yaxis.offsetText.set_fontsize(legendfont)
ax4.tick_params(axis = 'both', which = 'major', direction='in', bottom=True, left=True, top=True, right=True, labelsize = axisfont)
ax4.tick_params(axis = 'both', which = 'minor', direction='in', bottom=True, left=True, top=True, right=True, labelsize = axisfont)
ax4.set_xlim(122,5)
ax4.set_ylim(0,3e-21/v_dd2SI)

fig3.savefig('/Users/matthewmaron/Documents/MoDELib2-CD/Results/DiscreteGrowth/Figures/ValidationRadius.pdf', format='pdf', dpi=1500)
fig4.savefig('/Users/matthewmaron/Documents/MoDELib2-CD/Results/DiscreteGrowth/Figures/ValidationVelocity.pdf', format='pdf', dpi=1500)

plt.show()


