import numpy as np
import math
import numpy as np
import matplotlib.pyplot as plt
plt.rc('text', usetex=True)
plt.rc('font', family='Times New Roman')
plt.rcParams['text.latex.preamble'] = r'\usepackage{amsmath}'



def data_from_file(filenames):
    for filename in filenames:
        data = []
        with open(filename, 'r') as file:
            for line in file:
                parts = line.split()
                if len(parts) >= 2:
                    x = float(parts[0])
                    y = float(parts[1])
                    data.append((x, y))
        x_vals, y_vals = zip(*data)
    return x_vals, y_vals


def find_y1_at_min_y2(x1, y1, x2, y2):
    min_DD_index = np.argmin(y2)  # Find the index of the smallest y2
    min_DD_val = y2[min_DD_index]
    min_DD_loc = x2[min_DD_index] * 0.3233e-9 * 1e6
    corresponding_CD_value = y1[min_DD_index]
    corresponding_CD_loc = x1[min_DD_index] * 0.3233e-9 * 1e6
    print(f"The smallest DD value is {min_DD_val} at index {min_DD_index} located at {min_DD_loc}.")
    print(f"The corresponding CD value is {corresponding_CD_value} located at {corresponding_CD_loc}.")
    return corresponding_CD_value
    

def main():
    x1, y1 = data_from_file(['/Users/matthewmaron/Documents/MoDELib2/Results/DiscreteGrowth/MoDELib2/ValidationLinePlots/Interactions_Anisotropic/aAxis_CD_v.txt'])
    x2, y2 = data_from_file(['/Users/matthewmaron/Documents/MoDELib2/Results/DiscreteGrowth/MoDELib2/ValidationLinePlots/Interactions_Anisotropic/aAxis_DD_v.txt'])
    x3, y3 = data_from_file(['/Users/matthewmaron/Documents/MoDELib2/Results/DiscreteGrowth/MoDELib2/ValidationLinePlots/Interactions_Anisotropic/aAxis_CD_DD_v.txt'])
    x4, y4 = data_from_file(['/Users/matthewmaron/Documents/MoDELib2/Results/DiscreteGrowth/MoDELib2/ValidationLinePlots/Interactions_Anisotropic/aAxis_CD_i.txt'])
    x5, y5 = data_from_file(['/Users/matthewmaron/Documents/MoDELib2/Results/DiscreteGrowth/MoDELib2/ValidationLinePlots/Interactions_Anisotropic/aAxis_DD_i.txt'])
    x6, y6 = data_from_file(['/Users/matthewmaron/Documents/MoDELib2/Results/DiscreteGrowth/MoDELib2/ValidationLinePlots/Interactions_Anisotropic/aAxis_CD_DD_i.txt'])

    # Find c_tilde at the dislocation line
    c_tilde_v = find_y1_at_min_y2(x1, y1, x2, y2)
    c_tilde_i = find_y1_at_min_y2(x4, y4, x5, y5)
    print("c_tilde_v= ", c_tilde_v)
    print("c_tilde_i= ", c_tilde_i)

    #Equilibrium (from DDaux)
    c_v_eq = 6.295418141380729e-15
    c_i_eq = 4.362840085396510e-28
    # Constants
    k_B_eV_K = 8.617333262e-5 # [eV/K]
    T = 553 # [K]
    Dv_0 = 4.9639e-10
    Di_0 = 8.1882e-10
    
    axis = 'a'
    isotropic = 0
    if axis == 'a':
        if isotropic==1:
            Em_v = 0.9
            Em_i = 0.09
            Dv =  Dv_0 * math.exp( -Em_v / k_B_eV_K / T )
            Di =  Di_0 * math.exp( -Em_i / k_B_eV_K / T )
        elif isotropic==0:
            Em_v = 0.9
            Em_i = 0.056
            Dv =  Dv_0 * math.exp( -Em_v / k_B_eV_K / T )
            Di =  Di_0 * math.exp( -Em_i / k_B_eV_K / T )
    elif axis =='c':
        if isotropic==1:
            Em_v = 0.9
            Em_i = 0.09
            Dv =  Dv_0 * math.exp( -Em_v / k_B_eV_K / T )
            Di =  Di_0 * math.exp( -Em_i / k_B_eV_K / T )
        elif isotropic==0:
            Em_v = 0.9
            Em_i = 0.158
            Dv =  Dv_0 * math.exp( -Em_v / k_B_eV_K / T )
            Di =  Di_0 * math.exp( -Em_i / k_B_eV_K / T )

    print("Dv= ", Dv)
    print("Di= ", Di)
    print("Dv*c_tilde_v", Dv*c_tilde_v)
    print("Di*c_tilde_i", Di*c_tilde_i)
    print("Dv*c_eq_v", Dv*c_v_eq)
    print("Di*c_eq_i", Di*c_i_eq)
    
    tilde_diff = Dv*c_tilde_v - Di*c_tilde_i
    disloc_diff = Dv*c_v_eq - Di*c_i_eq
    
    print(" Difference in D*c_tilde: ", tilde_diff)
    print(" Difference in D*c_eq: ", disloc_diff)
    print(" Ratio of the difference: ", tilde_diff/disloc_diff)

    
if __name__ == "__main__":
    main()


#    # Material Constants
#    b_SI = 0.3233e-9 # [m]
#    mu0_SI = 33e9 # [Pa]
#    nu = 0.34 # [-]
#    ca = np.sqrt(8 / 3)
#    Va = (((np.sqrt(3) * 3 / 2) * (ca) * b_SI ** 3) / 6) # [m^3]  #*10?? **27 # nm^3
#    print('Volume of one atom [nm^3]',Va)
#    SM = np.array([[1, 0.5, 0],[0, 0.5*np.sqrt(3), 0],[0, 0, np.sqrt(8/3)]])
#    det_SM = np.linalg.det(SM)*(b_SI**3)
#    Va=det_SM/2
#    print('Volume of one atom [nm^3]',det_SM/2)
#    # Constants
#    k_B_eV_K = 8.617333262e-5 # [eV/K]
#    k_B_J_K = 1.3806452e-23 #[J/K]
#    # Simulation Constants
#    T = 553 # [K]
#    R = 10e-9 # [m]
#    r_disloc = 2*b_SI # [m]
#    # peach koehler force
#    fcl = (mu0_SI*b_SI*b_SI) *  ( math.log( 8*R / r_disloc) - 1 ) / ( 4 * math.pi * (1 - nu) * R )
#    # Thermal Concentrations
#    Ef_v = 1.5 # [eV]
#    Ef_i = 3.0 # [eV]
#    cv0 = math.exp( -Ef_v / k_B_eV_K / T ) # [-]
#    ci0 = math.exp( -Ef_i / k_B_eV_K / T ) # [-]
#    print('Cv0: ',cv0)
#    print('Ci0: ',ci0)
#    #Vector Burgers
#    b_vec = np.array([b_SI, 0, 0]) # [-]
#    # Tangent vector from ddAux... Not unit vectors???
#    rl_a_code = np.array([0.000000000000000e+00, -8.715574274757663e-02, -9.961946980917527e-01]) # [-]
#    rl_c_code = np.array([0.000000000000000e+00, -9.961946980917527e-01,  8.715574274757663e-02]) # [-]
#    # Normalize
#    rl_a= rl_a_code / np.sqrt( np.dot(rl_a_code,rl_a_code ))
#    rl_c= rl_c_code / np.sqrt( np.dot(rl_c_code,rl_c_code ))
#    # peach koehler from ddAux
#    pk_a = np.array([-3.051385105296658e-10,  1.891419389138240e-02, -1.654777545225682e-03])*mu0_SI*b_SI # [-]
#    pk_c = np.array([-2.868748681468916e-10,  1.654777662179275e-03,  1.891419522816808e-02])*mu0_SI*b_SI # [-]
#    print('pk in a axis: ',pk_a)
#    print('pk in c axis: ',pk_c)
#    # Equilibrium Vacancy Concentrations
#    ceq_va = cv0*np.exp(  Va* -np.dot(pk_a, np.cross(b_vec,rl_a)) /  k_B_J_K / T / 1.05 / b_SI**2  )
#    ceq_vc = cv0*np.exp(  Va* np.dot(pk_c, np.cross(b_vec,rl_c)) /  k_B_J_K / T / 1.05 / b_SI**2  )
#    print('Ceq Vacancies in a axis: ',ceq_va)
#    print('Ceq Vacancies in c axis: ',ceq_vc)
#    # Equilibrium Interstitial Concentrations
#    ceq_ia = ci0*np.exp(- Va* np.dot(pk_a, np.cross(b_vec,rl_a)) /  k_B_J_K / T / 1.05 / b_SI**2  )
#    ceq_ic = ci0*np.exp(- Va* -np.dot(pk_c, np.cross(b_vec,rl_c)) /  k_B_J_K / T / 1.05 / b_SI**2  )
#    print('Ceq Interstitials in a axis: ',ceq_ia)
#    print('Ceq Interstitials in c axis: ',ceq_ic)
    
