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

    
x1, y1 = data_from_file(['/Users/matthewmaron/Documents/MoDELib2/Results/DiscreteGrowth/MoDELib2/ValidationLinePlots/NoInteractions_Isotropic/aAxis_CD_v.txt'])
x2, y2 = data_from_file(['/Users/matthewmaron/Documents/MoDELib2/Results/DiscreteGrowth/MoDELib2/ValidationLinePlots/NoInteractions_Isotropic/aAxis_DD_v.txt'])
x3, y3 = data_from_file(['/Users/matthewmaron/Documents/MoDELib2/Results/DiscreteGrowth/MoDELib2/ValidationLinePlots/NoInteractions_Isotropic/aAxis_CD_DD_v.txt'])
x4, y4 = data_from_file(['/Users/matthewmaron/Documents/MoDELib2/Results/DiscreteGrowth/MoDELib2/ValidationLinePlots/NoInteractions_Anisotropic/aAxis_CD_v.txt'])
x5, y5 = data_from_file(['/Users/matthewmaron/Documents/MoDELib2/Results/DiscreteGrowth/MoDELib2/ValidationLinePlots/NoInteractions_Anisotropic/aAxis_DD_v.txt'])
x6, y6 = data_from_file(['/Users/matthewmaron/Documents/MoDELib2/Results/DiscreteGrowth/MoDELib2/ValidationLinePlots/NoInteractions_Anisotropic/aAxis_CD_DD_v.txt'])


fig, ax = plt.subplots(figsize=(14, 10))
ax.plot(np.array(x1) * 0.3233e-9 * 1e6, y1, label="Irradiation $\Tilde{c}$ (Isotropic)", color='#1ABC9C')
ax.plot(np.array(x2) * 0.3233e-9 * 1e6, y2, label="Dislocation $c^{\infty}$ (Isotropic)", color='#F88379')
ax.plot(np.array(x3) * 0.3233e-9 * 1e6, y3, label="Total (Isotropic)", color='k')
ax.plot(np.array(x4) * 0.3233e-9 * 1e6, y4, label="Irradiation $\Tilde{c}$ (Anisotropic)", color='#16A085',linestyle="--")
ax.plot(np.array(x5) * 0.3233e-9 * 1e6, y5, label="Dislocation $c^{\infty}$ (Anisotropic)", color='#FA8072',linestyle="--")
ax.plot(np.array(x6) * 0.3233e-9 * 1e6, y6, label="Total (Anisotropic)", color='k',linestyle="--")

textfont = 30 #Use for x axis and y axis labels
axisfont = 30 #Use for anottations, xticks and yticks, legends
legendfont = 22

ax.set_ylabel('Vacancy Concentration', fontsize = textfont)
ax.set_xlabel(r'Position along $\langle a \rangle$ axis [$\mu$m]', fontsize = textfont)
ax.legend(fontsize=legendfont)
ax.set_xlim(-0.5, 0.5)
ax.xaxis.offsetText.set_fontsize(legendfont)
ax.yaxis.offsetText.set_fontsize(legendfont)
ax.tick_params(axis = 'both', which = 'major', direction='in', bottom=True, left=True, top=True, right=True, labelsize = axisfont)
ax.tick_params(axis = 'both', which = 'minor', direction='in', bottom=True, left=True, top=True, right=True, labelsize = axisfont)
plt.grid(True, linestyle='dotted')

plt.savefig('/Users/matthewmaron/Documents/MoDELib2/Results/DiscreteGrowth/Figures/LinePlots/aAxis_NoInteractions_Vacancies.pdf', format='pdf', dpi=1500)
plt.show()
