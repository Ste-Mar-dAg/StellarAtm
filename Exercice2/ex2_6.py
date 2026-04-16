from Code.Exercice2.Atmosclass_constants import *
from Code.Exercice2.ex2_5 import mH, nHtot

#2.6 - Mass fraction of Hydrogen
#Ratio
ratio = (mH*nHtot)/falc.rho

   #plot
fig5, ax7 = plt.subplots(1,1)
ax7.plot(falc.z/z_div, ratio, color="lightblue")
ax7.grid(alpha=0.3)
ax7.set_yscale("log")
ax7.set_xlabel(r"Height ($\frac{km}{10^{3}}$)")
ax7.set_ylabel(r"Ratio $\frac{m_Hn^{total}_H}{\rho}$")
ax7.set_title(r"Ratio $\frac{m_Hn^{total}_H}{\rho}$ as a function of height (z)")

fig5.savefig(imagepath+"part2_ratioVz.pdf", bbox_inches = "tight", dpi=300)


#Population density and electron density
fig6, ax8 = plt.subplots(1,1)

    #Hydrogen density
for i in (0,1,5):
    ax8.plot(falc.z/z_div, falc.nH[:,i], label=f'Pop level n={i+1}')

    #Electron density
ax8.plot(falc.z/z_div, falc.ne, label = f"Electron density")
ax8.set_yscale("log")
ax8.set_xlabel(r"Height ($\frac{km}{10^{3}}$)")
ax8.set_ylabel(r"Population density at different levels $m^{-3}$ and electron density")
ax8.set_title(r"Population density of different energy levels of Hydrogen and electron density as a function of height ($\frac{km}{10^3}$)")
ax8.legend()

fig6.savefig(imagepath+"part2_poplevelrhoVz.pdf", bbox_inches = "tight", dpi=300)