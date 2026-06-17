import sys
from FALC_Constants import *

sys.path.append("C:\\Users\\User\\Documents\\Documents\\University\\Master_SU\\Year_1\\IIB\\StellarAtm\\ComputerLab\\ComputerLab\\Code\\Exercice2\\")
from LoadFALC_Constants import falc
from ex2_9 import vertint, Planck
from ex2_3 import backward

from ex4_3 import fig4, ax1, line_center

#4.4 - Thermalisation depth
    # get the tau scale
tol = 1e-13
indline_center = np.where((falc_CaII.wavelength >= (line_center - tol)) & (falc_CaII.wavelength <= (line_center + tol))) 

tau_scale = np.array(vertint(falc_CaII.alpha_l[:,indline_center].flatten(), falc.z, c0 = 1e-10))

    #plot it onto ax1
ax2 = ax1.twiny()
ax2.set_xlim(ax1.get_xlim())
tauticks = [7, 5, 3, 1, 0, -1]
new_tauticks = backward(tauticks, tau_scale, falc.z/z_div)
ax2.set_xticks(new_tauticks)
ax2.set_xticklabels([str(i) for i in tauticks])
ax2.set_xlabel(r"Optical depth ($\log(\tau_\nu$))")

    #save the new figure
fig4.savefig(imagepath+"part_4TVzwtau.pdf", dpi=300, bbox_inches="tight")



#################################################################
    #Photon destruction probability
line_center = 3.934767e-7   #m
B_nu0 = Planck(line_center, falc.T, light, h, k_B)
C_ul = falc_CaII.c[:,1,0]
A_ul = 1.372191e8
B_ul = 2.104060e13
epsilon = C_ul / (C_ul + A_ul + B_ul*B_nu0)

fig5, ax3 = plt.subplots(1,1)

ax3.plot(falc.z/z_div, epsilon, color = "red", label="Photon Destruction probabilitiy")
ax3.plot((falc.z/z_div)[35:], 1e-8*tau_scale[35:]**(1/2), "--", color = "blue", linewidth = 1, label = r"$\tau^{1/2}$")
ax3.plot((falc.z/z_div)[35:], 1e-8*tau_scale[35:]**(1), "--", color = "green", linewidth = 1, label = r"$\tau^{1}$")
ax3.plot((falc.z/z_div)[35:], 1e-8*tau_scale[35:]**(2), "--", color = "orange", linewidth = 1, label = r"$\tau^{2}$")

ax3.set_xlabel("Height (km)")
ax3.set_ylabel("Photon destruction probability")
ax3.set_yscale("log")
ax3.set_ylim(1e-6, 1e0)
ax3.legend()
ax3.grid(alpha = 0.3)

ax4 = ax3.twiny()

ax4.set_xticks(new_tauticks)
ax4.set_xticklabels([str(i) for i in tauticks])
ax4.set_xlabel(r"Optical depth ($\log(\tau_\nu)$)")

fig5.savefig(imagepath+"part_4epsprobaVheightwtau.pdf", dpi=300, bbox_inches="tight")
