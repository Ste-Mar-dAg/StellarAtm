import matplotlib.pyplot as plt
from Exercice4.FALC_Constants import *

from Exercice2.LoadFALC_Constants import falc
from Exercice4.ex4_3 import SL_CaII
from Exercice4.ex4_4 import vertint

# 4.5 - The Eddington-Barbier approximation
    # Source function
        # Getting the source function at the heights where tau = 1
S_Lat1 = np.interp(falc_CaII.zt1, falc.z[::-1], SL_CaII[::-1])

        #plot
fig6, (ax1, ax2) = plt.subplots(1,2)

ax1.plot(falc_CaII.wavelength*lam_div, S_Lat1, color = "blue", label = "Source function")

    # Line profile 
        #plot
ax1.plot(falc_CaII.wavelength*lam_div, falc_CaII.I, color = "green", label = "Line profile")

ax1.set_xlabel("Wavelength (nm)")
ax1.set_ylabel(r"Intensity ($W m^{-2}sr^{-1}Hz^{-1}$)")
ax1.set_title("Line profile and source function of the CaII line")
ax1.legend()
ax1.grid(alpha=0.3)

    #Zoomed in
ax2.plot(falc_CaII.wavelength*lam_div, S_Lat1, color = "blue", label = "Source function")
ax2.plot(falc_CaII.wavelength*lam_div, falc_CaII.I, color = "green", label = "Line profile")

ax2.set_xlabel("Wavelength (nm)")
ax2.set_ylabel(r"Intensity ($W m^{-2}sr^{-1}Hz^{-1}$)")
ax2.set_title("Line profile and source function of the CaII line")
ax2.set_xlim(393.375, 393.575)
ax2.set_ylim(0,0.75e-8)
ax2.legend()
ax2.grid(alpha=0.3)


fig6.savefig(imagepath+"part_4SLandzt1Vlam.pdf", dpi=300, bbox_inches="tight")




########################################################################
    # Line source function and tau
fig7, ax3 = plt.subplots(1,1)

newtau_scale = np.array(vertint(falc_CaII.alpha_l[:,20].flatten(), falc.z, c0 = 1e-10))

mask = (newtau_scale > 0.1) & (newtau_scale < 3)
ax3.plot(newtau_scale[mask], SL_CaII[mask], color = "red", label = "Line source function")
ax3.set_xlabel("Optical depth")
ax3.set_ylabel(r"Source function ($W m^{-2}sr^{-1}Hz^{-1}$)")
ax3.set_title("Line source function VS optical depth at the line center")
ax3.grid(alpha=0.3)

fig7.savefig(imagepath+"part_4IVtau.pdf", dpi=300, bbox_inches="tight")