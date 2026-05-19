from FALC_Constants import *
import matplotlib.pyplot as plt


# 4.2 - The line profile and optical depth = 1 height
    # Full plot
fig, ax1 = plt.subplots(1,1)
ax1.plot(falc_CaII.wavelength*lam_div, falc_CaII.I, color = "red", label="Intensity")
ax1.set_xlabel("Wavelength (nm)")
ax1.set_ylabel(r"Intensity ($W m^{-2}sr^{-1}Hz^{-1}$)")
ax1.set_title(r"Intensity (left) and height at which $\tau_\nu = 1$ (right) versus wavelength")
ax1.grid(alpha=0.3)
ax1.legend(loc="center right")

ax2 = ax1.twinx()
ax2.plot(falc_CaII.wavelength*lam_div, falc_CaII.zt1/z_div, color = "blue", label=r"$z(\tau_\nu=1)$")
ax2.set_ylabel(r"Height at which $\tau_\nu = 1$ (Km)")
ax2.legend(loc="center left")

fig.savefig(imagepath+"part4_Iandzt1Vlam.pdf", dpi=300, bbox_inches="tight")



#####################################################################
    # Zoomed in
x_lim = (393.375, 393.575)
fig2, ax3 = plt.subplots(1,1)
ax3.plot(falc_CaII.wavelength*lam_div, falc_CaII.I, color = "red", label="Intensity")
ax3.set_xlabel("Wavelength (nm)")
ax3.set_ylabel(r"Intensity ($W m^{-2}sr^{-1}Hz^{-1}$)")
ax3.set_title(r"Intensity (left) and height at which $\tau_\nu = 1$ (right) versus wavelength")
ax3.grid(alpha=0.3)
ax3.legend(loc="center right")
ax3.set_xlim(x_lim)

ax4 = ax3.twinx()
ax4.plot(falc_CaII.wavelength*lam_div, falc_CaII.zt1/z_div, color = "blue", label=r"$z(\tau_\nu=1)$")
ax4.set_ylabel(r"Height at which $\tau_\nu = 1$ (Km)")
ax4.legend(loc="center left")
ax4.set_xlim(x_lim)

fig2.savefig(imagepath+"part4_Iandzt1Vlamzoomed.pdf", dpi=300, bbox_inches="tight")




#####################################################################
    #Zoomed in on the same plot

fig3, (ax5, ax7) = plt.subplots(1, 2, sharey = True)

        #no zoom
ax5.plot(falc_CaII.wavelength*lam_div, falc_CaII.I, color = "red", label="Intensity")
ax5.set_xlabel("Wavelength (nm)")
ax5.set_ylabel(r"Intensity ($W m^{-2}sr^{-1}Hz^{-1}$)")
ax5.grid(alpha=0.3)

ax6 = ax5.twinx()
ax6.plot(falc_CaII.wavelength*lam_div, falc_CaII.zt1/z_div, color = "blue", label=r"$z(\tau_\nu=1)$")
ax6.get_yaxis().set_ticklabels([])

        #zoom
ax7.plot(falc_CaII.wavelength*lam_div, falc_CaII.I, color = "red", label="Intensity")
ax7.set_xlabel("Wavelength (nm)")
ax7.grid(alpha=0.3)
ax7.legend(loc="upper right", borderpad=0.1)
ax7.set_xlim(x_lim)

ax8 = ax7.twinx()
ax8.plot(falc_CaII.wavelength*lam_div, falc_CaII.zt1/z_div, color = "blue", label=r"$z(\tau_\nu=1)$")
ax8.set_ylabel(r"Height at which $\tau_\nu = 1$ (Km)")
ax8.legend(loc="upper left", borderpad=0.1)
ax8.set_xlim(x_lim)


fig3.tight_layout()
fig3.savefig(imagepath+"part4_Iandzt1Vlamzoomedoneplot.pdf", dpi=300, bbox_inches="tight")