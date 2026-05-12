from LoadFALC_Constants import *
from ex2_5 import mH, nHtot

#2.6 - Mass fraction of Hydrogen
#Ratio
ratio = (mH*nHtot)/falc.rho

   #plot
fig5, ax7 = plt.subplots(1,1)
ax7.plot(falc.z/z_div, ratio, color="lightblue")
ax7.grid(alpha=0.3)
ax7.set_yscale("log")
ax7.set_xlabel(r"Height (Km)")
ax7.set_ylabel(r"Ratio $\frac{m_Hn^{total}_H}{\rho}$")
ax7.set_title(r"Ratio $\frac{m_Hn^{total}_H}{\rho}$ as a function of height (z)")

fig5.savefig(imagepath+"part2_ratioVz.pdf", bbox_inches = "tight", dpi=300)


#Population density and electron density
fig6, ax8 = plt.subplots(1,1)

lstcolours = ["red", "green", 0, 0, 0, "blue"]
    #Hydrogen density
for i in (0,1,5):
    ax8.plot(falc.z/z_div, falc.nH[:,i], color = lstcolours[i], label=f'Pop level n={i+1}')

    #Electron density
ax8.plot(falc.z/z_div, falc.ne, color = "black", label = f"Electron density")

    #Add the regions
limsy1 = ax8.get_ylim()[0]
limsy2 = ax8.get_ylim()[1]
ax8.fill_betweenx([limsy1, limsy2], ax8.get_xlim()[0], 500, color="green", alpha=0.3)
ax8.fill_betweenx([limsy1, limsy2], 500, 2125, color="blue", alpha=0.3)
ax8.fill_betweenx([limsy1, limsy2], 2125, ax8.get_xlim()[1], color="red", alpha=0.3)

    #add their labels:
ax8.text(-90, 4e6, "Photosphere", color="green")
ax8.text(1000, 4e6, "Chromosphere", color="blue")
ax8.text(2150, 4e6, "TR", color="red")


ax8.set_yscale("log")
ax8.set_xlabel(r"Height (Km)")
ax8.set_ylabel(r"Population density ($m^{-3}$)", wrap=True)
ax8.set_title(r"Population density ($m^{-3}$) of different energy levels of Hydrogen and electron density as a function of height (Km)", wrap=True)
ax8.legend(bbox_to_anchor=(1.05, 0.75))
ax8.grid(alpha=0.5)

fig6.savefig(imagepath+"part2_poplevelrhoVz.pdf", bbox_inches = "tight", dpi=300)