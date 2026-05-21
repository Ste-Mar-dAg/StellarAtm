from LoadFALC_Constants import *
from ex2_7 import *


# 2.8 - LTE versus non-LTE hydrogen populations
    #get the LTE populations from 2.7
LTEHpop = getLTEpopulations(falc, nHtot, lstg, lstE, k_B, me, h)

    #plot
fig7, ax9 = plt.subplots(1,1)

        #Hydrogen density
lstcolours = ["blue", "red"]

lineshape = ["-", "--"]

#check the colours/legend here
c=0
d = [0,5]
for i in d:
    ax9.plot(falc.z/z_div, falc.nH[:,i], lineshape[0], linewidth = 1, color = lstcolours[c], label=f'Pop level n={i+1}, non-LTE')
    ax9.plot(falc.z/z_div, LTEHpop[i], lineshape[1], linewidth = 1, color = lstcolours[c], label=f'Pop level n={i+1}, LTE')
    c+=1

        #Electron density
ax9.plot(falc.z/z_div, falc.ne, linewidth = 1, color="black", label = f"Electron density")

        #Add the regions
limsy1 = ax9.get_ylim()[0]
limsy2 = ax9.get_ylim()[1]
ax9.fill_betweenx([limsy1, limsy2], ax9.get_xlim()[0], 500, color="green", alpha=0.3)
ax9.fill_betweenx([limsy1, limsy2], 500, 2125, color="blue", alpha=0.3)
ax9.fill_betweenx([limsy1, limsy2], 2125, ax9.get_xlim()[1], color="red", alpha=0.3)

    #add their labels:
ax9.text(-90, 1e13, "Photosphere", color="green")
ax9.text(1000, 1e13, "Chromosphere", color="blue")
ax9.text(2150, 1e13, "TR", color="red")


ax9.set_yscale("log")
ax9.set_xlabel(r"Height (Km)")
ax9.set_ylabel(r"Population density ($m^{-3}$)", wrap=True)
ax9.set_title(r"Population density ($m^{-3}$) of different energy levels of Hydrogen and electron density as a function of height (Km) within LTE and non-LTE", wrap=True)
ax9.legend(bbox_to_anchor=(1.05, 0.75))
ax9.grid(alpha=0.5)

fig7.savefig(imagepath+"part2_poplevelrhoLTEnonLTEVz.pdf", bbox_inches = "tight", dpi=300)