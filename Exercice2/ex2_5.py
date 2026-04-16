from Code.Exercice2.Atmosclass_constants import *
from Code.Exercice2.ex2_3 import ax2

#2.5 - The scale height
#Plot
    #calculate scale height :
g = 273   #m/s^2
mH = 1.67e-27   #Kg
me = 9.1e-31    #Kg
m_cstt = (mH+me)/2   #Kg
H_cstt = (k_B * falc.T)/(m_cstt * g)

    #now with the non-constant m:
nHtot = falc.nH.sum(axis = 1)
m_ncstt = (nHtot*mH + falc.ne*me)/(nHtot + falc.ne)
H_ncstt = (k_B * falc.T)/(m_ncstt * g)


    #plot
fig4, ax6 = plt.subplots(1,1)
ax6.plot(falc.z/z_div, H_cstt, color="black", label = "Constant mean particle mass")
ax6.plot(falc.z/z_div, H_ncstt, color="grey", label = "Non-constant mean particle mass")
ax6.legend()
ax6.grid(alpha=0.3)
ax6.set_yscale("log")
ax6.set_xlabel(r"Height ($\frac{km}{10^{3}}$)")
ax6.set_ylabel(r"Scale height ")
#What are the units??
ax6.set_title(r"Scale height (H) as a function of height (z)")


    #add the different regions positions:
ax6.fill_betweenx([1e5, 7e6], ax2.get_xlim()[0], 500, color="green", alpha=0.3)
ax6.fill_betweenx([1e5, 7e6], 500, 2125, color="blue", alpha=0.3)
ax6.fill_betweenx([1e5, 7e6], 2125, ax2.get_xlim()[1], color="red", alpha=0.3)

    #add their labels:
ax6.text(-90, 4e6, "Photosphere", color="green")
ax6.text(1000, 4e6, "Chromosphere", color="blue")
ax6.text(2150, 4e6, "TR", color="red")

fig4.savefig(imagepath+"part2_HVz.pdf", bbox_inches = "tight", dpi=300)