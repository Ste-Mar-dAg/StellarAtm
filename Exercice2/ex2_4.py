from Code.Exercice2.Atmosclass_constants import *
from Code.Exercice2.ex2_3 import backward, ax2

# 2.4 - The Mass Density
#Plot
fig3, ax4 = plt.subplots(1,1)

    #line and first axis
ax4.plot(falc.z/z_div, falc.rho, color = "black")
ax4.grid(alpha = 0.3)
ax4.set_yscale("log")
ax4.set_xlabel(r"Height ($\frac{km}{10^{3}}$)")
ax4.set_ylabel(r"Mass density (kg/$m^{3}$)")
ax4.set_title(r"Mass density (kg/$m^{3}$) as a function of height ($\frac{Km}{10^{3}}$) and log optical depth at 500 nm")

    #second axis
ax5 = ax4.twiny()
ax5.set_xlim(ax4.get_xlim())
        #set up the axis to match with the first one
tauticks = [2, 0, -2, -4, -6, -8]
new_tauticks = backward(tauticks, falc.t500, (falc.z/z_div))

        #plot
ax5.set_xticks(new_tauticks)
ax5.set_xticklabels([str(i) for i in tauticks])
ax5.set_xlabel(r"Optical depth at $\lambda$ = 500 nm, log($\tau_{500}$)")


    #add the different regions positions:
ax4.fill_betweenx([3e-11, 3e-4], ax2.get_xlim()[0], 500, color="green", alpha=0.3)
ax4.fill_betweenx([3e-11, 3e-4], 500, 2125, color="blue", alpha=0.3)
ax4.fill_betweenx([3e-11, 3e-4], 2125, ax2.get_xlim()[1], color="red", alpha=0.3)

    #add their labels:
ax4.text(-90, 1e-9, "Photosphere", color="green")
ax4.text(1000, 1e-4, "Chromosphere", color="blue")
ax4.text(2150, 1e-4, "TR", color="red")

fig3.savefig(imagepath+"part2_rhoVzett500.pdf", bbox_inches = "tight", dpi = 300)


#Factor between 0 and 2000 km
rho_0 = falc.rho[falc.z <= 0][-1]
rho_2000 = falc.rho[falc.z >= 2000][0]
factor = rho_0/rho_2000
print(rho_0, rho_2000, factor)
