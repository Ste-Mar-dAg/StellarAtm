from Code.Exercice2.Atmosclass_constants import *

# 2.3 - The Temperature
def backward(x, y, z):
    """For a given y and z, returns the interpolated values of the log10 of y and z at x."""
    new_x = np.interp(x, np.log10(y), z)
    return new_x

    # Plot the temperature versus z and tau_500
fig2, ax2 = plt.subplots(1,1)

    #line and first axis
ax2.plot(falc.z/z_div, falc.T, color = "black")
ax2.grid(alpha=0.3)
ax2.set_yscale("log")
ax2.set_xlabel(r"Height ($\frac{km}{10^{3}}$)")
ax2.set_ylabel("Temperature (K)")
ax2.set_title(r"Temperature (K) as a function of height ($\frac{Km}{10^{3}}$) and log optical depth at 500 nm")

    #second axis
ax3 = ax2.twiny()
ax3.set_xlim(ax2.get_xlim())
        #set up the axis to match with the first one
tauticks = [2, 0, -2, -4, -6, -8]
new_tauticks = backward(tauticks, falc.t500, (falc.z/z_div))

        #plot
ax3.set_xticks(new_tauticks)
ax3.set_xticklabels([str(i) for i in tauticks])
ax3.set_xlabel(r"Optical depth at $\lambda$ = 500 nm, log($\tau_{500}$)")


    #add the different regions positions:
ax2.fill_betweenx([4e3, 1e5], ax2.get_xlim()[0], 500, color="green", alpha=0.3)
ax2.fill_betweenx([4e3, 1e5], 500, 2125, color="blue", alpha=0.3)
ax2.fill_betweenx([4e3, 1e5], 2125, ax2.get_xlim()[1], color="red", alpha=0.3)

    #add their labels:
ax2.text(-75, 7e4, "Photosphere", color="green")
ax2.text(1000, 7e4, "Chromosphere", color="blue")
ax2.text(2150, 7e4, "TR", color="red")

fig2.savefig(imagepath+"part2_TVzett500.pdf", bbox_inches = "tight", dpi = 300)
