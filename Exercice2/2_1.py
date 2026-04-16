from Code.Exercice2.Atmosclass_constants import *

# 2.1 - The continuum optical depth scale 
    # Plot t500 (optical depth at 500nm) versus z (height)
fig, ax = plt.subplots(1,1)
ax.plot(falc.z/z_div, falc.t500)
ax.grid(alpha=0.3)
ax.set_yscale("log")
ax.set_xlabel(r"Height $(\frac{km}{10^{3}})$")
ax.set_ylabel(r"Optical depth at $\lambda = 500 nm$")
ax.set_title(r"Optical depth at $\lambda = 500 nm$ ($\tau_{500}$) as a function of height (z, km)")

fig.savefig(path+"part2_t500Vz.pdf", bbox_inches = "tight", dpi = 300)

    # Height at which tau_500 = 1
tau_1 = np.interp(1, falc.z, falc.t500)
print(f"z = {tau_1}")