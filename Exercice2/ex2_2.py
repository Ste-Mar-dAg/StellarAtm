from Code.Exercice2.Atmosclass_constants import *

# 2.2 - Photon mean free imagepath
    # Extinction coefficient
def derivative(x,y):
    """For a given x and y array calculates the numerical derivative at each point. It calculates the last point as the negative derivative of the previous point (y_1 - y_2)/(x_1 - x_2) instead of (y_2-y_1)/(x_2-x_1)"""
    dydx = np.array([(y[i+1] - y[i])/(x[i+1] - x[i]) for i in range(0, len(x)-1)])
    np.insert(dydx, len(dydx), (y[-1] - y[-2])/(x[-1] - x[-2]))
    return dydx

a_nu = - derivative(falc.z, falc.t500)

    # Photon mean free imagepath
mfp = 1/a_nu    #definition

fig1, ax1 = plt.subplots(1,1)
ax1.plot(falc.z[:-1]/z_div, mfp, color = "red")
ax1.grid(alpha=0.3)
ax1.set_yscale("log")
ax1.set_xlabel("Height (km/$10^{3}$)")
ax1.set_ylabel(r"Mean free imagepath of $\lambda$ = 500 photons, $(\frac{km}{10^{3}})$")
ax1.set_title(r"Mean free imagepath of $\lambda$ = 500 photons as a function of height")

fig1.savefig(imagepath+"part2_mfpVz.pdf", bbox_inches = "tight", dpi = 300)
