import pickle
import numpy as np
import matplotlib.pyplot as plt


# The continuum optical depth scale 
class Atmos :
    """Define a class to store the FALC model data"""
    def __init__(self) :
        z = None
        T = None
        rho = None
        ne = None   
        nH = None
        vturb = None
        t500 = None

    # Pull the data and pull it into the class
inputfile = open("C:\\Users\\User\\Documents\\Documents\\University\\Master_SU\\Year_1\\IIB\\StellarAtm\\ComputerLab\\Models\\AS7017-FALC-atmosphere.pkl", "rb")
falc = pickle.load(inputfile)
inputfile.close()

    # Plot t500 (optical depth at 500nm) versus z (height)
fig, ax = plt.subplots(1,1)
ax.plot(falc.z/10**3, falc.t500)
ax.set_yscale("log")
ax.set_xlabel(r"Height $(\frac{km}{10^{-3}})$")
ax.set_ylabel(r"Optical depth at $\lambda = 500 nm$, log scale")
ax.set_title(r"Optical depth at $\lambda = 500 nm$ ($\tau_{500}$) as a function of height (z, km)")

fig.savefig("C:\\Users\\User\\Documents\\Documents\\University\\Master_SU\\Year_1\\IIB\\StellarAtm\\ComputerLab\\Report\\images\\part2_t500Vz.png", dpi = 300)


    # Height at which tau_500 = 1
tau_1 = np.interp(1, falc.z, falc.t500)
print(f"z = {tau_1}")


# Photon mean free path
    # Extinction coefficient
def derivative(x,y):
    """For a given x and y array calculates the numerical derivative at each point. It calculates the last point as the negative derivative of the previous point (y_1 - y_2)/(x_1 - x_2) instead of (y_2-y_1)/(x_2-x_1)"""
    dydx = np.array([(y[i+1] - y[i])/(x[i+1] - x[i]) for i in range(0, len(x)-1)])
    np.insert(dydx, len(dydx), (y[-1] - y[-2])/(x[-1] - x[-2]))
    return dydx

a_nu = - derivative(falc.z, falc.t500)

    # Photon mean free path
mfp = 1/a_nu

fig1, ax1 = plt.subplots(1,1)
ax1.plot(falc.z[:-1]/10**3, mfp, color = "blue")
ax1.set_yscale("log")
ax1.set_xlabel("Height (km/$10^{-3}$)")
ax1.set_ylabel(r"Mean free path of $\lambda$ = 500 photons, $\log(\frac{km}{10^{-3}})$")
ax1.set_title(r"Mean free path of $\lambda$ = 500 photons as a function of height")

fig1.savefig("C:\\Users\\User\\Documents\\Documents\\University\\Master_SU\\Year_1\\IIB\\StellarAtm\\ComputerLab\\Report\\images\\part2_mfpVz.png", dpi = 300)

