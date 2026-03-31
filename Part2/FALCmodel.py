import pickle
import numpy as np
import matplotlib.pyplot as plt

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
ax.set_xlabel("Height (km)")
ax.set_ylabel(r"Optical depth at $\lambda = 500 nm$")
ax.set_title(r"Optical depth at $\lambda = 500 nm$ ($\tau_{500}$) as a function of height (z, km)")

# Equation describing the relationship between tau and z
# dtau_nu = alpha_nu*ds
#alpha = falc.t500/falc.z
#print(alpha)

#ax.plot(falc.z/10**3, alpha*(falc.z/10**3), "red")
fig.savefig("C:\\Users\\User\\Documents\\Documents\\University\\Master_SU\\Year_1\\IIB\\StellarAtm\\ComputerLab\\Plots\\part2_t500Vz.png", dpi = 300)

