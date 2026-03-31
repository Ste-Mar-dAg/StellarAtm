import pickle
import numpy as np
import matplotlib.pyplot as plt

# Set up path to save figures to
path = "C:\\Users\\User\\Documents\\Documents\\University\\Master_SU\\Year_1\\IIB\\StellarAtm\\ComputerLab\\Report\\images\\"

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

###########################################




# 2.1 - The continuum optical depth scale 
    # Pull the data and pull it into the class
inputfile = open("C:\\Users\\User\\Documents\\Documents\\University\\Master_SU\\Year_1\\IIB\\StellarAtm\\ComputerLab\\Models\\AS7017-FALC-atmosphere.pkl", "rb")
falc = pickle.load(inputfile)
inputfile.close()

    # Plot t500 (optical depth at 500nm) versus z (height)
fig, ax = plt.subplots(1,1)
ax.plot(falc.z/10**3, falc.t500)
ax.set_yscale("log")
ax.set_xlabel(r"Height $(\frac{km}{10^{-3}})$")
ax.set_ylabel(r"Optical depth at $\lambda = 500 nm$")
ax.set_title(r"Optical depth at $\lambda = 500 nm$ ($\tau_{500}$) as a function of height (z, km)")

fig.savefig(path+"part2_t500Vz.png", dpi = 300)


    # Height at which tau_500 = 1
tau_1 = np.interp(1, falc.z, falc.t500)
print(f"z = {tau_1}")


###########################################




# 2.2 - Photon mean free path
    # Extinction coefficient
def derivative(x,y):
    """For a given x and y array calculates the numerical derivative at each point. It calculates the last point as the negative derivative of the previous point (y_1 - y_2)/(x_1 - x_2) instead of (y_2-y_1)/(x_2-x_1)"""
    dydx = np.array([(y[i+1] - y[i])/(x[i+1] - x[i]) for i in range(0, len(x)-1)])
    np.insert(dydx, len(dydx), (y[-1] - y[-2])/(x[-1] - x[-2]))
    return dydx

a_nu = - derivative(falc.z, falc.t500)

    # Photon mean free path
mfp = 1/a_nu    #definition

fig1, ax1 = plt.subplots(1,1)
ax1.plot(falc.z[:-1]/10**3, mfp, color = "red")
ax1.set_yscale("log")
ax1.set_xlabel("Height (km/$10^{-3}$)")
ax1.set_ylabel(r"Mean free path of $\lambda$ = 500 photons, $(\frac{km}{10^{-3}})$")
ax1.set_title(r"Mean free path of $\lambda$ = 500 photons as a function of height")

fig1.savefig(path+"part2_mfpVz.png", dpi = 300)


###########################################




# 2.3 - The Temperature
def backward(x, y, z):
    """For a given y and z, returns the interpolated values of the log10 of y and z at x."""
    new_x = np.interp(x, np.log10(y), z)
    return new_x

    # Plot the temperature versus z and tau_500
fig2, ax2 = plt.subplots(1,1)

    #line and first axis
ax2.plot(falc.z/10**3, falc.T, color = "black")
ax2.set_yscale("log")
ax2.set_xlabel(r"Height ($\frac{km}{10^{-3}}$)")
ax2.set_ylabel("Temperature (K)")
ax2.set_title(r"Temperature (K) as a function of height ($\frac{Km}{10^{3}}$) and log optical depth at 500 nm")

    #second axis
ax3 = ax2.twiny()
ax3.set_xlim(ax2.get_xlim())
        #set up the axis to match with the first one
tauticks = [2, 0, -2, -4, -6, -8]
new_tauticks = backward(tauticks, falc.t500, (falc.z/10**3))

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

fig2.savefig(path+"part2_TVzett500.png", dpi = 300)


###########################################




# 2.4 - The Mass Density

fig3, ax4 = plt.subplots(1,1)

    #line and first axis
ax4.plot(falc.z/10**3, falc.rho, color = "black")
ax4.set_yscale("log")
ax4.set_xlabel(r"Height ($\frac{km}{10^{-3}}$)")
ax4.set_ylabel(r"Mass density (kg/$m^{-3}$)")
ax4.set_title(r"Mass density (kg/$m^{-3}$) as a function of height ($\frac{Km}{10^{3}}$) and log optical depth at 500 nm")

    #second axis
ax5 = ax4.twiny()
ax5.set_xlim(ax4.get_xlim())
        #set up the axis to match with the first one
tauticks = [2, 0, -2, -4, -6, -8]
new_tauticks = backward(tauticks, falc.t500, (falc.z/10**3))

        #plot
ax5.set_xticks(new_tauticks)
ax5.set_xticklabels([str(i) for i in tauticks])
ax5.set_xlabel(r"Optical depth at $\lambda$ = 500 nm, log($\tau_{500}$)")


    #add the different regions positions:
ax4.fill_betweenx([3e-11, 3e-4], ax2.get_xlim()[0], 500, color="green", alpha=0.3)
ax4.fill_betweenx([3e-11, 3e-4], 500, 2125, color="blue", alpha=0.3)
ax4.fill_betweenx([3e-11, 3e-4], 2125, ax2.get_xlim()[1], color="red", alpha=0.3)

    #add their labels:
ax4.text(-75, 1e-9, "Photosphere", color="green")
ax4.text(1000, 1e-4, "Chromosphere", color="blue")
ax4.text(2150, 1e-4, "TR", color="red")

fig3.savefig(path+"part2_rhoVzett500.png", dpi = 300)


