import sys
import numpy as np
import matplotlib.pyplot as plt

sys.path.append("C:\\Users\\User\\Documents\\Documents\\University\\Master_SU\\Year_1\\IIB\\StellarAtm\\ComputerLab\\ComputerLab\\Code\\Exercice2")
from FALC_Constants import *
from LoadFALC_Constants import falc


# 4.3 - The source function
    # Inverse Planck law
def invplanck(lam, B, light, h, k_B):
    """Given a wavelength and an intensity, returns the temperature needed to obtain the
    intensity at that wavelength from Planck's function.
    lam : wavelength (m)
    I : intensity (W m^-2 sr^-1 Hz^-1)
    light : speed of light (m/s)
    h : Planck's constant (J*s)"""

    nu = light/lam
    log = np.log((2*h*(nu**3))/(B*(light**2)) + 1)
    T = (1/log) * ((h*nu)/k_B)
    return T

def S_L(lam, n, lstgs, light, h):
    """For a given wavelength and number density, returns the line source function in 
    frequency units for a two level atom with multiplicities lstgs.
    lam : wavelength (m)
    n : density (m^-3)
    lstgs : gs
    light : speed of light (m/s)
    h : Planck's constant (J*s)"""

    nu = light/lam
    S_L = ((2*h*(nu**3))/(light**2))*1/((n[:,0]/n[:,1])*(lstgs[1]/lstgs[0]) - 1)
    return S_L

def J(R_lu, B_lu):
    """Returns J_0 for a two level atom with Einstein coefficient B_lu and radiative 
    rate coefficients r.
    r : radiative rate coefficients (s^-1)
    B_lu : Einstein coefficients (s^-1*W^-1*m^2*sr*Hz)"""

    J_0 = (R_lu/B_lu)
    return J_0

        #plotting Planck from falc_CaII
            #get temperature from model (Planck)
fig4, ax1 = plt.subplots(1,1)

ax1.plot(falc.z/z_div, falc.T, color = "green", label="Planck's function")

        #plotting the temperature from a line source function for a 2-level CaII line 
        # at the line center
lstgs = [2, 4]
line_center = 3.934767e-7   #m
SL_CaII = S_L(line_center, falc_CaII.n, lstgs, light, h)
TfromSL = invplanck(line_center, SL_CaII, light, h, k_B)

            #plot
ax1.plot(falc.z/z_div, TfromSL, color = "red", label = "Source function CaII line")

        #plotting J at the line center for CaII
B_lu = 4.208120e13  #s^-1*W^-1*m^2*sr*Hz
J0 = J(falc_CaII.r[:,0,1], B_lu)
invJ0 = invplanck(line_center, J0, light, h, k_B)
        
        #plot
ax1.plot(falc.z/z_div, invJ0, "--", color = "blue", label = r"Mean intensity")

ax1.set_xlabel("Height (km)")
ax1.set_ylabel("Temperature (K)")
ax1.set_ylim(1000, 11000)
ax1.legend()
ax1.grid(alpha=0.3)


fig4.savefig(imagepath+"part_4TVz.pdf", dpi=300, bbox_inches="tight")
