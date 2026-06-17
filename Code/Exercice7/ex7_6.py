import sys
import numpy as np

import matplotlib.pyplot as plt

sys.path.append("C:\\Users\\User\\Documents\\Documents\\University\\Master_SU\\Year_1\\IIB\\StellarAtm\\ComputerLab\\ComputerLab\\Code\\Exercice6")
sys.path.append("C:\\Users\\User\\Documents\\Documents\\University\\Master_SU\\Year_1\\IIB\\StellarAtm\\ComputerLab\\ComputerLab\\Code\\Exercice5")
from Cstt_paths import imagepath
from ex5_2 import quadrature
from ex7_2 import tau_2D
from feautrier import feautrier

def nonLTEsolver(B, eps, nu, maxcorr=1e-4, nmaxiter=250, lgtaumin = 1e-3, lgtaumax = 1e10):
    """Given two arrays B and epsilon, solve the two-level non-LTE radiative 
    transfer problem"""
    
    # Initialise the correction and loop count
    corr = 5
    c = 0

    # Find the number of depth points, get nu and the optical depth, along with both
    # the angles and their weights
    nb_z = len(B)
    nb_nu = len(nu)
    tau, ctr, weights, phi = tau_2D(nu, lgtaumin, lgtaumax, nb_z)
    mu, w = quadrature()

    # Initialise the source function as =B
    S = B

    #Loop until the correction is small enough or until the number of maximum 
    # iteration is reached
    while np.abs(corr) > maxcorr and c < nmaxiter:
        # Reinitialise J, L and Lambda at each loop
        J = np.zeros(nb_z)
        Lambda_star = np.zeros(nb_z)

        # Integrate over both frequency and angle
        for i in range(0, np.shape(tau)[1]):
            for k in range(0, len(mu)):
                P, Psi, _, _ = feautrier(tau.T[i]/mu[k], S, doLstar=True, doI=False)
                J += weights[i] * w[k] * phi[i] * P
                Lambda_star += weights[i] * w[k] * phi[i] * Psi
        
        S_FS = (1 - eps) * J + eps * B
        new_S = (S_FS - (1-eps) * Lambda_star * S)/((1 - (1 - eps) * Lambda_star)) 

        # Calculate the correction and count one more loop
        corr = np.max(np.abs(new_S - S)/np.abs(S))
        c += 1

        # Reinitialse
        S = new_S
        print(c, corr)

    # Get the emergent intensity and the optical depth at line center
    I = np.zeros(nb_nu)
    for i in range(np.shape(tau)[1]):
        P, _, Iplus, _ = feautrier(tau.T[i], S, doLstar=False, doI = True)
        I[i] = Iplus[0]

    tauc = tau[:,ctr]
    return S, J, I, tauc, nu

# Set the variables and create a figure
B = np.ones(101)
lgtaumin = 1e-3
lgtaumax = 1e7
eps = [1e-2, 1e-4, 1e-6, 1e-8]
nu = np.linspace(-4, 4, 31)
fig, ax1 = plt.subplots(1,1)
fig2, ax2 = plt.subplots(1,1)

# Loop over the different epsilon and plot
for i in eps:
    S, J, I, tauc, nu = nonLTEsolver(B, i, nu, 1e-4, 500, lgtaumin, lgtaumax)
    ax1.plot(tauc, S, label=fr"S, $\epsilon =$ {i:.0e}")
    ax2.plot(nu, I, label=fr"$\epsilon =$ {i:.0e}")

ax1.plot(tauc, B, "--", color="black", label="B")

# Finish the plots
ax1.set_xscale("log")
ax1.set_yscale("log")
ax1.set_xlabel("Optical depth")
ax1.set_ylabel("Intensity ($W m^{-2}sr^{-1}Hz^{-1}$)")
ax1.legend()
ax1.grid(alpha=0.5)

ax2.set_xlabel("Frequency (Hz)")
ax2.set_ylabel("Intensity ($W m^{-2}sr^{-1}Hz^{-1}$)")
ax2.legend()
ax2.grid(alpha=0.5)

fig.savefig(imagepath+"part_7nonLTEsolverJBS.pdf", dpi=300, bbox_inches="tight")
fig2.savefig(imagepath+"part_7nonLTEsolverline.pdf", dpi=300, bbox_inches="tight")