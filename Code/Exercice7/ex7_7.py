import sys
import numpy as np
import matplotlib.pyplot as plt

sys.path.append("C:\\Users\\User\\Documents\\Documents\\University\\Master_SU\\Year_1\\IIB\\StellarAtm\\ComputerLab\\ComputerLab\\Code\\Exercice2")
sys.path.append("C:\\Users\\User\\Documents\\Documents\\University\\Master_SU\\Year_1\\IIB\\StellarAtm\\ComputerLab\\ComputerLab\\Code\\Exercice4")
from ex2_9 import Planck
from ex4_4 import falc, epsilon
from ex7_6 import nonLTEsolver
from Cstt_paths import *

k_B = 1.38e-23   #J/K
h = 6.63e-34      #J*s
c = 3e8          #m/s
lam = 3.934767e-7 #m
T = falc.T
B = Planck(lam, T, c, h, k_B)

eps = epsilon
lgtaumin = 1e-4
lgtaumax = 1e8

fig2, ax3 = plt.subplots(1,1)
fig3, ax4 = plt.subplots(1,1)
nu = np.linspace(-4, 4, 31)
S, J, I, tauc, nu = nonLTEsolver(B, eps, nu, 1e-4, 250, lgtaumin, lgtaumax)
ax3.plot(tauc, S, color = "blue", label=fr"S")
ax3.plot(tauc, B, "--", color="black", label="B")
ax3.plot(tauc, J, "--", color="green", label="J")


ax4.plot(nu, I, color = "blue", label=fr"Line profile")

# Finish the plots
ax3.set_xscale("log")
ax3.set_yscale("log")
ax3.set_xlabel("Optical depth")
ax3.set_ylabel("Intensity ($W m^{-2}sr^{-1}Hz^{-1}$)")
ax3.legend()
ax3.grid(alpha=0.5)

ax4.set_xlabel("Frequency (Hz)")
ax4.set_ylabel("Intensity ($W m^{-2}sr^{-1}Hz^{-1}$)")
ax4.legend()
ax4.grid(alpha=0.5)

fig2.savefig(imagepath+"part_7CaIIKJBS.pdf", dpi=300, bbox_inches="tight")
fig3.savefig(imagepath+"part_7CaIIKline.pdf", dpi=300, bbox_inches="tight")