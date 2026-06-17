import numpy as np
import matplotlib.pyplot as plt

from Cstts_paths import *
from ex5_3 import lambda_matrix

def solve_direct(tau, B, epsilon, n):
    Lambda = lambda_matrix(tau)
    S = np.linalg.inv((np.identity(n)-(1-epsilon)*Lambda)) @ (epsilon*B)
    J = Lambda @ S
    return S, J

n = 61
tau = np.logspace(-4, 2, n)
B = np.ones((n))
epsilon = 1e-2
S, J = solve_direct(tau, B, epsilon, n)

fig1, ax1 = plt.subplots(1,1)
ax1.plot(tau, S, color = "red", label="S")
ax1.plot(tau, J, color = "green", label="J")
ax1.plot(tau, B, color = "blue", label="B")

ax1.set_xlabel("Optical depth")
ax1.set_ylabel("Intensity ($W m^{-2}sr^{-1}Hz^{-1}$)")
ax1.set_xscale("log")
ax1.set_yscale("log")
ax1.grid(alpha=0.5)
ax1.legend()
fig1.savefig(imagepath+"part_5SJBVtau.pdf", dpi=300, bbox_inches="tight")



#########################################################################

epsilon = [1e-2, 1e-4, 1e-6, 1e-8]
tau = np.logspace(-3, 5, n)
fig2, ax2 = plt.subplots(1,1)
for e in epsilon:
    S, J = solve_direct(tau, B, e, n)
    ax2.plot(tau, S, label=rf"S for $\epsilon$={e:.0e}")

ax2.plot(tau, B, "black", label="B")
ax2.set_xlabel("Optical depth")
ax2.set_ylabel("Intensity ($W m^{-2}sr^{-1}Hz^{-1}$)")
ax2.set_xscale("log")
ax2.set_yscale("log")
ax2.legend()
ax2.grid(alpha=0.3)
fig2.savefig(imagepath+"part_5tauVdiffS.pdf", dpi=300, bbox_inches = "tight")