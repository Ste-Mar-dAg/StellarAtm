import numpy as np
import matplotlib.pyplot as plt

from Cstts_paths import *
from ex5_1 import Tmatrix
from ex5_2 import quadrature

# 5.3 - Lambda-matrix
def lambda_matrix(tau):
    """For a given list of optical depth tau, produce a matrix Lambda
    such that Lambda*S = J."""

    #Get the quadrature nodes
    x, w = quadrature()

    #Initiate lambda
    Lambda = np.zeros((len(tau), len(tau)))

    #Get T, invT and add to Lambda at each node
    for i in range(len(x)):
        T = Tmatrix(tau, x[i])
        invT = np.linalg.inv(T)
        Lambda += w[i]*invT
    return Lambda

# Get a list of tau and Lambda as a function of it
n = 61
tau = np.logspace(-4, 2, n)
Lambda = lambda_matrix(tau)


#Plot
fig, ax = plt.subplots(1,1)

img = ax.imshow(np.log10(Lambda), cmap = "viridis", aspect='auto', origin='upper',
               extent=(np.log10(tau[0]), np.log10(tau[-1]), np.log10(tau[-1]), np.log10(tau[0])))
ax.set_ylabel(r"$\log(\tau_i)$")
ax.set_xlabel(r"$\log(\tau_j)$")

fig.colorbar(img, ax=ax)
fig.savefig(imagepath+"part_5Lammatrix.pdf", dpi=300, bbox_inches="tight")


# Then get J from it
S = np.ones((n))
J = Lambda @ S