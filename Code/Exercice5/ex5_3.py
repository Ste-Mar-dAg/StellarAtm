import numpy as np

from Exercice5.ex5_1 import Tmatrix

# 5.3 - Lambda-matrix

def lambda_matrix(tau):
    """For a given list of optical depth tau, produce a matrix Lambda
    such that Lambda*S = J."""

    #Creating mu and the matrix T
    mu = np.linspace(-2*np.pi, 2*np.pi, 100)
    T = Tmatrix(tau, mu)

    

