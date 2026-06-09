import numpy as np

from ex5_3 import lambda_matrix

def getF(epsilon, tau, n):
    Id = np.identity(n)
    lam = lambda_matrix(tau)

    lambda_star = np.diagonal(lam)

    F = np.linalg.inv((Id - (1-epsilon) * lambda_star))*(1 - epsilon)*(lam - lambda_star)
    return F

n = 61
tau = np.logspace(-4, 2, n)
epsilon = 1e-4
F = getF(epsilon, tau, n)

lamF = np.linalg.eigvals(F)
print(np.max(lamF))
