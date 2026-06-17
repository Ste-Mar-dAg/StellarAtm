import sys
import numpy as np

sys.path.append("C:\\Users\\User\\Documents\\Documents\\University\\Master_SU\\Year_1\\IIB\\StellarAtm\\ComputerLab\\ComputerLab\\Code\\Exercice5\\")
from ex5_3 import lambda_matrix

def getF(epsilon, tau, n):
    Id = np.identity(n, dtype=np.float64)
    lam = lambda_matrix(tau)

    lambda_star = np.diag(np.diag(lam))

    Ffst = np.linalg.inv((Id - (1 - epsilon) * lambda_star)) 
    Fscd = (1 - epsilon) * (lam - lambda_star)
    F = Ffst @ Fscd
    return F

n = 61
tau = np.logspace(-4, 2, n)
epsilon = 1e-4
F = getF(epsilon, tau, n)

lamF = np.linalg.eigvals(F)

nb_iter = np.log(1e-3)/np.log(np.max(lamF))

corr = np.max(lamF)/(1-np.max(lamF))