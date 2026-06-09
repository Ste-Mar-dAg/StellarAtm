import sys
import numpy as np

sys.path.append("C:\\Users\\User\\Documents\\Documents\\University\\Master_SU\\Year_1\\IIB\\StellarAtm\\ComputerLab\\ComputerLab\\Code\\Exercice5\\")
from ex5_3 import lambda_matrix

n = 61
tau = np.logspace(-4, 2, n)
epsilon = 1e-4

Lambda = lambda_matrix(tau)
F = (1 - epsilon) * Lambda
lam = np.linalg.eigvals(F)
print(np.max(lam))

nb_iter = np.log(1e-3)/np.log(1-epsilon)
print(nb_iter)

corr = (1-epsilon)/(1-(1-epsilon))
print(corr)