import numpy as np

from Exercice5.ex5_3 import lambda_matrix

n = 61
tau = np.logspace(-4, 2, n)
epsilon = 1e-2

Lambda = lambda_matrix(tau)
F = (1 - epsilon) * Lambda