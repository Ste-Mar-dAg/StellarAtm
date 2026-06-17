import numpy as np
import scipy as sp
import matplotlib.pyplot as plt

nu = np.linspace(-4,4,31)

def gauss(nu):
    """For a given array nu, returns a gaussian spread around the mean of nu
    and a standard deviation of 1.
    Also returns the integration weights for the frequency grid."""
    mean = nu.mean()
    std = 1
    norm = sp.stats.norm.pdf(nu, mean, std)


    weights = np.zeros(len(nu))

    weights[0] = (nu[1] - nu[0])/2
    weights[1:-1] = np.array([(nu[i+1] - nu[i-1])/2 for i in range(1, len(nu)-1)])
    weights[-1] = (nu[-1] - nu[-2])/2

    weights = weights/(np.sum(weights*norm))

    return norm, weights