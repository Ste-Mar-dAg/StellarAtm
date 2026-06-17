import numpy as np
import matplotlib.pyplot as plt

from ex7_1 import gauss

def tau_2D(nu, mintau, maxtau, n):
    """Given a list of frequencies nu and a number of depth points n, along with the 
    maximum and minimum of the line center optical depth, returns a 2D array of optical 
    depth as a function of frequency and depth."""
    # get the absorption profile
    abs, weights = gauss(nu)

    # define an array to contain tau
    tau_scale = np.ones((n, len(abs)))

    # find the center of the line profile
    if len(abs)//2 == 0:
        ctr = int(len(abs)/2)
    else:
        ctr = int((len(abs)-1)/2)

    # define tau at this center
    tau_scale[:, ctr] = np.logspace(np.log10(mintau), np.log10(maxtau), n)
    
    # make a list of the elements everywhere but the centre
    lstargs = np.linspace(0, len(abs)-1, len(abs), dtype=int)
    newargs = np.delete(lstargs, ctr)

    # find tau everywhere but the centre
    for i in range(0, n):
        tau_scale[i, newargs] = tau_scale[i, newargs] * tau_scale[i, ctr] * (abs[newargs]/abs[ctr])
    return tau_scale, ctr, weights, abs

