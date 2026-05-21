import numpy as np

# 5.1 - The Feautrier method and the Lambda operator

def Tmatrix(tau_scale, mu):
    """For a given list of tau and angles mu, returns a matrix T which contains the 
    constants A, B and C for all points on the tau scale and all points in mu as a 
    tri-diagonal matrix.
    tau_scale : list of tau
    mu : angles (radians)"""

    #Get delta tau and a list of constant delta_tau/mu
    tau_diff = np.array([tau_scale[i]-tau_scale[i-1] for i in range(1, len(tau_scale))])

    # Make the matrix:
    T = np.zeros((len(tau_scale), len(tau_scale), len(mu)))

    #Boundary conditions
        #at the surface:
    B0 = 2 * ((mu**2)/(tau_diff[0]**2)) + 2 * (mu/tau_diff[0]) + 1
    C0 = 2 * ((mu**2)/(tau_diff[0]**2))
    T[0,0,:] = B0
    T[0,1,:] = C0

        #at the bottom
    An = - 2 * (mu/tau_diff[-1]) * (mu/(2 * mu - tau_diff[-1]))
    Bn = 1 - ((2 * (mu**2)) / (tau_diff[-1] * (2*mu - tau_diff[-1])))
    T[-1,-2,:] = An
    T[-1,-1,:] = Bn   

    # Then the rest of the matrix
    for i in range(1, np.shape(T)[0]-1):
        T[i,i-1,:] = (2 * (mu**2) / (tau_diff[i-1] * (tau_diff[i-1] + tau_diff[i])))
        T[i,i,:] = 1 + ((2 * (mu**2)) / (tau_diff[i] * tau_diff[i-1]))
        T[i,i+1,:] = ((2 * (mu**2))/(tau_diff[i] * (tau_diff[i-1] + tau_diff[i])))

    return T