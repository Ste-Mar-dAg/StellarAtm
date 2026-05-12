from LoadFALC_Constants import *
from ex2_5 import nHtot

# 2.7 - Computing LTE populations
#Define Boltzmann and Saha distribution functions
def boltzmann(T, gl, gu, chil, chiu, k_B):
    """For a given temperature T, the multiplicity of the level gl (lower) and gu (upper),
    the energy of the lower (chil) and upper level (chiu), and the value of the Boltzmann
    constant k_B, returns the population ratios of the levels"""
    k_BT = k_B*T
    nratio = (gu/gl) * np.exp(-(chiu - chil)/k_BT)
    return nratio

def saha(T, ne, chil, chiu, gl, gu, k_B, me, h):
    """For a given temperature T, electron density ne, energy of the upper level chiu,
    multiplicity of the lower (gl) and upper (gu) levels, the electron mass, Planck 
    constant and Boltzmann constant, returns the ionized population density ratio"""
    k_BT = k_B*T
    a = (1/ne)*((2*gu)/gl)
    b = ((2*np.pi)**(3/2)) * ((me/h)**(3/2)) * ((k_B)**(3/2)) * ((1/h)**(3/2)) * (T**(3/2))
    c =  np.exp(-(chiu-chil)/(k_BT))
    nratio = a * b  * c
    return nratio

def getLTEpopulations(falc, nHtot, lstg, lstE, k_B, me, h):
    """Receive an instance of the Atmos class as defined in Atmosclass.py,
    returns the LTE Hydrogen population as a function of depth (axis=0) and energy 
    levels (axis=1)"""

    # Get populations for all the levels, including the ionised one
    lstn = np.full((6, len(falc.T)), 1e24)
    for i in range(1, len(lstg)-2):
        lstn[i] = boltzmann(falc.T, lstg[0], lstg[i], lstE[0], lstE[i], k_B)*lstn[0]

    lstn[5] = saha(falc.T, falc.ne, lstE[0], lstE[5], lstg[0], lstg[5], k_B, me, h)*lstn[0]

    #Normalise with the known total from the non-LTE solution
    norm_to_nHtot = np.zeros((6, len(falc.T)))

    total = np.sum(lstn, axis=0)
    norm = nHtot/total
    for i in range(0, len(lstn)):
        norm_to_nHtot[i] = lstn[i]*norm

    return norm_to_nHtot