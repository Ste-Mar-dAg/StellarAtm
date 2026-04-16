from Atmosclass_constants import *
from ex2_5 import nHtot

# 2.7 - Computing LTE populations
#Define Boltzmann and Saha distribution functions
def boltzmann(T, gl, gu, chil, chiu, k_B):
    """For a given temperature T, the multiplicity of the level gl (lower) and gu (upper),
    the energy of the lower (chil) and upper level (chiu), and the value of the Boltzmann
    constant k_B, returns the population ratios of the levels"""
    nratio = gu/gl * np.exp(-(chiu-chil)/k_B*T)
    return nratio

def saha(T, ne, chiu, gl, gu, me, h, k_B):
    """For a given temperature T, electron density ne, energy of the upper level chiu,
    multiplicity of the lower (gl) and upper (gu) levels, the electron mass, Planck 
    constant and Boltzmann constant, returns the ionized population density ratio"""
    nratio = 1/ne*(2*gu)/gl*((2*np.pi*me*k_B*T)/(h**2))**(3/2)*np.exp(-(chiu)/k_B*T)
    return nratio

def getLTEpopulations(falc, nHtot, lstg, lstE, k_B, me, h):
    """Receive an instance of the Atmos class as defined in Atmosclass_constants.py,
    returns the LTE Hydrogen population as a function of depth (axis=0) and energy 
    levels (axis=1)"""

    # Get populations for all the levels, including the ionised one
    setpopn_1 = 2.5e20      #the units do not really matter
    lstn = []
    for i in range(1, len(lstg)-1):
        n = boltzmann(falc.T, lstg[i-1], lstg[i], lstE[i-1], lstE[i], k_B)
        lstn.append(n)
    
    nion = saha(falc.T, falc.ne, lstE[-1], lstg[-2], lstg[-1], me, h, k_B)
    lstn.append(nion)

    #Transform the list of levels populations to give it the right shape
    lstn = np.array(lstn).reshape(len(lstg), len(falc.z))

    #Normalise with the known total from the non-LTE solution
    normto1lstn = (lstn - min(lstn))/(max(lstn) - min(lstn))
    print(np.sum(np.sum(normto1lstn)))

    normtonHtotlstn = normto1lstn*nHtot
    return normtonHtotlstn


LTEHpop = getLTEpopulations(falc, nHtot, lstg, lstE, k_B, me, h)
print(LTEHpop)