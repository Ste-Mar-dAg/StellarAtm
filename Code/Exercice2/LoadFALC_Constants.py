from Atmosclass import Atmos

import __main__
__main__.Atmos = Atmos

import pickle
import numpy as np
import matplotlib.pyplot as plt

# Set up path to save figures to
filepath = "C:\\Users\\User\\Documents\\Documents\\University\\Master_SU\\Year_1\\IIB\\StellarAtm\\ComputerLab\\ComputerLab\\Models\\AS7017-FALC-atmosphere.pkl"
imagepath = "C:\\Users\\User\\Documents\\Documents\\University\\Master_SU\\Year_1\\IIB\\StellarAtm\\ComputerLab\\ComputerLab\\Report\\images\\"



# Pull the data and pull it into the class
inputfile = open(filepath, "rb")
falc = pickle.load(inputfile)
inputfile.close()

###########################################


#Constants:
z_div = 10**3
k_B = 1.38e-23   #J/K
me = 9.11e-31    #Kg
h = 6.63e-34      #J*s
eV = 1.60217657e-19 #J
light = 3e8          #m/s


# Multiplicities and Energies of Hydrogen
#Define the multiplicities
g1 = 2
g2 = 8
g3 = 18
g4 = 32
g5 = 50
gion = 1
gHmin = 1

lstg = np.array([g1, g2, g3, g4, g5, gion, gHmin])

#Define the energies
E1 = 0
E2 = 10.199
E3 = 12.087
E4 = 12.748
E5 = 13.054
Eion = 13.608
EHmin = -0.754195

lstE = np.array([E1, E2, E3, E4, E5, Eion, EHmin])*eV #eV -> J