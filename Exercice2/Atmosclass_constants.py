import pickle
import numpy as np
import matplotlib.pyplot as plt

# Set up path to save figures to
filepath = "C:\\Users\\User\\Documents\\Documents\\University\\Master_SU\\Year_1\\IIB\\StellarAtm\\ComputerLab\\Models\\AS7017-FALC-atmosphere.pkl"
imagepath = "C:\\Users\\User\\Documents\\Documents\\University\\Master_SU\\Year_1\\IIB\\StellarAtm\\ComputerLab\\Report\\images\\"

class Atmos :
    """Define a class to store the FALC model data"""
    def __init__(self) :
        z = None
        T = None
        rho = None
        ne = None   
        nH = None
        vturb = None
        t500 = None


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


# Multiplicities and Energies of Hydrogen
#Define the multiplicities
g1 = 2
g2 = 8
g3 = 18
g4 = 32
g5 = 50
gion = 1

lstg = [g1, g2, g3, g4, g5, gion]

#Define the energies
E1 = 0
E2 = 10.199
E3 = 12.087
E4 = 12.748
E5 = 13.054
Eion = 13.608

lstE = [E1, E2, E3, E4, E5, Eion]