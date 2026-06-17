import numpy as np
import matplotlib.pyplot as plt

#make path to be able to access everythin in Exercise 1 and 4
from Module import make_path
make_path()
from Atomdata import Atomdata

import __main__
__main__.Atomdata = Atomdata

import pickle

# Set up path to save figures to
filepath = "C:\\Users\\User\\Documents\\Documents\\University\\Master_SU\\Year_1\\IIB\\StellarAtm\\ComputerLab\\ComputerLab\\Models\\AS7017-FALC-CaIIK-linedata.pkl"
imagepath = "C:\\Users\\User\\Documents\\Documents\\University\\Master_SU\\Year_1\\IIB\\StellarAtm\\ComputerLab\\ComputerLab\\Report\\images\\"



# Pull the data and pull it into the class
inputfile = open(filepath, "rb")
falc_CaII = pickle.load(inputfile)
inputfile.close()

###########################################

#Constants:
z_div = 10**3 #to Km
lam_div = 1e9 #to nm
k_B = 1.38e-23   #J/K
me = 9.11e-31    #Kg
h = 6.63e-34      #J*s
eV = 1.60217657e-19 #J
light = 3e8          #m/s