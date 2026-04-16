import pickle
import numpy as np
import matplotlib.pyplot as plt

# Set up path to save figures to
path = "C:\\Users\\User\\Documents\\Documents\\University\\Master_SU\\Year_1\\IIB\\StellarAtm\\ComputerLab\\Report\\images\\"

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

###########################################

#Constants:
z_div = 10**3
k_B = 1.38e-23   #J/K

    # Pull the data and pull it into the class
inputfile = open("C:\\Users\\User\\Documents\\Documents\\University\\Master_SU\\Year_1\\IIB\\StellarAtm\\ComputerLab\\Models\\AS7017-FALC-atmosphere.pkl", "rb")
falc = pickle.load(inputfile)
inputfile.close()