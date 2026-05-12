import numpy as np

def Hbf_extinction(wavelength, temperature, nH):
    '''

    Extinction coefficient from bound-free tramsitions of HI
    
    input: wavelength [m], scalar
           temperature [K], 1D array
           nH [m-3], hydrogen populations, 2D array, second
           index is the level, only 5 levels are taken into
           account.

    '''
    HPLANCK = 6.6260755E-34 # Planck's constant [Js]
    CLIGHT = 2.99792458E+08 # Speed of light [m/s]
    KBOLTZMANN = 1.380658E-23 # Boltzman's constant [J/K]

    ncs = 5
    # cross sections at ionisation edge [m-2]
    sigma_edge =  np.asarray((6.152E-22, 1.379E-21,2.149E-21,2.923E-21,3.699E-21))
    # edge wavelengths [m]
    l_edge = np.asarray((91.2e-9, 364.6e-9, 820.4e-9, 1458e-9, 2279e-9))                    

    hc_kla     = (HPLANCK * CLIGHT) / (KBOLTZMANN * wavelength)
    stimEmis = 1.0 - np.exp(- hc_kla / temperature)
    
    alpha = np.zeros(temperature.shape)
    for i in range(ncs):
        if wavelength <= l_edge[i]:
            alpha += sigma_edge[i] * (wavelength/l_edge[i])**3 * nH[:,i] * stimEmis
    
    return alpha

def Hminus_bf(wavelength, temperature, nHminus):

    '''
    H-minus Bound-Free extinction coefficient.

    From: S. Geltman (1962), ApJ 136, 935-945
    Also: Mihalas (1978), p. 102 --

    input:
        wavelength [m], scalar
        temperature [K], 1D array
        nHminus, density of Hminus particles [m^-3], 1D array

    output:
       extinction coefficient [m^-1], including stimulated emission.
    '''

    HPLANCK = 6.6260755E-34 # Planck's constant [Js]
    CLIGHT = 2.99792458E+08 # Speed of light [m/s]
    KBOLTZMANN = 1.380658E-23 # Boltzman's constant [J/K]
    m2nm = 1e9 # unit conversion 
    
    # nm
    lambdaBF = np.asarray((
        0.0, 50.0, 100.0, 150.0, 200.0, 250.0, 300.0, 350.0, 400.0, 450.0,
        500.0, 550.0, 600.0, 650.0, 700.0, 750.0, 800.0, 850.0, 900.0, 950.0,
        1000.0, 1050.0, 1100.0, 1150.0, 1200.0, 1250.0, 1300.0, 1350.0, 
        1400.0, 1450.0, 1500.0, 1550.0, 1600.0, 1641.9)) 

    # 10^-21 m^2
    alphaBF = np.asarray((
        0.0,  0.15, 0.33, 0.57, 0.85, 1.17, 1.52, 1.89, 2.23, 2.55, 2.84,
        3.11, 3.35, 3.56, 3.71, 3.83, 3.92, 3.95, 3.93, 3.85, 3.73, 3.58,
        3.38, 3.14, 2.85, 2.54, 2.20, 1.83, 1.46, 1.06, 0.71, 0.40, 0.17, 0.0))

    
    l = wavelength * m2nm

    if ((l <= lambdaBF[0]) or (l >= lambdaBF[-1])):
        alpha = np.zeros(temperature.shape)

    alpha = np.interp(l, lambdaBF, alphaBF) * 1.0e-21 # m^-2
    hc_kla     = (HPLANCK * CLIGHT) / (KBOLTZMANN * wavelength)
    stimEmis = np.exp(- hc_kla / temperature)
    alpha *= nHminus * (1.0 - stimEmis) 

    return alpha

##################

def Hminus_ff(wavelength, temperature, nHneutral, nelec):
    '''
    H-minus Free-Free extinction coefficient. Parametrization for long wavelengths
    as given by T. L. John (1988), A&A 193, 189-192 (see table 3a/3b).
    His results are based on calculations by K. L. Bell and
    K. A. Berrington (1987), J. Phys. B 20, 801-806.
    
    input:
        wavelength [m], scalar
        temperature [K], 1D array
        nHneutral: neutral hydrogen density [m-3], 1D array
        nelec: electron density [m-3], 1D array
    '''
    
    KBOLTZMANN = 1.380658E-23 # Boltzman's constant [J/K]
    m2micron = 1e6 # m to micrometer
    l = wavelength * m2micron
    npar = 6 

    if (l < 0.1823):
        return np.zeros(temperature.shape)
    elif (l< 0.3645):
        A = np.asarray(( 518.1021,   473.2636, -482.2089,  115.5291, 0.0 , 0.0))
        B = np.asarray((-734.8666,  1443.4137, -737.1616,  169.6374, 0.0 , 0.0))
        C = np.asarray((1021.1775, -1977.3395, 1096.8827, -245.6490, 0.0 , 0.0))
        D = np.asarray((-479.0721,   922.3575, -521.1341,  114.2430, 0.0 , 0.0))
        E = np.asarray((  93.1373,  -178.9275,  101.7963,  -21.9972, 0.0 , 0.0))
        F = np.asarray((  -6.4285,    12.3600,   -7.0571,    1.5097, 0.0 , 0.0))
    else:
        A = np.asarray((0.000,  2483.346, -3449.889, 2200.040,   -696.271,    88.283))
        B = np.asarray((0.000,   285.827, -1158.382,  2427.719, -1841.400,   444.517))
        C = np.asarray((0.000, -2054.291,  8746.523,-13651.105,  8624.970, -1863.864))
        D = np.asarray((0.000,  2827.776,-11485.632, 16755.524,-10051.530,  2095.288))
        E = np.asarray((0.000, -1341.537,  5303.609, -7510.494,  4400.067,  -901.788))
        F = np.asarray((0.000,   208.952,  -812.939,  1132.738,  -655.020,   132.985))

    theta = 5040. / temperature
    tmp = np.zeros(temperature.shape)    
    for n in range(npar):        
        fac1 = theta**((n + 2.0) / 2.0)
        fac2 = l**2 * A[n] + B[n] + C[n] / l + D[n] / l**2 + E[n] / l**3 + F[n] / l**4
        tmp += fac1 * fac2

    # 1e-32 is to get units [m-1]
    alpha = 1e-32 * tmp * nHneutral * nelec * KBOLTZMANN * temperature
      
    return alpha
        
##################

#def Hminus_extinction(wavelength, temperature, nHminus, nHneutral, nelec):
#
#    alpha = Hminus_bf(wavelength, temperature, nHminus)
#    alpha += Hminus_ff(wavelength, temperature, nHneutral, nelec)
#    
#    return alpha

##################
