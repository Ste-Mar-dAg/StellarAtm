import numpy as np
import matplotlib.pyplot as plt
from math import pi
import time
import pickle
from scipy.special import wofz

imagepath = "C:\\Users\\User\\Documents\\Documents\\University\\Master_SU\\Year_1\\IIB\\StellarAtm\\ComputerLab\\ComputerLab\\Report\\images\\"

#############

class Linedata:
    
    lambda0 = 3.934767e-7 # lambda0 [m]
    Aul = 1.372191e8
    Bul = 2.104060e13
    Blu = 4.208120e13
    gl = 2.0
    gu = 4.0
    
#############

class Atmos:
    
    def __init__(self):
        z = None
        T = None
        rho = None
        ne = None
        nH = None
        vturb = None
        t500 = None
        
#############
        
class Atomdata:
    
    def __init__(self):
        I = None
        zt1 = None
        wavelength = None
        n = None
        nstar = None
        c = None
        r = None
        alpha_l = None
        alpha_c = None
        adamp = None

#############

def invplanck(wavelength, I):
    # in:
    #  wavelength [m]
    #  intensity or similar  [W m-2 sr-1 Hz-1]
    
    # out
    # Formal radiation temperature i.e, the inverse planck function

    # physical constant definitions
    k = 1.3806488e-23 # Boltzmann constant [J/K]
    h = 6.62606957e-34 # PLanck constant [J s]
    c = 2.99792458e8  # speed of light [m/s]

    nu = c / wavelength

    return (h * nu) / k / np.log((2.0 * h * nu**3) / (I * c**2) +1)

#############

def vertint(x, z, c0 = 1e-20):
    '''
    integrate 1D or 2D quantity x over the first axis given axis
    scale z and put the result in c.  used to compute a tau scale from
    an opacity array c0 is the value of c at depth index 0, i.e., the
    constant of integration
    '''

    if x.ndim == 1:
        
        nz = x.shape[0]
        c = np.zeros(x.shape)   
        c[0]= c0
        for i in range(1,nz):
            c[i] = c[i-1] + 0.5*(x[i-1]+x[i])* abs(z[i-1]-z[i])
            
    elif x.ndim == 2:
        
        nz, nnu = x.shape
        c = np.zeros(x.shape)   
        c[0,:]= c0
        for i in range(1,nz):
            c[i,:] = c[i-1,:] + 0.5*(x[i-1,:]+x[i,:])* abs(z[i-1]-z[i])
            
    else:
        print("vertint: x must be a 1D or 2D array.")
        return None

    return c

#############

def derivative(x, y):
    '''
    simple first order derivative of 1D quantity y given at location x.
    '''
    nx = len(x)
    dydx=np.zeros(nx)

    for i in range(nx-1):
        dydx[i] = (y[i+1] - y[i])/ (x[i+1] - x[i])
        
    dydx[nx-1] = dydx[nx-2]
    
    return dydx

#############

def planck(wavelength, T):
    # in:
    # wavelength [m]
    # T [K]

    # out
    # Planck function W m-2 sr-1 Hz-1

    # physical constant definitions
    k = 1.3806488e-23 # Boltzmann constant [J/K]
    h = 6.62606957e-34 # PLanck constant [J s]
    c = 2.99792458e8  # speed of light [m/s]

    nu = c / wavelength

    a = 2 * h * nu**3  / c**2
    b = np.exp( (h * nu) / (k * T)) - 1.0
    
    return a/b

#############
        
def read_atmos():
    inputfile = open("C:\\Users\\User\\Documents\\Documents\\University\\Master_SU\\Year_1\\IIB\\StellarAtm\\ComputerLab\\ComputerLab\\Models\\AS7017-FALC-atmosphere.pkl", "rb")
    falc = pickle.load(inputfile)
    inputfile.close()
    return falc

#############

def get_epsilon(atomdata, falc):

    line = Linedata()
    Cul = atomdata.c[:,1,0] 
    return Cul / (Cul + line.Aul + line.Bul * planck(line.lambda0, falc.T))

#####################################################

def feautrier(tau, S, doLstar = False, doI = False):
    '''Feautrier formal solver taken from the RH code (Uitenbroek 2001)

    -- Evaluate sum of monochromatic intensities (I^+ + I^-)/2 and
    return P and the diagonal of the Lambda operator
    along a ray with given optical depth scale tau and source
    function S. Optinally returns Iplus and Iminus

    -- Numerical scheme formulated as in Appendix A of:
    G.B. Rybicki & D.G Hummer, A&A 245, 171-181.
    '''
    nz=len(tau)

    Psi = None
    iplus = None
    iminus = None

    dtau = np.zeros(nz)
    abc = np.zeros(nz)
    A1 = np.zeros(nz)
    C1 = np.zeros(nz)
    F = np.zeros(nz)
    ztmp = np.zeros(nz)
    Stmp = np.zeros(nz)
    P = np.zeros(nz)

    for k in range(nz-1):
        dtau[k] = tau[k+1]-tau[k]

    # upper boundary is zero incoming radiation, I(-) = R0*I(+) + H0
    r0 = 0.0
    h0 = 0.0
        
    f0      = (1.0 - r0) / (1.0 + r0)
    abc[0]  = 1.0 + 2.0 * f0 / dtau[0]
    C1[0]   = 2.0 / dtau[0]**2
    Stmp[0] = S[0] + 2.0 * h0 / ((1.0 + r0) * dtau[0])

    # lower boundary is thermalized, I(+) = Rn*I(-) + Hn
    rN = 0.0
    hN = S[nz-1] + (S[nz-1] - S[nz-2]) / dtau[nz-2]

    fN           = (1.0 - rN) / (1.0 + rN)
    abc[nz-1]  = 1.0 + 2.0 * fN / dtau[nz-2]
    A1[nz-1]   = 2.0 / dtau[nz-2]**2
    Stmp[nz-1] = S[nz-1] + 2.0*hN / ((1.0 + rN) * dtau[nz-2])

    for k in range(1,nz-1):
        dtau_mid = 0.5 * (dtau[k] + dtau[k-1])
        A1[k]   = 1.0 / (dtau_mid * dtau[k-1])
        C1[k]   = 1.0 / (dtau_mid * dtau[k])
        abc[k]  = 1.0
        Stmp[k] = S[k]

    # Start the elimination
    F[0]    = abc[0] / C1[0]
    ztmp[0] = Stmp[0] / (abc[0] + C1[0])
    for k in range(1,nz-1):
        F[k]    = (abc[k] + A1[k]*F[k-1]/(1.0 + F[k-1])) / C1[k]
        ztmp[k] = (Stmp[k] + A1[k]*ztmp[k-1]) / (C1[k] * (1.0 + F[k]))
  
    # backsubstitution 
    P[nz-1] = ( (Stmp[nz-1]+ A1[nz-1]*ztmp[nz-2]) /
                  (abc[nz-1] + A1[nz-1]*(F[nz-2] / (1.0 + F[nz-2]))) )
    for k in range(nz-2,-1,-1):
        P[k] = P[k+1] / (1.0 + F[k]) + ztmp[k];


    if (doLstar):

        Psi = np.zeros(nz)
        G = np.zeros(nz)
 
        # diagonal operator
        G[nz-1] = abc[nz-1] / A1[nz-1]

        for k in range(nz-2,0,-1):
            G[k] = (abc[k] + C1[k]*G[k+1]/(1.0 + G[k+1])) / A1[k];

        Psi[0] = 1.0 / (abc[0] + C1[0]*G[1]/(1.0 + G[1]))

        for k in range(1,nz-1):
            Psi[k] = 1.0 / (abc[k] + A1[k]*F[k-1]/(1.0 + F[k-1]) +
                            C1[k]*G[k+1]/(1.0 + G[k+1]))
 
        Psi[nz-1] = 1.0 / (abc[nz-1] + A1[nz-1]*F[nz-2]/(1.0 + F[nz-2]))

    if (doI):

        Q = np.zeros(nz)
        qmid = np.zeros(nz)
        PmS = np.zeros(nz)
    
        #  compute q and then I+ and I-
        PmS[0] = P[0] - S[0]
        Q[0] = (P[0] * (1.0 - r0) - h0)/(1.0 + r0)
        qmid = np.copy(Q)
        qmid[0] += 0.5 * dtau[0] * PmS[0]
    
        for k in range(1,nz-1):
            if (abs(A1[k]) > 1.0):
                PmS[k] = P[k] - S[k] 
            else: 
                PmS[k] = C1[k]*(P[k+1] - P[k]) - A1[k]*(P[k] - P[k-1])
            qmid[k] = qmid[k-1] + 0.5 * (dtau[k] + dtau[k-1]) * PmS[k]

        for k in range(1,nz-1):
            Q[k] = (dtau[k] * qmid[k-1] + dtau[k-1] * qmid[k]) / (dtau[k] + dtau[k-1])
        PmS[nz-1] = P[nz-1] - S[nz-1]
        Q[nz-1] = -((1.0 - rN) / (1.0 + rN)) * P[nz-1] + hN/(1.0 + r0)
        
        iplus  = P + Q
        iminus = P - Q

    return P, Psi, iplus, iminus


#####################################################

def quadrature():

    nodes = np.array((0.95308992295, 0.76923465505, 0.50000000000, 0.23076534495, 0.04691007705))
    weights =  np.array((0.11846344250, 0.23931433525, 0.28444444444, 0.23931433525, 0.11846344250))
    return nodes, weights

#####################################################

def gauss(nu):
    """
    normalized Gaussian
    """
    
    return np.exp(-nu**2)/pi**0.5

#####################################################

def voigt(nu, a):
    """
    normalized Voigt profile 
    """
    
    z = nu + 1j*a
    I = wofz(z).real / np.sqrt(pi)
    return I

#####################################################

def profile(nz, nu, prof, adamp):
    '''
    compute normalized profile function given frequency grid nu.
    If prof==='Voigt' then adamp must be defined.

    returns 2D arrays (nnu,nz) with the profile and and th eintegration weights.

    '''
    nnu = len(nu)
    phi = np.zeros((nnu, nz))
    wnu = np.zeros((nnu, nz))
    
    nnu = len(nu)
    if prof == "Gauss":
        for i in range(nz):
            phi[:,i] = gauss(nu)
    elif prof == "Voigt":
        for i in range(nz):
            phi[:,i] = voigt(nu, adamp[i])
    else:
        print("Profile function not recognized")
        return None

    wnu_nonorm = np.zeros(nnu)
    wnu_nonorm[0] = 0.5*abs(nu[1]-nu[0])
    wnu_nonorm[-1] = 0.5*abs(nu[-1]-nu[-2])
    for i in range(1,nnu-1):
        wnu_nonorm[i] = 0.5 * (nu[i+1] - nu[i-1])
    
    for i in range(nz): 
        wnu[:,i] = wnu_nonorm / (phi[:,i]*wnu_nonorm).sum()
    
    return phi, wnu

#####################################################

def solvetwolevel_cont(z, alphac, B, eps, r, maxcorr = 1e-3, nmaxiter = 700,
                       timer = False, prof = "Gauss", adamp = None, nnu = 51, dnumax = 10):
    """
    solves the two-level non-lte problem with a background continuum, 
    see Hubeny and Mihalas, "theory of stellar atmospheres"
    http://adsabs.harvard.edu/abs/2014tsa..book.....H, page 463

    input:
       z: height scale [m]
       tauc: 1D with continuum opacity
       B: 1D array with Planck function.
       eps: 1D array with photon destruction probability
       r: 1D array with ratio of continuum to line center extinction coefficient.
       maxcorr: stopping criterion for ALI iterations, maximum relative correction
       nmaxiter: maximum number of iterations
       timer: print timing information
       prof: "Voigt" or "Gauss" line profile, if Voigt then adamp must be specified
       adamp: 1D array with Voigt damping parameter
       nnu: number of frequency points
       dnumax: frequency grid ranges from -dnumax to + dnumax 
    
    output:
       S: line source function
       J: angle-averaged and profile averaged radiation field
       I: vertically emergent intensity (the line profile)
       nu: frequency grid
    """
    
    # number of depth points
    nz = len(B)

    # handy quantity
    ones = np.ones((nz))
    onemeps = ones - eps

    # frequency grid, absorption profile
    nu = np.linspace(-dnumax, dnumax, nnu)
    phi, wnu = profile(nz, nu, prof, adamp)

    # frequency-dependent tau scale
    alpha = np.zeros((nnu,nz))
    tau  = np.zeros((nnu,nz))
    for i in range(nnu):
        alpha[i, :] = alphac * (1 + phi[i,:]/r)
        tau[i,:] = vertint(alpha[i,:],z, c0=1e-10)

    # phi/(phi+r)
    phifrac = np.zeros((nnu,nz))
    for i in range(nnu):
        phifrac[i,:] = phi[i,:] / (phi[i,:] + r)

    # r/(phi+r)
    rfrac = np.zeros((nnu,nz))
    for i in range(nnu):
        rfrac[i,:] = r / (phi[i,:] + r)
    
    #angle quadrature
    mu, wmu  = quadrature()
    nmu = wmu.size

    #epsilon*B
    eB = eps * B   
    
    # Lstar operator is independent of S_L, so precompute
    # S0 is constant, so precompute

    # HERE YOU MUST ADD SOME CODE !!!!!!!!!!!!!!!!
    Siter = np.zeros(nz)
    Sc = B.copy()
    for k in range(nmu):
        for i in range(len(nu)):
            _, Psi, _, _ = feautrier(tau[i]/mu[k], Sc, doLstar=True, doI=False)
            Siter += phi[i] * wmu[k] * wnu[i] * Psi * (rfrac[i] * Sc)
    S0 = 1/2 * (1-eps) * Siter + eB

    Lstar = np.zeros(nz)
    for k in range(nmu):
        for i in range(len(nu)):        
            _, Psi, _, _ = feautrier(tau[i]/mu[k], S0, doLstar=True, doI=False)
            Lstar += 1/2 * phi[i] * phifrac[i] * wmu[k] * wnu[i] * Psi

    # now iterate to get S_L
    Sold = np.copy(eB)
    Snew = np.zeros(nz)
    Jbar = np.zeros(nz)
    
    if (timer):
        tstart = time.perf_counter()

    for niter in range(nmaxiter):
        # HERE YOU MUST ADD SOME CODE !!!!!!!!!!!!!!!
        Jbar = np.zeros((nz))
        for k in range(nmu):
            for i in range(len(nu)):  
                P, _, _, _ = feautrier(tau[i]/mu[k], Sold, doLstar=False, doI=False)
                Jbar += wnu[i] * wmu[k] * phi[i] * P

        S_FS = (1 - eps) * Jbar + S0
        Snew = (S_FS - (1-eps) * Lstar * Sold)/((1 - (1 - eps) * Lstar))

        relcorr = max(abs( (Sold-Snew) / Sold ))
        print('iteration {:3d}; relative correction: {:.2e}'.format(niter, relcorr))
        
        if  relcorr < maxcorr:
            print('solution converged')
            break

        if  niter == nmaxiter:
            print('maximum number of iterations reached, solution not converged')
            break

        relcorrold = relcorr
        Sold = Snew

    if (timer):
        t = time.perf_counter() - tstart
        print("iteration took {:.2e} s".format(t))
        print("number of iterations {:d}".format(niter+1))
        print("estimated spectral radius: {:.2f}".format(relcorr/relcorrold))
     
    #final formal solution to get all relevant quantities consistent with final S
    S = Snew
    J = Jbar
    I = np.zeros((nnu))
   
    for j in range(nnu):             
        dum1, dum2, Iplus, dum4 = feautrier(tau[j,:], Sold, doI = True)      
        I[j] = Iplus[0]   

    return S, J, I, nu, tau

#############
   
def read_linedata():
    inputfile = open("C:\\Users\\User\\Documents\\Documents\\University\\Master_SU\\Year_1\\IIB\\StellarAtm\\ComputerLab\\ComputerLab\\Models\\AS7017-FALC-CaIIK-linedata.pkl", "rb")
    CaII = pickle.load(inputfile)
    inputfile.close()
    return CaII

#############

def ex8():

    W2nW = 1e9
    ll = 3.934767e-7
    
    falc = read_atmos()
    caii = read_linedata()

    z = falc.z
    adamp= caii.adamp
    r = np.asarray(np.load("ComputerLab\\Code\\Exercice8\\ex8_r.npy"))*2
    tauc = falc.t500/2.
    lgtauc = np.log10(tauc)
    alphac = -1*derivative(z,tauc)
    eps = get_epsilon(caii, falc)
    B = planck(ll, falc.T)
    nz = len(eps)

    SLvoigt, Jbarvoigt, Ivoigt, nuV, tauV = solvetwolevel_cont(z,alphac, B, eps, r,
                                      prof = "Voigt", adamp = adamp, dnumax = 1000, nnu=2001,
                                      maxcorr = 1e-3, timer = True)

    SLgauss, Jbargauss, Igauss, nuG, tauG = solvetwolevel_cont(z,alphac, B, eps, r,
                                     prof = "Gauss", adamp = None, dnumax = 100, nnu=201,
                                     maxcorr = 1e-3, timer = True)


    nnu = len(nuV)
    lgtauL = np.log10(tauV[nnu//2,:]) # line core optical depth scale
    
    plt.close("all")

    # S, J, B plot
    fig, ax1 = plt.subplots()
    ax1.plot(lgtauc, SLvoigt * W2nW, label = r"$S_L$")
    ax1.plot(lgtauc, Jbarvoigt * W2nW, label = r"$\overline{J}$")
    ax1.plot(lgtauc, B * W2nW, label = "$B$")
    ax1.set_yscale("log")
    ax1.set_xlabel(r"$\log_{10} \tau_\mathrm{c}$")
    ax1.set_ylabel(r"$S_L, \overline{J}, B$ [nW m$^{-2}$ sr$^{-1}$ Hz$^{-1}$]")
    ax1.grid(alpha=0.3)
    ax1.legend()

    ax2 = ax1.twiny()
    ax2.set_xlim(ax1.get_xlim())
    tauticks = [8,6,4,2,0,-2,-4,-6]
    btauticks = np.interp(tauticks,lgtauL, lgtauc)
    ax2.set_xticks(btauticks)
    ax2.set_xticklabels(tauticks)
    ax2.set_xlabel(r"$\log_{10} \tau_\mathrm{line center}$")

    fig.savefig(imagepath+"part8_SJBplot.pdf", dpi=300, bbox_inches="tight")

    # Line profile
    fig2, (ax3, ax4) = plt.subplots(1, 2)
    ax3.plot(nuG, Igauss * W2nW, color="red", label="Gauss")
    ax3.plot(nuV, Ivoigt * W2nW, color="blue", label="Voigt")
    ax3.set_xlabel(r"$\nu$ [Doppler widths]")
    ax3.set_ylabel(r"$I$ [nW m$^{-2}$ sr$^{-1}$ Hz$^{-1}$]]")
    ax3.grid(alpha=0.3)

                #zoom
    x_lim = (-20, 20)
    y_lim = (0, 5)
    ax4.plot(nuG, Igauss * W2nW, color = "red", label="Gauss")
    ax4.plot(nuV, Ivoigt * W2nW, color = "blue", label="Voigt")

    ax4.set_xlabel("Wavelength (nm)")
    ax4.grid(alpha=0.3)
    ax4.legend(loc="upper right", borderpad=0.1)
    ax4.set_xlim(x_lim)
    ax4.set_ylim(y_lim)

    fig2.savefig(imagepath+"part8_twolevelgauss.pdf", dpi=300, bbox_inches="tight")    

    # S,J,B plot, in brightness temperature units.
    k2Kk = 1e-3
    z= falc.z/1e3
    fig3, ax5 = plt.subplots()
    ax5.plot(z, invplanck(ll, SLvoigt) * k2Kk , label = r"$S_L$")
    ax5.plot(z, falc.T * k2Kk, label = "$B$")
    ax5.plot(z, invplanck(ll, Jbarvoigt) * k2Kk, label = r"$\overline{J}$")
    ax5.set_xlabel(r"$z$ [km]")
    ax5.set_ylabel(r"$S_L, \overline{J}, B$ [kK]")
    ax5.set_ylim(3.5, 10)
    ax5.grid(alpha=0.3)
    ax5.legend()

    ax6 = ax5.twiny()
    ax6.set_xlim(ax1.get_xlim())
    tauticks = [8,6,4,2,0,-2,-4,-6]
    btauticks = np.interp(tauticks, lgtauL, z)
    ax6.set_xticks(btauticks)
    ax6.set_xticklabels(tauticks)
    ax6.set_xlabel(r"$\log_{10} \tau_\mathrm{line center}$")

    fig3.savefig(imagepath+"part8_SJBinbrightness.pdf", dpi=300, bbox_inches="tight")

ex8()
