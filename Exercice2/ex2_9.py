import matplotlib.patches as patches

from LoadFALC_Constants import *
from ex2_7 import *
from hydrogen import *

#2.9 - The continuum opacity
    # The H- population

        #Redefine the function
def getLTEpopulations_mod(falc, nHtot, lstg, lstE, k_B, me, h):
    """Receive an instance of the Atmos class as defined in Atmosclass.py,
    returns the LTE Hydrogen population as a function of depth (axis=0) and energy 
    levels (axis=1)"""

        # Get populations for all the levels, including the ionised one
    lstn = np.ones((7, len(falc.T)))
    for i in range(1, 5):
        lstn[i] = boltzmann(falc.T, lstg[0], lstg[i], lstE[0], lstE[i], k_B)

        # H+ density
    nHplus = saha(falc.T, falc.ne, lstE[0], lstE[5], lstg[0], lstg[5], k_B, me, h)
    lstn[5,:] = nHplus

        # H- density
    nHminus = (1/saha(falc.T, falc.ne, lstE[6], lstE[0], lstg[6], lstg[0], k_B, me, h))

    lstn[6,:] = nHminus

        #Normalise with the known total from the non-LTE solution
    norm_to_nHtot = np.zeros((7, len(falc.T)))

    total = np.sum(lstn, axis=0)
    norm = nHtot/total
    for i in range(0, len(lstn)):
        norm_to_nHtot[i,:] = lstn[i,:]*norm

    return norm_to_nHtot

norm_to_nHtot = getLTEpopulations_mod(falc, nHtot, lstg, lstE, k_B, me, h)

        #Plot
fig8, ax10 = plt.subplots(1,1)

        #Hydrogen density
lstcolours = ["red", "green", "blue"]
lineshape = ["-", "--"]
count = 0
for i in (0,5):
    ax10.plot(falc.z/z_div, falc.nH[:,i], lineshape[0], linewidth = 1, color = lstcolours[count], label=f'Pop level n={i+1}, non-LTE')
    ax10.plot(falc.z/z_div, norm_to_nHtot[i], lineshape[1], linewidth = 1, color = lstcolours[count], label=f'Pop level n={i+1}, LTE')
    count+=1  

        #H- density
ax10.plot(falc.z/z_div, norm_to_nHtot[6], lineshape[1], linewidth = 1, color = lstcolours[2], label=f'H- density, LTE')

        #Electron density
ax10.plot(falc.z/z_div, falc.ne, linewidth = 1, color="black", label = f"Electron density")
        
        #add the different regions positions:
limsy1 = ax10.get_ylim()[0]
limsy2 = ax10.get_ylim()[1]
ax10.fill_betweenx([limsy1, limsy2], ax10.get_xlim()[0], 500, color="green", alpha=0.3)
ax10.fill_betweenx([limsy1, limsy2], 500, 2125, color="blue", alpha=0.3)
ax10.fill_betweenx([limsy1, limsy2], 2125, ax10.get_xlim()[1], color="red", alpha=0.3)

        #add their labels:
ax10.text(-90, 4e-3, "Photosphere", color="green")
ax10.text(1000, 4e-3, "Chromosphere", color="blue")
ax10.text(2150, 4e-3, "TR", color="red")

ax10.set_yscale("log")
ax10.set_xlabel(r"Height (Km)")
ax10.set_ylabel(r"Population density ($m^{-3})", wrap=True)
ax10.set_title(r"Population density ($m^{-3}) of different energy levels of Hydrogen and electron density as a function of height (Km) within LTE and non-LTE", wrap=True)
ax10.legend(bbox_to_anchor=(1.05, 0.75))
ax10.grid(alpha=0.5)

fig8.savefig(imagepath+"part2_poplevelwHminVz.pdf", bbox_inches = "tight", dpi=300)



#########################################################################
    # The extinction coefficient
        #Define some values : wavelength data points, size of the final array
            #total H density
lam = np.arange(250, 2500, 10)/1e9
nl = len(lam)
nz = len(falc.z)
nHneutral = falc.nH[:,0:5].sum(axis=1)
alpha_hbf = np.zeros((3,nz,nl))

        #Compute the coefficients
for i in range(len(lam)):
    alpha_hbf[0,:,i] = Hbf_extinction(lam[i], falc.T, falc.nH)
    alpha_hbf[1,:,i] = Hminus_bf(lam[i], falc.T, norm_to_nHtot[-1])
    alpha_hbf[2,:,i] = Hminus_ff(lam[i], falc.T, nHneutral, falc.ne)

        #Sum them up
ext_coeff = np.sum(alpha_hbf, axis=0)

        #Plot
fig9, (ax11, ax12) = plt.subplots(2,1, sharex=True)

ax11.plot(lam, alpha_hbf[0, 71], color="red", label = "Extinction")
ax11.plot(lam, alpha_hbf[1, 71], color="blue", label = "H-, bf")
ax11.plot(lam, alpha_hbf[2, 71], color = "green", label ="H-, ff")
ax11.plot(lam, ext_coeff[71], "--", color = "black", label ="Total")
ax11.grid(alpha=0.3)
ax11.set_xlabel("Wavelength (nm)")
ax11.set_ylabel("Extinction coefficient")
ax11.set_title("Extinction coefficient as a function of wavelength (nm) at depth point 71 (=1km) and 40 (=1454km)", wrap=True)

ax12.plot(lam, alpha_hbf[0, 40], color="red", label = "Extinction")
ax12.plot(lam, alpha_hbf[1, 40], color="blue", label = "H-, bf")
ax12.plot(lam, alpha_hbf[2, 40], color = "green", label ="H-, ff")
ax12.plot(lam, ext_coeff[40], "--", color = "black", label ="Total")
ax11.grid(alpha=0.3)
ax12.set_xlabel("Wavelength (nm)")
ax12.set_ylabel("Extinction coefficient")
ax12.legend()

fig9.savefig(imagepath+"part2_extcoeffVlam.pdf", dpi=300)


#########################################################################
    # Optical depth
def vertint(y, x, c0 = 1e-20):
    """integrate 1 D or 2 D quantity y over the first axis given axis scale x and put
      the result in c . Used to compute a tau scale from an opacity array . c0 is the 
      value of c at depth index 0 , i . e . , the constant of integration """
    if y.ndim == 1:
        nz = x.shape
        c = np.zeros(y.shape)
        c[0] = c0
        for i in range(len(c)):
            c[i] = c[i-1] + 0.5 * (y[i-1] + y[i]) * abs(x[i-1] - x[i])
    
    elif y.ndim == 2:
        c = np.zeros(y.shape)
        c[0] = c0
        for i in range(1, y.shape[0]):
            c[i,:] = c[i-1,:] + 0.5 * (y[i-1,:] + y[i,:]) * abs(x[i-1] - x[i])

    else:
        print("y must be 1 or 2D")
        return None

    return c

tau = np.array(vertint(ext_coeff, falc.z, c0=1e-10))

        # z and T at which tau = 1
wavz = np.zeros(tau.shape[1])
wavT = np.zeros(tau.shape[1])
for i in range(tau.shape[1]):
    wavz[i] = np.interp(1, tau[:,i], falc.z)
    wavT[i] = np.interp(1, tau[:,i], falc.T)


        #plot
fig10, (ax13, ax14) = plt.subplots(2,1, sharex=True)

ax13.plot(lam, wavz/z_div, color = "blue")
ax13.set_ylabel("Height (Km)")
ax13.grid(alpha=0.3)

ax14.plot(lam, wavT, color = "red")
ax14.set_xlabel("Wavelength (nm)")
ax14.set_ylabel("Temperature (K)")
ax14.grid(alpha=0.3)

ax13.set_title(r"Height (m) and Temperature (K) at which $\tau_nu=1$ as a function of wavelengths (nm)", wrap = True)

fig10.savefig(imagepath+"part2_zandT(tau=1)Vlam.pdf", dpi = 300)


###############################################################################
    # Planck function
def Planck(lam, T, c, h, k_B):
    """For a given wavelength and temperature, computes the value of the Planck 
    function at that point, in frequency units.
    lam : wavelength in m
    T : temperature in K
    c : light speed in m/s
    h : Planck constant in J*s
    k_B : Boltzmann constant in J/K
    """
    # Wavelength to frequency
    nu = c/lam

    #Planck's function
        #split in smaller part to avoid overflow
    a = nu**3
    b = (2 * h) / (c**2)

        # the exponential is most complex
        # but at high x, 1/(e^x-1) ~ e^(-x)
    kBT = k_B*T
    hnu = h * nu
    x = hnu/kBT

    d = np.zeros(np.shape(lam))

    mask1 = x < 700
    mask2 = np.logical_not(mask1)
    d[mask1] =  1 / np.expm1(x[mask1])
    d[mask2] = np.exp(-x[mask2])

    B_nu = (a * b * d)*c   # -> put back into wavelength
    
    return B_nu

        #emergent Intensity for mu=1
I_0 = Planck(lam, wavT, light, h, k_B)

###############################################################################
    # Plot everything
fig11, (ax15, ax16, ax17) = plt.subplots(3,1, sharex=True)

    #intensity
ax15.plot(lam, I_0, color="green")

        #indicate Balmer jump
rect = patches.Rectangle((0.25e-6, 5), 0.25e-6, 5, linewidth=1, edgecolor='r', 
                              facecolor='none', label="Balmer jump")
ax15.add_patch(rect)

ax15.set_ylabel(r"Emergent intensity ($W/m^2$)", wrap=True)
ax16.yaxis.set_label_position("right")
ax15.grid(alpha=0.3)
ax15.set_title(r"Intensity (W/m^2) at the surface of the star and temperature (K) and height (Km) at which $\tau_\nu=1$")
ax15.legend(loc="upper right")

    #temperature
ax16.plot(lam, wavT, color="red")
ax16.set_ylabel("Temperature (K)")
ax16.yaxis.set_label_position("left")
ax16.grid(alpha=0.3)

    #height
ax17.plot(lam, wavz/z_div, color="blue")
ax17.set_ylabel("Height (Km)")
ax16.yaxis.set_label_position("right")
ax17.grid(alpha=0.3)
ax17.set_xlabel("Wavelength (m)")


fig11.savefig(imagepath+"part2_ITandzVlam.pdf", dpi = 300, bbox_inches = "tight")
