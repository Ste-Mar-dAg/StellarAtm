import numpy as np

def feautrier(tau, S, doLstar = False, doI = False):
    '''Feautrier formal solver taken from the RH code (Uitenbroek 2001)

    -- Evaluate sum of monochromatic intensities (I^+ + I^-)/2 and
    return P  along a ray with given optical depth scale tau and source
    function S. Optionally returns the diagonal of the Lambda operator
     and/or Iplus and Iminus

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
 
        # diagnonal operator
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
