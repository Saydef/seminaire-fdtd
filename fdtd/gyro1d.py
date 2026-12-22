"""FDTD 1D le long de z avec les deux polarisations (Ex, Ey) : milieu à électrons libres
soumis à un champ magnétique constant dirigé selon z (effet Faraday).

    dJ/dt = eps0 wp² E + wc (z ^ J)

wp : pulsation plasma ; wc : pulsation cyclotron, proportionnelle au champ magnétique
appliqué (son signe change avec le sens du champ).
"""
import numpy as np
from .constants import C0, EPS0, MU0


def propager(nt, nz, dz, S, debut, f, wp, wc, source=20):
    """Onde polarisée selon x, lancée au noeud `source` ; le milieu occupe z >= debut*dz.

    Renvoie les amplitudes complexes (Ax, Ay) en chaque noeud, mesurées sur les deux
    dernières périodes, et les champs instantanés (Ex, Ey).
    """
    dt = S*dz/C0
    w = 2*np.pi*f
    milieu = np.zeros(nz); milieu[debut:] = 1; milieu[debut] = .5
    Ex, Ey, Jx, Jy = (np.zeros(nz) for _ in range(4))
    Hx, Hy = np.zeros(nz-1), np.zeros(nz-1)
    g = EPS0*wp**2*dt*milieu
    a = wc*dt/2                               # rotation de J, centrée en temps
    c, s = (1 - a*a)/(1 + a*a), 2*a/(1 + a*a)
    N = int(round(2/(f*dt)))
    A = np.zeros((2, nz), complex)
    m = (S - 1)/(S + 1)
    montee = 6/f
    for n in range(nt):
        # courant au demi-pas : demi-impulsion, rotation, demi-impulsion
        ux, uy = Jx + g*Ex/2, Jy + g*Ey/2
        Jx, Jy = c*ux - s*uy + g*Ex/2, s*ux + c*uy + g*Ey/2
        Hy -= dt/(MU0*dz)*(Ex[1:] - Ex[:-1])
        Hx += dt/(MU0*dz)*(Ey[1:] - Ey[:-1])
        x0, x1, y0, y1 = Ex[0], Ex[1], Ey[0], Ey[1]
        Ex[1:-1] += dt/EPS0*(-(Hy[1:] - Hy[:-1])/dz - Jx[1:-1])
        Ey[1:-1] += dt/EPS0*((Hx[1:] - Hx[:-1])/dz - Jy[1:-1])
        t = (n + 1)*dt
        Ex[source] += 2*S*np.sin(np.pi/2*min(1, t/montee))**2*np.sin(w*t)/2
        Ex[0] = x1 + m*(Ex[1] - x0)
        Ey[0] = y1 + m*(Ey[1] - y0)
        if n >= nt - N:
            A += 2/N*np.exp(-1j*w*t)*np.array([Ex, Ey])
    return A, (Ex, Ey)


def direction(A):
    """Angle (rad) du grand axe de la polarisation, déroulé le long de z."""
    ax, ay = A
    return np.unwrap(np.arctan2(2*np.real(ax*np.conj(ay)), abs(ax)**2 - abs(ay)**2))/2
