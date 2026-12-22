"""Outils 2D de l'atelier 2, mode TEz (Ex, Ey, Hz). Aucune solution d'exercice ici.

Position des champs sur la grille (nx nœuds en x, ny nœuds en y) :
    Hz (i+1/2, j+1/2)  forme (nx-1, ny-1)
    Ex (i+1/2, j)      forme (nx-1, ny)
    Ey (i,     j+1/2)  forme (nx,   ny-1)
"""
import numpy as np
import matplotlib.pyplot as plt

from .constants import C0, ETA0, EPS0, MU0
from .visualisation import CHAMP


def champs(nx, ny):
    """Champs nuls : Ex, Ey, Hz."""
    return np.zeros((nx-1, ny)), np.zeros((nx, ny-1)), np.zeros((nx-1, ny-1))


class Source:
    """Injecte une onde vers +x au nœud `i0`, sans rien envoyer vers la gauche.

    À gauche de i0, on ne voit donc que le champ réfléchi.
    `signal(t)` : champ Ey incident ; `profil` : amplitude selon y (1 pour une nappe).
    """

    def __init__(self, i0, signal, dt, dx, profil=1.0):
        self.i0, self.f, self.dt, self.dx, self.p = i0, signal, dt, dx, profil

    def sur_H(self, Hz, n):
        Hz[self.i0-1] += self.dt/(MU0*self.dx)*self.p*self.f(n*self.dt)

    def sur_E(self, Ey, n):
        t = (n + 0.5)*self.dt + 0.5*self.dx/C0
        Ey[self.i0] += self.dt/(EPS0*self.dx)*self.p*self.f(t)/ETA0


class Bords:
    """'PLAQUES' : Mur à gauche et à droite, plaques PEC en bas et en haut (nappe).
    'OUVERT' : couche absorbante graduée tout autour (faisceau)."""

    def __init__(self, nx, ny, S, genre="PLAQUES", epaisseur=30, force=0.35):
        self.genre, self.m = genre, (S - 1)/(S + 1)
        if genre == "OUVERT":
            def perte(u, n):
                d = np.maximum(0, epaisseur - np.minimum(u, n - 1 - u))/epaisseur
                return np.exp(-force*S*d**3)
            x, xd = np.arange(nx), np.arange(nx-1) + .5
            y, yd = np.arange(ny), np.arange(ny-1) + .5
            self.a = [perte(p, nx)[:, None]*perte(q, ny)[None, :] for p, q in ((xd, y), (x, yd), (xd, yd))]

    def appliquer(self, Ex, Ey, Hz, Ey_avant):
        if self.genre == "OUVERT":
            for F, a in zip((Ex, Ey, Hz), self.a):
                F *= a
        else:
            Ex[:, 0] = Ex[:, -1] = 0
            for b, v in ((0, 1), (-1, -2)):
                Ey[b] = Ey_avant[v] + self.m*(Ey[v] - Ey_avant[b])


def gaussienne(t0, tau):
    return lambda t: np.exp(-((t - t0)/tau)**2)


def sinusoide(f, montee):
    """Sinusoïde avec montée progressive sur `montee` secondes."""
    return lambda t: np.where(t < montee, np.sin(np.pi*np.clip(t/montee, 0, 1)/2)**2, 1.0)*np.sin(2*np.pi*f*t)


def amplitude_phase(signal, f, dt):
    """Amplitude complexe d'un signal à la fréquence f (nombre entier de périodes conseillé)."""
    n = np.arange(len(signal))
    return 2*np.mean(signal*np.exp(-2j*np.pi*f*n*dt))


def carte(F, dx, lame=None, titre="", zlim=1.0, ax=None):
    """Carte d'un champ 2D ; `lame` = (i1, i2) dessine les deux faces."""
    ax = ax or plt.subplots(figsize=(7, 4))[1]
    ext = [0, F.shape[0]*dx*1e3, 0, F.shape[1]*dx*1e3]
    ax.imshow(F.T, origin="lower", extent=ext, cmap=CHAMP, vmin=-zlim, vmax=zlim, aspect="equal")
    if lame:
        for i in lame:
            ax.axvline(i*dx*1e3, color="#1b2733", lw=1)
    ax.set(xlabel="x [mm]", ylabel="y [mm]", title=titre)
    ax.grid(False)
    return ax
