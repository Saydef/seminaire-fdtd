"""Outils 3D de la fin de l'atelier 1 : bords de Mur, plans de coupe et animation dans un cube.

Positions sur la cellule de Yee (N noeuds par direction, mailles égales) :
    Ex (i+1/2, j, k)   Ey (i, j+1/2, k)   Ez (i, j, k+1/2)
    Hx (i, j+1/2, k+1/2)   Hy (i+1/2, j, k+1/2)   Hz (i+1/2, j+1/2, k)
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation

from .visualisation import CHAMP


def champs_3d(N):
    """Six champs nuls : Ex, Ey, Ez, Hx, Hy, Hz."""
    n = N - 1
    return [np.zeros(f) for f in ((n, N, N), (N, n, N), (N, N, n), (N, n, n), (n, N, n), (n, n, N))]


def bords_mur_3d(E, avant, S):
    """Mur du premier ordre sur les six faces, pour les composantes tangentielles."""
    m = (S - 1)/(S + 1)
    for axe in range(3):
        for c in range(3):
            if c == axe:
                continue
            F, A = np.moveaxis(E[c], axe, 0), np.moveaxis(avant[c], axe, 0)
            for b, v in ((0, 1), (-1, -2)):
                F[b] = A[v] + m*(F[v] - A[b])


def coupes(Ez):
    """Les trois plans médians du cube : (plan x = c, plan y = c, plan z = c)."""
    c = Ez.shape[0]//2
    return Ez[c].copy(), Ez[:, c].copy(), Ez[:, :, Ez.shape[2]//2].copy()


def dessiner_cube(plans, zlim, ax=None, titre="", pas=2):
    """Trois plans de coupe colorés dans un cube ; la source est au croisement."""
    if ax is None:
        ax = plt.figure(figsize=(5.4, 5)).add_subplot(projection="3d")
    n = min(min(p.shape) for p in plans)
    n -= (n - 1) % (2*pas)
    c = (n - 1)//2
    u = np.arange(0, n, pas) - c
    m = len(u)//2
    norme = plt.Normalize(-zlim, zlim)
    for axe, P in enumerate(plans):
        P = P[:n:pas, :n:pas]
        for a in (slice(0, m+1), slice(m, None)):          # quatre quarts par plan
            for b in (slice(0, m+1), slice(m, None)):
                A, B = np.meshgrid(u[a], u[b], indexing="ij")
                XYZ = [A, B]
                XYZ.insert(axe, np.zeros_like(A))
                ax.plot_surface(*XYZ, facecolors=CHAMP(norme(P[a, b])), rstride=1, cstride=1,
                                shade=False, linewidth=0, antialiased=False)
    for s in (-c, c):
        for t in (-c, c):
            for d in range(3):
                q = [[s, s], [t, t]]
                q.insert(d, [-c, c])
                ax.plot(*q, color="#8fb0b7", lw=.9)
    ax.set(xlim=(-c, c), ylim=(-c, c), zlim=(-c, c), title=titre)
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(24, 34)
    ax.set_axis_off()
    for d, nom in enumerate("xyz"):
        p = [c, -c, -c] if d == 0 else ([c, c, -c] if d == 1 else [c, -c, c])
        p = {0: [0, c*1.18, -c], 1: [c*1.18, 0, -c], 2: [c*1.05, -c*1.12, 0]}[d]
        ax.text(*p, nom, color="#5c6b73", style="italic")
    return ax


def animation_cube(film, zlim, intervalle=80):
    """Animation d'une liste de coupes. Dans Jupyter : HTML(anim.to_jshtml())."""
    ax = plt.figure(figsize=(4.8, 4.6), dpi=80).add_subplot(projection="3d")

    def dessine(k):
        ax.clear()
        dessiner_cube(film[k], zlim, ax, f"image {k+1}/{len(film)}")

    anim = FuncAnimation(ax.figure, dessine, frames=len(film), interval=intervalle)
    plt.close(ax.figure)
    return anim
