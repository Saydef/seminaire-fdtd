"""Banc d'essai 1D pour comparer des sources (atelier 3). Aucune solution d'exercice ici.

On calcule Ez et eta0*Hy : tous les coefficients valent S.
À gauche, un bord ouvert (Mur) ; à droite, un miroir (PEC) qui renvoie l'onde vers la source.
"""
import numpy as np


def banc(sur_E, sur_H=None, nt=3400, N=800, S=0.5, sondes=(60, 500), images=()):
    """sur_H(H, n) agit après la mise à jour de H ; sur_E(E, n) après celle de E."""
    E, H = np.zeros(N), np.zeros(N-1)
    m = (S - 1)/(S + 1)
    traces, film = np.zeros((len(sondes), nt)), []
    for n in range(nt):
        a0, a1 = E[0], E[1]
        H += S*(E[1:] - E[:-1])
        if sur_H:
            sur_H(H, n)
        E[1:-1] += S*(H[1:] - H[:-1])
        sur_E(E, n)
        E[0] = a1 + m*(E[1] - a0)
        for k, i in enumerate(sondes):
            traces[k, n] = E[i]
        if n in images:
            film.append(E.copy())
    return traces, film


def spectre(signal, dt, n=2**16):
    """Fréquences et module du spectre, normalisé à 1 au maximum."""
    A = abs(np.fft.rfft(signal, n))
    return np.fft.rfftfreq(n, dt), A/max(A.max(), 1e-300)
