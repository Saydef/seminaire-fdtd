"""Conditions aux bords pour Ez en 2D (mode TMz), appliquées APRES la mise à jour de Ez.

bords = (gauche, droite, bas, haut), chacun parmi "PEC", "PMC", "MUR".
Le cas "PMC" est déjà traité dans la mise à jour de Ez (champ H image).
"""


def appliquer_bords(Ez, Ez_avant, S, bords):
    m = (S - 1)/(S + 1)
    gauche, droite, bas, haut = bords
    for cote, b, v in ((bas, 0, 1), (haut, -1, -2)):
        if cote == "PEC":
            Ez[:, b] = 0
        elif cote == "MUR":
            Ez[:, b] = Ez_avant[:, v] + m*(Ez[:, v] - Ez_avant[:, b])
    for cote, b, v in ((gauche, 0, 1), (droite, -1, -2)):
        if cote == "PEC":
            Ez[b, :] = 0
        elif cote == "MUR":
            Ez[b, :] = Ez_avant[v, :] + m*(Ez[v, :] - Ez_avant[b, :])
    return Ez
