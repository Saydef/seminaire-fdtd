"""Figures communes de l'atelier 1 (aucune solution d'exercice ici)."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
from matplotlib.colors import LinearSegmentedColormap

PETROLE, BORDEAUX, OCRE, GRIS = "#0e4a56", "#9b2c3f", "#a37a24", "#5c6b73"
CHAMP = LinearSegmentedColormap.from_list("champ", ["#093640", "#488896", "#cbdee2", "#eff3f4", "#f1d6db", "#c75e70", "#741428"])
plt.rcParams.update({
    "figure.dpi": 120, "font.size": 10.5, "axes.edgecolor": "#b6c3c7", "axes.labelcolor": "#1b2733",
    "axes.prop_cycle": plt.cycler(color=[PETROLE, BORDEAUX, OCRE, GRIS]), "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "grid.color": "#e2e8ea", "xtick.color": GRIS,
    "ytick.color": GRIS, "legend.frameon": False, "axes.titleweight": "bold", "axes.titlesize": 11,
})


def trace_1d(x, Ez, Hy, eta0, titre="", ax=None, ylim=1.1):
    """Ez et eta0*Hy sur le même axe : Ez aux nœuds, Hy entre les nœuds."""
    ax = ax or plt.subplots(figsize=(8, 3))[1]
    dx = x[1] - x[0]
    ax.plot(x, Ez, label=r"$E_z$", color=PETROLE, lw=2)
    ax.plot(x[:-1] + dx/2, eta0*Hy, "--", label=r"$\eta_0 H_y$", color=BORDEAUX, lw=1.6)
    ax.set(title=titre, xlabel="x [m]", ylim=(-ylim, ylim), xlim=(x[0], x[-1]))
    ax.legend(loc="upper right")
    return ax


def surface(Ez, dx, titre="", zlim=1.0, ax=None):
    """Le champ Ez(x, y) représenté comme un relief (« tapis »)."""
    nx, ny = Ez.shape
    X, Y = np.meshgrid(np.arange(nx)*dx, np.arange(ny)*dx, indexing="ij")
    if ax is None:
        ax = plt.figure(figsize=(7, 5)).add_subplot(projection="3d")
    ax.plot_surface(X, Y, Ez, cmap=CHAMP, vmin=-zlim, vmax=zlim,
                    rcount=70, ccount=70, linewidth=0, antialiased=True)
    ax.set(xlabel="x [m]", ylabel="y [m]", zlabel=r"$E_z$", zlim=(-zlim, zlim), title=titre)
    ax.view_init(elev=32, azim=-62)
    return ax


def animation_surface(images, dx, zlim=1.0, intervalle=60):
    """Animation 3D d'une liste de champs. Dans Jupyter : HTML(anim.to_jshtml())."""
    ax = plt.figure(figsize=(6.4, 4.6)).add_subplot(projection="3d")

    def dessine(k):
        ax.clear()
        surface(images[k], dx, f"image {k+1}/{len(images)}", zlim, ax)

    anim = FuncAnimation(ax.figure, dessine, frames=len(images), interval=intervalle)
    plt.close(ax.figure)
    return anim
