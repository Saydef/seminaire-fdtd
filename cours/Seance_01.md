# Séance 1. De la dérivée à l'onde cylindrique

Cours du séminaire doctoral FDTD. Ceci est la version courte ; la version développée, avec démonstrations, commentaires et discussions, est dans [`Seance_01.pdf`](Seance_01.pdf). Ce texte se lit avant ou après la séance ; l'atelier associé est [`Atelier_01_Doctorant.ipynb`](../ateliers/Atelier_01_Doctorant.ipynb).

**À l'issue de cette séance, vous saurez :**

- approcher une dérivée et prévoir l'erreur commise ;
- écrire un solveur FDTD en une dimension et choisir ses frontières ;
- distinguer un calcul stable d'un calcul précis ;
- passer à deux dimensions et vérifier le résultat contre une référence.

## Sommaire

1. [Espace physique et espace numérique](#1-espace-physique-et-espace-numérique)
2. [P1. Différences finies](#2-p1-différences-finies)
3. [P2. Maxwell de trois dimensions à une](#3-p2-maxwell-de-trois-dimensions-à-une)
4. [Dispersion : la grille a sa propre vitesse](#4-dispersion--la-grille-a-sa-propre-vitesse)
5. [P3. Maxwell en deux dimensions](#5-p3-maxwell-en-deux-dimensions)
6. [P4. Source localisée](#6-p4-source-localisée)
7. [Vérifier et valider](#7-vérifier-et-valider)

## 1. Espace physique et espace numérique

**Modèle, simulation, solution.** Un modèle est une représentation simplifiée, construite pour répondre à une question. Simuler, c'est en dérouler les conséquences. Une solution peut être analytique (exacte pour le modèle), numérique (approchée) ou expérimentale (l'objet réel, avec un instrument). Comparer les deux premières *vérifie* le code ; comparer les deux dernières *valide* le modèle.

![Trois sortes de solutions](figures/solutions.svg)

Tous les phénomènes physiques cohabitent : une antenne rayonne, chauffe, vibre et vieillit en même temps. Nous les voyons comme superposés, et nous n'étudions que ceux dont l'effet est notable, en le justifiant par un rapport sans dimension.

![Cohabitation des phénomènes](figures/cohabitation.svg)

Dans les équations de Maxwell, le champ a une valeur en tout point et à tout instant. Dans un code, il n'en a qu'aux nœuds $x_i = i\Delta x$ et aux instants $t_n = n\Delta t$. Entre deux nœuds, il n'y a rien : la courbe continue affichée à l'écran est une interpolation du logiciel graphique.

Simuler, c'est donc remplacer un modèle par un autre. Du phénomène au résultat, chaque étape perd un peu d'information, et chacune doit pouvoir être contrôlée.

![Du phénomène au résultat](figures/methode.svg)

## 2. P1. Différences finies

### Trois approximations

À partir des valeurs $f_i = f(x_i)$, avec un pas $h$ :

$$
\text{avant : } \frac{f_{i+1}-f_i}{h} \qquad \text{arrière : } \frac{f_i-f_{i-1}}{h} \qquad \text{centrée : } \frac{f_{i+1}-f_{i-1}}{2h}
$$

![Trois sécantes et la tangente](figures/secantes.svg)

### L'erreur, par Taylor

$$
f(x \pm h) = f(x) \pm h f'(x) + \frac{h^2}{2} f''(x) \pm \frac{h^3}{6} f^{(3)}(x) + \dots
$$

En soustrayant les deux développements, les termes pairs disparaissent :

$$
\frac{f(x+h)-f(x-h)}{2h} = f'(x) + \frac{h^2}{6} f^{(3)}(x) + \dots
$$

La différence centrée est d'**ordre 2** : diviser $h$ par deux divise l'erreur par quatre. Les différences avant et arrière sont d'ordre 1.

Le pas ne peut pas être réduit indéfiniment. Quand $h$ devient très petit, on soustrait deux nombres presque égaux et l'arrondi de la machine domine : l'erreur remonte.

## 3. P2. Maxwell de trois dimensions à une

### Pourquoi deux équations suffisent

Seules les équations de Faraday et d'Ampère contiennent une dérivée en temps. La divergence d'un rotationnel étant nulle, les deux lois de Gauss, si elles sont vraies au départ, le restent : ce sont des conditions initiales.

### Développer les rotationnels

$\nabla\times\mathbf E=-\mu\,\partial_t\mathbf H$ et $\nabla\times\mathbf H=\varepsilon\,\partial_t\mathbf E$ donnent six équations :

$$
\begin{aligned}
\mu\,\partial_tH_x &= \partial_zE_y-\partial_yE_z &\qquad \varepsilon\,\partial_tE_x &= \partial_yH_z-\partial_zH_y\\
\mu\,\partial_tH_y &= \partial_xE_z-\partial_zE_x &\qquad \varepsilon\,\partial_tE_y &= \partial_zH_x-\partial_xH_z\\
\mu\,\partial_tH_z &= \partial_yE_x-\partial_xE_y &\qquad \varepsilon\,\partial_tE_z &= \partial_xH_y-\partial_yH_x
\end{aligned}
$$

### Discrétiser l'espace et le temps

![Discrétisation de l'espace](figures/espace.svg)

![Discrétisation du temps](figures/temps.svg)

### La cellule de Yee

$\mathbf E$ au milieu des arêtes, $\mathbf H$ au centre des faces : toutes les dérivées deviennent des différences centrées.

![Cellule de Yee](figures/yee3d.svg)

### D'où vient la condition CFL

En un pas, un nœud n'échange qu'avec ses voisins le long des axes : octaèdre en 3D, losange en 2D, segment en 1D. La boule de rayon $c\Delta t$ doit y tenir, d'où $S\le1/\sqrt3$, $1/\sqrt2$ et $1$.

![Origine de la condition CFL](figures/cfl.svg)

### Passer aux modes 2D, puis 1D

Si rien ne varie selon $z$, les six équations se séparent en deux modes indépendants : TM$_z$ $(E_z,H_x,H_y)$ et TE$_z$ $(H_z,E_x,E_y)$.

![Réduction des équations de Maxwell](figures/reduction.svg)

Si rien ne varie non plus selon $y$, le mode TM$_z$ se réduit au couple :

$$
\frac{\partial H_y}{\partial t} = \frac{1}{\mu} \frac{\partial E_z}{\partial x} \qquad \frac{\partial E_z}{\partial t} = \frac{1}{\varepsilon} \frac{\partial H_y}{\partial x}
$$

Une onde qui va vers $+x$ vérifie $H_y = -E_z/\eta_0$, avec $\eta_0 = \sqrt{\mu_0/\varepsilon_0} \approx 377\ \Omega$.

### Le schéma en une dimension

$E_z$ est placé aux nœuds et aux instants entiers ; $H_y$ est placé entre les nœuds, aux demi-instants. Toutes les différences deviennent centrées, donc d'ordre 2 :

$$
H_y^{n+1/2}(i+\tfrac12) = H_y^{n-1/2}(i+\tfrac12) + \frac{\Delta t}{\mu_0 \Delta x} \left[ E_z^n(i+1) - E_z^n(i) \right]
$$

$$
E_z^{n+1}(i) = E_z^n(i) + \frac{\Delta t}{\varepsilon_0 \Delta x} \left[ H_y^{n+1/2}(i+\tfrac12) - H_y^{n+1/2}(i-\tfrac12) \right]
$$

### L'algorithme

![Boucle FDTD](figures/boucle.svg)

### Stabilité

Le nombre de Courant $S = c\Delta t/\Delta x$ doit rester sous une limite : $1$ en 1D, $1/\sqrt2$ en 2D, $1/\sqrt3$ en 3D pour des mailles égales. En un pas, l'influence d'un nœud ne progresse que d'une cellule ; si l'onde physique va plus loin, la grille ne peut pas la suivre.

![Cône d'influence](figures/cone.svg)

### Frontières

| | PEC | PMC | Mur, premier ordre |
|---|---|---|---|
| Signification | métal parfait | plan de symétrie magnétique | espace ouvert |
| Condition | $E_t = 0$ | $H_t = 0$ | onde sortante seule |
| Au nœud 0 | $E_0 = 0$ | $H_{-1/2} = -H_{1/2}$ | voir ci-dessous |

$$
E_0^{n+1} = E_1^n + \frac{S-1}{S+1} \left( E_1^{n+1} - E_0^n \right)
$$

Avant l'atelier, prévoyez le signe du champ réfléchi dans chaque cas.

## 4. Dispersion : la grille a sa propre vitesse

Une onde de $N_\lambda$ cellules par longueur d'onde se propage sur la grille avec un nombre d'onde $\tilde k$ tel que :

$$
\sin\left( \frac{\pi S}{N_\lambda} \right) = S \sin\left( \frac{\tilde k \Delta x}{2} \right)
$$

Elle est donc légèrement plus lente que $c$, d'autant plus que la grille est grossière.

![Retard de phase](figures/retard.svg)

Quatre temps sont à distinguer :

- le temps **physique**, $d/c$ ;
- le temps **simulé**, $n\Delta t$ ;
- le temps **numérique** d'arrivée, $d/\tilde v_g$, où $\tilde v_g$ est la vitesse de groupe sur la grille ;
- le temps **de calcul**, qui ne dépend que de la machine et du code.

Pour choisir le maillage, on part de la plus haute fréquence présente dans la source :

![Choisir le maillage](figures/maillage.svg)

## 5. P3. Maxwell en deux dimensions

En mode TMz, trois champs suffisent :

$$
\frac{\partial H_x}{\partial t} = -\frac{1}{\mu} \frac{\partial E_z}{\partial y} \qquad \frac{\partial H_y}{\partial t} = \frac{1}{\mu} \frac{\partial E_z}{\partial x} \qquad \frac{\partial E_z}{\partial t} = \frac{1}{\varepsilon} \left( \frac{\partial H_y}{\partial x} - \frac{\partial H_x}{\partial y} \right)
$$

![Grille de Yee en 2D](figures/yee2d.svg)

Une **nappe gaussienne** est un front plan, gaussien selon $x$ et constant selon $y$. Représentée en relief, c'est une bosse qui glisse sous un tapis. Elle ne se déforme pas si les bords latéraux respectent sa symétrie, c'est-à-dire $H_x = 0$ sur ces bords.

## 6. P4. Source localisée

Exciter un seul nœud en 2D revient à placer un fil de courant infini selon $z$. L'énergie se répartit sur un cercle qui grandit, donc l'amplitude décroît.

![Nappe, fil, point](figures/geometries.svg)

La grille n'est pas isotrope : l'onde est ralentie le long des axes et presque pas en diagonale. Avec trop peu de cellules par longueur d'onde, les cercles deviennent légèrement carrés.

![Anisotropie](figures/aniso.svg)

## 7. Vérifier et valider

- **Vérifier** : résout-on correctement les équations ? On compare à Taylor, à une solution exacte, à un code indépendant.
- **Valider** : résout-on les bonnes équations ? Il faut une mesure ou un autre modèle physique.

Une animation plausible n'est pas une preuve. Donnez toujours un écart chiffré par rapport à une référence.

## Questions de réflexion

1. Les équations de Maxwell décrivent-elles la nature, ou notre façon de la décrire ?
2. Raffiner la grille rapproche-t-il toujours de la vérité ?
3. Le PMC n'existe dans aucun matériau courant. Pourquoi son emploi peut-il être légitime ?
4. Une simulation et une mesure se contredisent. Que vérifiez-vous d'abord ?

## Références

- A. Z. Elsherbeni, V. Demir, *The Finite-Difference Time-Domain Method for Electromagnetics with MATLAB Simulations*, 2e éd., SciTech/IET, 2016.
- J. B. Schneider, *Understanding the Finite-Difference Time-Domain Method*, édition en ligne.
- K. S. Yee, « Numerical solution of initial boundary value problems involving Maxwell's equations in isotropic media », *IEEE Trans. Antennas Propag.*, 1966.
- G. Mur, « Absorbing boundary conditions for the finite-difference approximation of the time-domain electromagnetic-field equations », *IEEE Trans. Electromagn. Compat.*, 1981.
