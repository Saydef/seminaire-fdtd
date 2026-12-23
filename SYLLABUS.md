# Séminaire doctoral FDTD : syllabus

Pr Soufiane El Adraoui, Département de Physique, Faculté des Sciences de Tétouan, Université Abdelmalek Essaâdi

**4 chapitres, 4 séances de 3 h, 4 ateliers en Python.**

## Fil directeur

Choisir un modèle, le discrétiser, le faire calculer, le vérifier contre une solution connue, puis seulement l'interpréter.

## Chapitres

| | Chapitre | Contenu | Atelier |
|---|---|---|---|
| 1 | De la nature à la grille | Phénomènes et modèles ; vérifier et valider ; différences finies ; équations de Maxwell ; cellule de Yee ; condition CFL en 3D, 2D et 1D | Ordres d'erreur, rotationnel et divergence discrets, pas de temps maximal |
| 2 | Propager une onde en 1D, 2D et 3D | Modes TMz et TEz ; champs d'excitation ; PEC, PMC, Mur ; dispersion ; nappe gaussienne ; onde cylindrique ; onde sphérique | Solveurs 1D et 2D, réflexion aux bords, chronométrage, onde sphérique dans un cube |
| 3 | Sources, milieux et lame | Types de sources et usages ; types de milieux ; matériau sur la grille ; lame isotrope et absorbante | Trois façons d'injecter une onde ; **problème : R, T et A d'une lame de 0 à 20 GHz, FDTD contre analytique** |
| 4 | Cristaux et milieux aimantés | Tenseur de permittivité, déviation du faisceau ; rotations de Faraday et de Kerr ; autres effets | Lame anisotrope, hélice de Faraday, rotation de Kerr |

## Déroulement d'une séance (180 min)

| | Chapitre 1 | Chapitre 2 | Chapitre 3 | Chapitre 4 |
|---|---|---|---|---|
| Exposé et démonstrations | 74 min | 74 min | 59 min | 52 min |
| Atelier | 75 min | 75 min | 90 min | 80 min |
| Pauses de réflexion | 16 min | 16 min | 16 min | 16 min |
| Pause | 10 min | 10 min | 10 min | 10 min |
| Bilan | 5 min | 5 min | 5 min | 22 min |

Une **pause de réflexion** dure 4 minutes : une minute seul, deux minutes à deux, puis en commun. La question n'a pas toujours de réponse unique.

## À rendre

Le problème de l'atelier 3 : le notebook complété, avec une demi-page d'interprétation.

## Références

- A. Z. Elsherbeni et V. Demir, *The Finite-Difference Time-Domain Method for Electromagnetics with MATLAB Simulations*, 2e éd., SciTech/IET, 2016.
- K. S. Yee, *Numerical solution of initial boundary value problems involving Maxwell's equations in isotropic media*, IEEE Trans. Antennas Propag., 1966.
- G. Mur, *Absorbing boundary conditions for the finite-difference approximation of the time-domain electromagnetic-field equations*, IEEE Trans. Electromagn. Compat., 1981.
