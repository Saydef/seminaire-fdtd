
# Séminaire doctoral — Computational Electromagnetics / FDTD

## Format retenu

**5 séances × 3 h = 15 h**  
Support : **JupyterLab / navigateur**  
Langage : **Python**  
Reproductibilité : **Git + GitHub**

Le séminaire est construit autour de deux versions parallèles :

- **Version enseignant privée** : extrêmement détaillée, avec dérivations, notes orales, réponses, solutions, erreurs fréquentes et extensions recherche.
- **Version étudiant GitHub** : synthétique, avec notions essentielles, équations clés, figures, questions de réflexion et accès aux ateliers guidés.

## Fil directeur

**Physique → Électromagnétisme → Modélisation → FDTD → Python → Validation → GitHub**

## Séances

1. **De la dérivée à l’onde cylindrique** — phénomènes superposés, modèles et solutions ; P1 différences finies, Taylor ; P2 rotationnels, cellule de Yee, modes, Maxwell 1D, PEC, PMC, Mur ; dispersion, temps physique et numérique ; P3 Maxwell 2D et nappe gaussienne ; P4 source localisée et onde cylindrique ; P5 onde sphérique dans un cube.
2. **Les milieux et la lame** — types de milieux ; matériau sur la grille ; lame isotrope, absorbante, anisotrope, face à une gaussienne ou une sinusoïde ; rotations de Faraday et de Kerr, autres effets notables.
3. **Exciter, mesurer, caractériser** — sources, Fourier, réflexion/transmission, paramètres S.
4. **Ouvrir le domaine numérique** — rappel de Mur (vu en séance 1), PML, CPML, guide d’onde et validation.
5. **Observer, diffuser, valider** — NF–FF, antennes filaires, champ diffusé, RCS, performance et reproductibilité.

## Ateliers

1. De la dérivée à l’onde cylindrique (P1 à P4).
2. Une lame face à l’onde : isotrope, absorbante, anisotrope ; approfondissement Faraday et Kerr.
3. Dalle diélectrique : \(R(f)\), \(T(f)\), conservation et Fabry–Pérot.
4. Frontières numériques : PEC / ABC / PML-CPML + guide d’onde.
5. Diffusion et RCS d’une cible canonique.

## Rythme recommandé d’une séance

Les séances 1 et 2 alternent exposé et notebook partie par partie ; leur minutage est à la diapositive 2. Pour les séances 3 à 5 :

- 45 min : cours / concepts
- 25 min : physique et électromagnétisme
- 20 min : dérivation
- 75 min : atelier
- 15 min : restitution et discussion

## Référence principale

A. Z. Elsherbeni & V. Demir, *The Finite-Difference Time-Domain Method for Electromagnetics with MATLAB Simulations*, 2e éd., SciTech/IET, 2016, ISBN 978-1-61353-175-4.

Le livre source n’est pas dupliqué dans ce pack.
