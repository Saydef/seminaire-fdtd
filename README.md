# Séminaire doctoral FDTD

Construire, vérifier et utiliser un solveur FDTD en Python. Quatre chapitres, quatre ateliers, quatre séances de 3 h.

Pr Soufiane El Adraoui, Département de Physique, Faculté des Sciences de Tétouan, Université Abdelmalek Essaâdi

![Nappe gaussienne et onde cylindrique calculées en FDTD](images/apercu.png)

## Programme

| Chapitre | Cours | Présentation | Atelier |
|---|---|---|---|
| 1. De la nature à la grille | [PDF](cours/Chapitre_1.pdf) | [en ligne](https://saydef.github.io/seminaire-fdtd/presentations/etudiant/Chapitre_01.html) | [atelier 1](ateliers/Atelier_01_Doctorant.ipynb) |
| 2. Propager une onde en 1D, 2D et 3D | [PDF](cours/Chapitre_2.pdf) | [en ligne](https://saydef.github.io/seminaire-fdtd/presentations/etudiant/Chapitre_02.html) | [atelier 2](ateliers/Atelier_02_Doctorant.ipynb) |
| 3. Sources, milieux et lame | [PDF](cours/Chapitre_3.pdf) | [en ligne](https://saydef.github.io/seminaire-fdtd/presentations/etudiant/Chapitre_03.html) | [atelier 3](ateliers/Atelier_03_Doctorant.ipynb) |
| 4. Cristaux et milieux aimantés | [PDF](cours/Chapitre_4.pdf) | [en ligne](https://saydef.github.io/seminaire-fdtd/presentations/etudiant/Chapitre_04.html) | [atelier 4](ateliers/Atelier_04_Doctorant.ipynb) |

L’atelier 3 se termine par un **problème** : calculer la réflexion, la transmission et l’absorption d’une lame de 0 à 20 GHz, et les comparer à la solution analytique.

Le détail est dans le [syllabus](SYLLABUS.md).

## Démarrer

```bash
git clone https://github.com/Saydef/seminaire-fdtd.git
cd seminaire-fdtd
conda env create -f environment.yml
conda activate fdtd-course
jupyter lab
```

Sans conda : `pip install -r requirements.txt`.

**Présentations** : ouvrir `index.html` dans Chrome ou Edge, sans connexion. Flèches pour avancer, `F` plein écran, `P` pause de l’animation, `G` sommaire.

## Travailler sur un atelier

1. Écrire la prédiction physique avant d’exécuter.
2. Compléter les cellules `TODO`.
3. Lire les contrôles : `OK` ou `À REVOIR`.
4. Conclure par un écart chiffré à une référence.
5. Enregistrer dans Git avec un message qui dit le résultat :

```bash
git add ateliers/Atelier_01_Doctorant.ipynb
git commit -m "atelier 1 : ordre 2 vérifié, limite CFL en 3D"
```

## Contenu

- `cours/` : quatre chapitres en PDF, figures
- `presentations/` : diapositives avec simulations en direct
- `ateliers/` : notebooks à compléter
- `fdtd/` : constantes, contrôles, figures, bords 2D, banc d’essai des sources, mode TE, milieu aimanté et cube 3D

Les polices embarquées (Source Serif 4, Source Sans 3, Source Code Pro) sont sous licence SIL OFL, voir `presentations/vendor/LICENCES_POLICES.txt`.
