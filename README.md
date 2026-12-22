# Séminaire doctoral FDTD

Construire, vérifier et utiliser un solveur FDTD en Python. Cinq séances de 3 h.

Pr Soufiane El Adraoui, Département de Physique, Faculté des Sciences de Tétouan, Université Abdelmalek Essaâdi

![Nappe gaussienne et onde cylindrique calculées en FDTD](images/apercu.png)

## Programme

| Séance | Cours | Présentation | Atelier |
|---|---|---|---|
| 1. De la dérivée à l’onde cylindrique | [cours](cours/Seance_01.md), [PDF](cours/Seance_01.pdf) | `presentations/etudiant/Seance_01.html` | [atelier 1](ateliers/Atelier_01_Doctorant.ipynb) |
| 2. Les milieux et la lame | [PDF](cours/Seance_02.pdf), [notebook](cours/Seance_02.ipynb) | `Seance_02.html` | [atelier 2](ateliers/Atelier_02_Doctorant.ipynb) |
| 3. Sources, Fourier et caractérisation *(en préparation)* | [notebook](cours/Seance_03.ipynb) | `Seance_03.html` | [atelier 3](ateliers/Atelier_03_Doctorant.ipynb) |
| 4. Frontières ouvertes, PML/CPML et guide *(en préparation)* | [notebook](cours/Seance_04.ipynb) | `Seance_04.html` | [atelier 4](ateliers/Atelier_04_Doctorant.ipynb) |
| 5. Champ lointain, diffusion et RCS *(en préparation)* | [notebook](cours/Seance_05.ipynb) | `Seance_05.html` | [atelier 5](ateliers/Atelier_05_Doctorant.ipynb) |

Le détail est dans le [syllabus](SYLLABUS.md).

## Démarrer

```bash
git clone <adresse-du-depot>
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
git commit -m "atelier 1 : nappe 2D vérifiée contre le code 1D"
```

## Contenu

- `cours/` : textes et notebooks de cours, figures
- `presentations/` : diapositives avec simulations en direct
- `ateliers/` : notebooks à compléter
- `fdtd/` : constantes, contrôles, figures, bords 2D, outils du mode TE, milieu aimanté et cube 3D

Les polices embarquées (Source Serif 4, Source Sans 3, Source Code Pro) sont sous licence SIL OFL, voir `presentations/vendor/LICENCES_POLICES.txt`.
