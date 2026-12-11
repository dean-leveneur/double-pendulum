# Double pendule : modélisation du chaos

Projet étudiant (INSA Lyon, avril - juin 2026) de modélisation numérique du chaos déterministe avec un double pendule.

Le notebook `double_pendulum.ipynb` simule le système en résolvant numériquement les équations du mouvement, puis analyse le chaos :
- modélisation linéaire (solution analytique et numérique) et non linéaire, avec comparaison ;
- outils d'analyse : diagramme de bifurcation, temps de retournement, exposant de Lyapunov ;
- étude paramétrique.

## Démo

Animation du double pendule (angles initiaux 110 et 90 degrés), extraite de la vidéo du dépôt.

![Démo double pendule](assets/double-pendulum-demo.gif)

## Lancement

Ouvrir et exécuter le notebook `double_pendulum.ipynb` (Python, NumPy, SciPy, Matplotlib). Intégration numérique par Runge-Kutta 4.

## Résultats

Les animations et les figures sont dans le dépôt :
- `Animation theta10 = 110 theta20 = 90.mp4` et `Animation theta10 = 175 theta20 = 10.mp4` : trajectoires animées pour deux jeux de conditions initiales ;
- heatmaps et diagrammes (exposant de Lyapunov, bifurcation, temps de retournement) en PNG.

## Technos

Python, NumPy, SciPy, Matplotlib, Runge-Kutta 4.
