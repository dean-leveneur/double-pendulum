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

Ouvrir et exécuter le notebook `double_pendulum.ipynb` (Python, NumPy, SciPy, Matplotlib). Intégration numérique par solve_ivp (RK45) et Velocity-Verlet.

## Tests

Le module `pendule.py` reprend la physique du notebook (équations linéaires et non linéaires, solution analytique, coordonnées, énergies, Velocity-Verlet) avec les paramètres en arguments, et ajoute un intégrateur Runge-Kutta 4 classique. Les tests pytest dans `tests/` vérifient les équations sur des valeurs calculées à la main, la conservation de l'énergie, et l'accord entre RK4, solve_ivp et la solution analytique. Le notebook lui-même n'est pas modifié.

```bash
pip install -r requirements-test.txt
python -m pytest
```

Les tests sont aussi lancés automatiquement à chaque push (GitHub Actions, `.github/workflows/ci.yml`).

## Résultats

Les animations et les figures sont dans le dépôt :
- `Animation theta10 = 110 theta20 = 90.mp4` et `Animation theta10 = 175 theta20 = 10.mp4` : trajectoires animées pour deux jeux de conditions initiales ;
- heatmaps et diagrammes (exposant de Lyapunov, bifurcation, temps de retournement) en PNG.

## Technos

Python, NumPy, SciPy, Matplotlib, solve_ivp (RK45), Velocity-Verlet, Runge-Kutta 4.
