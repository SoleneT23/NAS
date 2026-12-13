# Comparaison EM, CEM et SEM

Reproduction partielle de Faria et Soromenho (2010), avec R et `flexmix` :
deux droites parallèles, 100 observations, proportions 0,5/0,5,
départ aux vrais paramètres et 200 réplications.

## Fichiers

- `fonctions_faria.R` : simulation des données et ajustement des trois algorithmes avec `flexmix`, en utilisant la variance du maximum de vraisemblance.
- `02_repetitions.R` : lance les 200 simulations et calcule les biais, les MSE et les nombres moyens d'itérations.
- `03_comparer_faria.R` : compare les biais et les MSE au tableau 4 de l'article et produit les tableaux et graphiques.
- `references/` : valeurs de référence du tableau 4.

## Exécution

Lancer :

```r
install.packages("flexmix")
source("02_repetitions.R", encoding = "UTF-8")
source("03_comparer_faria.R", encoding = "UTF-8")
```

Les sorties sont créées dans `resultats/`, ignoré par Git.
SEM utilise le même nombre d'itérations qu'EM. La MRSEP n'est pas calculée.

Vérifié avec R 4.5.0 et `flexmix` 2.3-21.

Référence : Faria et Soromenho (2010), *Fitting mixtures of linear regressions*.
https://doi.org/10.1080/00949650802590261
