# Une implémentation simple d'EM

Prototype pour deux régressions gaussiennes : 100 observations,
droites y = x et y = 4 + x, variance 1 et proportions 0,5/0,5.
L'initialisation utilise les vrais paramètres.


Pour vérifier contre flexmix :

```r
install.packages("flexmix") 
source("verifier_flexmix.R")
```

La comparaison utilise les mêmes données et la même initialisation.
Vérification sur un échantillon.
