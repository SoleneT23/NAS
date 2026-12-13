source("em_simple.R")
library(flexmix)

# Meme formule de variance MV dans flexmix.
modele <- FLXMRglm(family = "gaussian")
definir <- modele@defineComponent
masses <- numeric(0)
modele@fit <- function(x, y, w, component) {
  reg <- lm.wfit(x, y, w = w)
  masses <<- c(masses, sum(w))
  definir(list(coef = reg$coefficients,
    sigma = sqrt(sum(w * reg$residuals^2) / sum(w)),
    df = ncol(x) + 1L))
}

reference <- flexmix(y ~ x, data = data.frame(x, y), k = 2,
  cluster = p0, model = modele,
  control = list(classify = "weighted", tolerance = 1e-10,
                 iter.max = 2000, verbose = 0))

p <- parameters(reference)
dernieres_masses <- tail(masses, 2)
resultat_flexmix <- data.frame(
  proportion = dernieres_masses / sum(dernieres_masses),
  constante = as.numeric(p["coef.(Intercept)", ]),
  pente = as.numeric(p["coef.x", ]),
  variance = as.numeric(p["sigma", ])^2)
resultat_flexmix <- resultat_flexmix[order(resultat_flexmix$constante), ]
rownames(resultat_flexmix) <- NULL

print(resultat_flexmix, digits = 6)
ecart <- max(abs(as.matrix(resultat_perso) - as.matrix(resultat_flexmix)))
cat("Ecart maximal sur les parametres :", ecart, "\n")
cat("Mises a jour, perso / flexmix :", iteration, "/", reference@iter, "\n")
stopifnot(ecart < 1e-10, iteration == reference@iter, reference@converged,
          abs(L - as.numeric(logLik(reference))) < 1e-10)
