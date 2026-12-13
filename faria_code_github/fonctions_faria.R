if (!requireNamespace("flexmix", quietly = TRUE)) {
  stop('Installer flexmix avec install.packages("flexmix").')
}
library(flexmix)

verite_faria <- function() {
  data.frame(groupe = 1:2, pi = c(0.5, 0.5),
             beta0 = c(0, 4), beta1 = c(1, 1),
             sigma = c(1, 1), sigma2 = c(1, 1))
}

simuler_faria <- function(n = 100L, graine = 20261212L,
                         verite = verite_faria()) {
  set.seed(graine)
  u <- runif(n)
  z <- ifelse(u < verite$pi[1], 1L, 2L)
  x <- runif(n, min = -1, max = 3)
  bruit <- rnorm(n, mean = 0, sd = verite$sigma[z])
  y <- verite$beta0[z] + verite$beta1[z] * x + bruit
  data.frame(x = x, y = y, z_vrai = z)
}

# Probabilites initiales calculees avec les vrais parametres.
posterieurs_initiaux <- function(donnees, verite = verite_faria()) {
  densites <- matrix(0, nrow = nrow(donnees), ncol = 2)
  for (j in 1:2) {
    moyenne <- verite$beta0[j] + verite$beta1[j] * donnees$x
    densites[, j] <- verite$pi[j] * dnorm(donnees$y, moyenne, verite$sigma[j])
  }
  stopifnot(all(is.finite(densites)), all(rowSums(densites) > 0))
  p0 <- densites / rowSums(densites)
  colnames(p0) <- c("groupe1", "groupe2")
  p0
}

# Adaptation de flexmix : variance MV = somme(w * residus^2) / somme(w).
modele_gaussien_mv <- function(journal) {
  modele <- FLXMRglm(family = "gaussian")
  construire_composante <- modele@defineComponent
  modele@fit <- function(x, y, w, component) {
    regression <- lm.wfit(x, y, w = w)
    if (regression$rank < ncol(x)) stop("Regression de rang insuffisant.")
    variance <- sum(w * regression$residuals^2) / sum(w)
    if (!is.finite(variance) || variance <= 0) {
      stop("Variance non strictement positive : composante degeneree.")
    }
    journal$masses <- c(journal$masses, sum(w))
    construire_composante(list(coef = regression$coefficients,
      sigma = sqrt(variance), df = ncol(x) + 1L))
  }
  modele
}

log_vraisemblance <- function(donnees, parametres) {
  densites <- matrix(0, nrow = nrow(donnees), ncol = 2)
  for (j in 1:2) {
    moyenne <- parametres$beta0[j] + parametres$beta1[j] * donnees$x
    densites[, j] <- parametres$pi[j] *
      dnorm(donnees$y, moyenne, parametres$sigma[j])
  }
  sum(log(rowSums(densites)))
}

ajuster_faria <- function(donnees, p0, algorithme = c("EM", "CEM", "SEM"),
                         iterations_max = 2000L, graine = 1001L) {
  algorithme <- match.arg(algorithme)
  classification <- switch(algorithme, EM = "weighted", CEM = "CEM", SEM = "SEM")
  tolerance <- if (algorithme == "SEM") 0 else 1e-10
  journal <- new.env(parent = emptyenv())
  journal$masses <- numeric(0)
  modele <- modele_gaussien_mv(journal)

  set.seed(graine)
  fit <- flexmix(y ~ x, data = donnees[, c("x", "y")], k = 2L,
    cluster = p0, model = modele,
    control = list(classify = classification, tolerance = tolerance,
      iter.max = as.integer(iterations_max), minprior = 0.01, verbose = 0))

  if (fit@k != 2L) stop("Une composante a ete supprimee : essai non comparable.")
  if (algorithme != "SEM" && !fit@converged) {
    stop("Le seuil d'arret n'a pas ete atteint avant iterations_max.")
  }
  if (algorithme == "SEM" && fit@control@classify != "SEM") {
    stop("Cette version transforme SEM en un autre mode : verifier sa sortie.")
  }
  if (length(journal$masses) != 2L * fit@iter) {
    stop("Nombre d'etapes M inattendu : verifier la version de flexmix.")
  }

  # Parametres et proportions de la derniere etape M.
  p <- as.matrix(parameters(fit))
  masses <- tail(journal$masses, 2L)
  est <- data.frame(groupe = 1:2, pi = masses / sum(masses),
    beta0 = as.numeric(p["coef.(Intercept)", ]),
    beta1 = as.numeric(p["coef.x", ]),
    sigma = as.numeric(p["sigma", ]))
  est$sigma2 <- est$sigma^2

  # Le groupe 1 est celui de plus petite constante.
  est <- est[order(est$beta0), ]
  est$groupe <- 1:2
  rownames(est) <- NULL
  ll <- log_vraisemblance(donnees, est)
  if (!is.finite(ll) || abs(ll - as.numeric(logLik(fit))) > 1e-6) {
    stop("Les parametres extraits ne correspondent pas au dernier etat ajuste.")
  }
  list(modele = fit, parametres = est, iterations = as.integer(fit@iter),
       log_vraisemblance = ll)
}

comparer_faria <- function(donnees, verite = verite_faria(), graine = 1000L) {
  p0 <- posterieurs_initiaux(donnees, verite)
  em <- ajuster_faria(donnees, p0, "EM", graine = graine + 1L)
  cem <- ajuster_faria(donnees, p0, "CEM", graine = graine + 2L)
  sem <- ajuster_faria(donnees, p0, "SEM", iterations_max = em$iterations,
                      graine = graine + 3L)
  list(EM = em, CEM = cem, SEM = sem)
}

table_parametres <- function(resultats) {
  tab <- data.frame()
  for (nom in names(resultats)) {
    lignes <- data.frame(algorithme = nom, resultats[[nom]]$parametres)
    tab <- rbind(tab, lignes)
  }
  rownames(tab) <- NULL
  tab
}

table_iterations <- function(resultats) {
  tab <- data.frame(algorithme = names(resultats), iterations = 0L,
    interpretation = c("seuil atteint", "seuil atteint", "budget fixe egal a EM"),
    row.names = NULL)
  for (i in seq_along(resultats)) {
    tab$iterations[i] <- resultats[[i]]$iterations
  }
  tab
}
