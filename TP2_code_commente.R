library(FactoMineR)                         # package pour executer les méthodes factorielle
library(cluster)                            # package contenant de fonctions fournissant des partitions de données
library(fpc)                                # on a besoin de ce package pour calculer ARI (indice de Rand ajusté) rand_index(cluster1, cluster2)
library(tidymodels)
library(tidyverse)
library(VarSelLCM)
library(ggplot2)
library(cowplot)
library(kableExtra)
library(knitr)
library(pgmm)
library(mclust)
library(GGally)
library(clue)

#### EXERCICE 1 (Mélange de distributions de Poisson)

##### On considère un échantillon $x =(x_1,\ldots,x_n)$ composé de $n$ observations indépendantes $x_i\in\mathbb{N}$. 
##### On suppose que les données sont issues d'un mélange de lois de Poisson à $K$ composantes.

############################################################
# 1) Génération d’un mélange de Poisson
############################################################

generer_melange_poisson <- function(n, pi, lambda) {
  # n : taille de l’échantillon
  # pi : proportions des classes
  # lambda : paramètres des lois de Poisson
  
  K <- length(pi) # nombre de classes
  if (length(lambda) != K) stop("pi et lambda doivent être de même longueur")
  
  # Variable latente (classe)
  z <- sample(1:K, size = n, replace = TRUE, prob = pi)
  
  # Génération conditionnelle
  x <- rpois(n, lambda[z])
  
  return(list(x = x, z = z))
}

############################################################
# Exemple
############################################################

set.seed(123)
echantillon <- generer_melange_poisson(
  n = 100, 
  pi = c(0.4, 0.6), 
  lambda = c(2, 7)
)

head(echantillon$x)
head(echantillon$z)

# Interprétation :
# Z_i = classe latente
# X_i | Z_i=k ~ Poisson(lambda_k)


############################################################
# 2) Estimation par EM
############################################################

# Rappel :
# On cherche à maximiser :
# log L(theta) = sum log( sum_k pi_k * P(x_i | lambda_k) )
# -> non maximisable directement => EM

EM_poisson <- function(x, K, tol = 1e-6, max_iter = 100) {
  n <- length(x)
  
  # Initialisation
  pi_k <- rep(1/K, K)
  lambda_k <- runif(K, min = mean(x)/2, max = mean(x)*2)
  
  loglik_prev <- -Inf
  
  for (iter in 1:max_iter) {
    
    ### ----- E-step -----
    # t_ik = P(Z_i = k | X_i)
    t_ik <- sapply(1:K, function(k) pi_k[k] * dpois(x, lambda_k[k]))
    t_ik <- t_ik / rowSums(t_ik)
    
    ### ----- M-step -----
    # Mise à jour des paramètres
    pi_k <- colMeans(t_ik)
    lambda_k <- colSums(t_ik * x) / colSums(t_ik)
    
    ### ----- Log-vraisemblance -----
    loglik <- sum(log(rowSums(
      sapply(1:K, function(k) pi_k[k] * dpois(x, lambda_k[k]))
    )))
    
    # Critère d’arrêt : différence faible de log-vraisemblance
    if (abs(loglik - loglik_prev) < tol) break
    loglik_prev <- loglik
  }
  
  list(
    pi = pi_k,
    lambda = lambda_k,
    loglike = loglik,
    t_ik = t_ik
  )
}

# Interprétation :
# t_ik = probabilité d’appartenance (clustering flou)
# lambda_k = moyenne pondérée des x_i par t_ik


###############################################################################
# Initialisations multiples car l'algorithme EM est sensible à l'initialisation
###############################################################################

multi.EM <- function(x, K, nbinit = 10, tol = 1e-6) {
  res_list <- replicate(nbinit, EM_poisson(x, K, tol = tol), simplify = FALSE)
  best <- res_list[[which.max(sapply(res_list, function(r) r$loglike))]]
  return(best)
}

############################################################
# Exemple
############################################################

set.seed(123)
sim <- generer_melange_poisson(200, pi = c(0.3, 0.7), lambda = c(2, 6))

res_multi <- multi.EM(sim$x, K = 2)

# Paramètres estimés
res_multi$pi
res_multi$lambda

# Interprétation :
# Les paramètres estimés sont proches des vrais paramètres
# -> validation de l’algorithme EM


############################################################
# 3) Partition MAP
############################################################

partition_MAP <- function(t_ik) {
  apply(t_ik, 1, which.max)
}


############################################################
# Exemple
############################################################
res <- multi.EM(sim$x, K = 2)
z_hat <- partition_MAP(res$t_ik)

head(z_hat)

# Interprétation :
# Les quantités t_ik représentent les probabilités d’appartenance
# de l’observation i à la classe k (classification probabiliste).
# La règle du MAP consiste à attribuer chaque observation à la classe
# la plus probable, ce qui conduit à une partition "dure".


############################################################
# 4) Sélection de modèle (BIC / ICL)
############################################################

selection_modele_poisson <- function(x, Kmax = 5, crit = "BIC", nbinit = 10) {
  n <- length(x)
  resultats <- list()
  bic_vals <- icl_vals <- numeric(Kmax)
  
  for (K in 1:Kmax) {
    res <- multi.EM(x, K, nbinit = nbinit)
    
    loglike <- res$loglike
    t_ik <- res$t_ik
    
    # Nombre de paramètres
    n_param <- (K - 1) + Kmax   # (K-1) pour les π, K pour les λ
    
    # Critères
    bic <- loglike - 0.5 * n_param * log(n)
    icl <- bic + sum(t_ik * log(t_ik))  # pénalisation entropie
    
    resultats[[K]] <- list(
      K = K,
      pi = res$pi,
      lambda = res$lambda,
      loglike = loglike,
      t_ik = t_ik,
      z_hat = partition_MAP(t_ik),
      BIC = bic,
      ICL = icl
    )
    
    bic_vals[K] <- bic
    icl_vals[K] <- icl
  }
  
  best_K <- which.max(if (crit == "BIC") bic_vals else icl_vals)
  resultats[[best_K]]
}

############################################################
# Exemple final
############################################################

set.seed(123)

sim <- generer_melange_poisson(300, pi = c(0.4, 0.6), lambda = c(3, 7))
res_final <- selection_modele_poisson(sim$x, Kmax = 4, crit = "BIC")

# Tableau des paramètres estimés
df_param <- data.frame(
  Classe = 1:res_final$K,
  Proportion = round(res_final$pi, 3),
  Lambda = round(res_final$lambda, 3)
)
knitr::kable(df_param, caption = "Paramètres estimés du modèle sélectionné")

# Partition MAP
z_hat_head <- head(res_final$z_hat, 20)
knitr::kable(
  data.frame(Observation = 1:20, Classe_MAP = z_hat_head),
  caption = "Partition MAP des 20 premières observations"
)

# Probabilités d'appartenance
t_ik_head <- round(head(res_final$t_ik, 10), 3)
knitr::kable(
  as.data.frame(t_ik_head),
  caption = "Probabilités d'appartenance (10 premières lignes)"
)

# Critères de sélection
crit <- data.frame(
  Log_vraisemblance = round(res_final$loglike, 2),
  BIC = round(res_final$BIC, 2),
  ICL = round(res_final$ICL, 2)
)
knitr::kable(crit, caption = "Critères de sélection du modèle")


############################################################
# Interprétation finale
############################################################

# Le critère BIC sélectionne généralement le bon nombre de classes.
# Les paramètres estimés sont proches des vrais paramètres.
# Les probabilités t_ik proches de 0 ou 1 indiquent des classes bien séparées.

# Différence BIC / ICL :
# - BIC : qualité d’ajustement
# - ICL : favorise des classes bien séparées (pénalise l’incertitude)


#### EXERCICE 2 (Classification de cafés)

##### On dispose de données décrivant 43 cafés à partir de 12 variables quantitatives (mesures chimiques).
##### L’objectif est de proposer une typologie des cafés à partir de ces variables.

############################################################
# 1) Chargement des données
############################################################

data("coffee")
coffee$Variety <- factor(coffee$Variety)
str(coffee)

# Variables utilisées pour le clustering : variables quantitatives
dataToCluster <- coffee[, 3:14]

# Nuage de points entre les premières variables quantitatives
plot(dataToCluster[, 1:10])

# Interprétation :
# - 43 observations (cafés)
# - 12 variables quantitatives (mesures chimiques)
# - 2 variables qualitatives : variété (Arabica / Robusta) et le pays d'origine.
# - seules les variables quantitatives sont utilisées pour le clustering

# Observation des relations entre variables
# Certaines paires de variables semblent liées (nuage allongé) :
# - pH value et Free acid
# - Caffeine et Isochlorogenic Acid
# - Fat et Trigonelline
# - Fat et Caffeine
#
# Cela suggère la présence de corrélations entre variables.

# Vérification avec la matrice de corrélation
matrice_de_correlation <- cor(dataToCluster)
symnum(matrice_de_correlation)

# Interprétation :
# - certaines variables sont fortement corrélées
# - il y a donc de la redondance d'information
# -> cela justifie l'utilisation d'une ACP


############################################################
# 2) Visualisation des données
############################################################

# Les variables utilisées pour le clustering étant quantitatives,
# on utilise une ACP pour résumer l'information et visualiser
# les observations dans un espace de plus faible dimension.

# Country et Variety sont conservées comme variables qualitatives illustratives
res_pca <- PCA(coffee, scale.unit = TRUE, graph = FALSE, quali.sup = 1:2)

# Projection des individus sur le premier plan factoriel
plot(res_pca, choix = "ind")

# Visualisation des individus en distinguant les variétés
layout(matrix(c(1, 2), 1, 2, byrow = TRUE))

plot(res_pca$ind$coord[, 1:2],
     xlab = "Axe 1 - ACP", ylab = "Axe 2 - ACP",
     col = coffee$Variety,
     main = "Projection des cafés selon la variété")
legend("bottomright", legend = levels(coffee$Variety), pch = 1, col = 1:length(levels(coffee$Variety)))

plot(res_pca$ind$coord[, 1:2],
     xlab = "Axe 1 - ACP", ylab = "Axe 2 - ACP",
     col = as.numeric(as.factor(coffee$Country)),
     main = "Projection des cafés selon l'origine")

# Interprétation :
# - On projette les données dans un espace de dimension réduite
# - Cela permet de visualiser une éventuelle structure de groupes
# - On regarde si les cafés Arabica et Robusta semblent séparés
# - Si les groupes se recouvrent peu sur le graphique, cela suggère
#   que la variété explique une partie de la structure des données


############################################################
# 3) Modèle des classes latentes (VarSelLCM)
############################################################

# Sélection par BIC
res_bic <- VarSelCluster(dataToCluster, gvals = 1:6, crit.varsel = "BIC")
summary(res_bic)

# Sélection par ICL
res_icl <- VarSelCluster(dataToCluster, gvals = 1:6, crit.varsel = "MICL")
summary(res_icl)

# Autre solution : res_icl <- VarSelCluster(dataToCluster, gvals = 1:8, vbleSelec = FALSE, crit.varsel = "ICL")

# Nombre de classes retenu
table(fitted(res_bic))
table(fitted(res_icl))

# Comparaison avec Variety
table(Vérité = coffee$Variety, Clustering = fitted(res_bic))
table(Vérité = coffee$Variety, Clustering = fitted(res_icl))

# Comparaison entre BIC et ICL
Matrice_de_confusion <- table(fitted(res_bic), fitted(res_icl))
kable(Matrice_de_confusion, caption = "Cluster BIC vs cluster MICL")


# Difficile à lire car les numéros des clusters sont arbitraires. On peut tenter de réétiqueter :

# Réaffectation des clusters BIC
conf_bic <- table(coffee$Variety, res_bic@partitions@zMAP)
map_bic <- solve_LSAP(conf_bic, maximum = TRUE)
clusters_bic_relab <- as.integer(map_bic[res_bic@partitions@zMAP])

# Réaffectation des clusters ICL
conf_icl <- table(coffee$Variety, res_icl@partitions@zMAP)
map_icl <- solve_LSAP(conf_icl, maximum = TRUE)
clusters_icl_relab <- as.integer(map_icl[res_icl@partitions@zMAP])

# Matrices de confusion
cat("\nMatrice de confusion : Vérité vs Clustering BIC (réétiqueté)\n")
print(table(Vérité = coffee$Variety, Clustering = clusters_bic_relab))

cat("\nMatrice de confusion : Vérité vs Clustering ICL (réétiqueté)\n")
print(table(Vérité = coffee$Variety, Clustering = clusters_icl_relab))

cat("\nComparaison entre partitions BIC et ICL (réétiquetées)\n")
print(table(BIC = clusters_bic_relab, ICL = clusters_icl_relab))

# Indice de Rand ajusté
adjustedRandIndex(fitted(res_bic), fitted(res_icl))

layout(matrix(c(1, 2), 1, 2, byrow = TRUE))

# Clustering BIC
classes_bic <- sort(unique(fitted(res_bic)))
plot(res_pca$ind$coord[, 1:2],
     xlab = "Axe 1 - ACP", ylab = "Axe 2 - ACP",
     col = fitted(res_bic),
     pch = 19,
     main = "Clusters : critère BIC")
legend("bottomright",
       legend = paste("Classe", classes_bic),
       pch = 19,
       col = classes_bic)

# Clustering MICL
classes_micl <- sort(unique(fitted(res_icl)))
plot(res_pca$ind$coord[, 1:2],
     xlab = "Axe 1 - ACP", ylab = "Axe 2 - ACP",
     col = fitted(res_icl),
     pch = 19,
     main = "Clusters : critère MICL")
legend("bottomright",
       legend = paste("Classe", classes_micl),
       pch = 19,
       col = classes_micl)

# Graphiques : puissance discriminante des variables
plot(res_bic)
plot(res_icl)


############################################################
# Pertinence des classes obtenues
############################################################

# Pour voir cela, on regarde les distributions des probabilités d’erreur de classement présentées classe par classe.

# BIC
fitted_bic <- fitted(res_bic)
tik_bic <- fitted(res_bic, type = "probability")  
err_bic <- 1 - apply(tik_bic, 1, max)
classe_bic <- factor(fitted_bic)

p_bic <- ggplot(data.frame(Classe = classe_bic, Erreur = err_bic),
                aes(x = Classe, y = Erreur, fill = Classe)) +
  geom_boxplot() +
  ggtitle("Probabilités d'erreur de classement - BIC")

# MICL
fitted_icl <- fitted(res_icl)
tik_icl <- fitted(res_icl, type = "probability")  
err_icl <- 1 - apply(tik_icl, 1, max)
classe_icl <- factor(fitted_icl)

p_icl <- ggplot(data.frame(Classe = classe_icl, Erreur = err_icl),
                aes(x = Classe, y = Erreur, fill = Classe)) +
  geom_boxplot() +
  ggtitle("Probabilités d'erreur de classement - MICL")

plot_grid(p_bic, p_icl)

############################################################
# Interprétation
############################################################

# Les probabilités d'erreur sont faibles dans chaque classe pour les deux approches (BIC et ICL) : les individus sont classés avec une forte confiance.

############################################################
# Modèle de mélange gaussien diagonal
############################################################

# Sélection des variables discriminantes
vd_BIC <- names(sort(res_bic@criteria@discrim, decreasing = TRUE))[1:4]
vd_ICL <- names(sort(res_icl@criteria@discrim, decreasing = TRUE))[1:5]

variables_discriminants <- list(
  vd_BIC = vd_BIC,
  vd_ICL = vd_ICL
)

dataToCluster_vh <- list(
  BIC = cbind(P_BIC = factor(fitted(res_bic)),
              dataToCluster[, variables_discriminants$vd_BIC, drop = FALSE]),
  ICL = cbind(P_ICL = factor(fitted(res_icl)),
              dataToCluster[, variables_discriminants$vd_ICL, drop = FALSE])
)

###### Classification avec critère BIC :

###### classe 1

ggpairs(dataToCluster_vh$BIC[dataToCluster_vh$BIC$P_BIC == 1, -1],
        title = "Classe 1 - BIC")

###### classe 2

ggpairs(dataToCluster_vh$BIC[dataToCluster_vh$BIC$P_BIC == 2, -1],
        title = "Classe 2 - BIC")

###### classe 3

ggpairs(dataToCluster_vh$BIC[dataToCluster_vh$BIC$P_BIC == 3, -1],
        title = "Classe 3 - BIC")

############################################################
# Interprétation
############################################################

# Le modèle utilisé est un mélange gaussien diagonal :
# - les variables sont supposées indépendantes dans chaque classe
# - les matrices de covariance sont diagonales

# Différence BIC / ICL :
# - BIC : privilégie l’ajustement du modèle
# - ICL : pénalise l’incertitude de classification

# Les variables sélectionnées sont celles qui contribuent le plus à la séparation des classes


############################################################
# Interprétation
############################################################

# Le modèle utilisé par VarSelLCM est un mélange gaussien diagonal :
# - les variables sont supposées indépendantes conditionnellement à la classe
# - les matrices de covariance sont diagonales

# Différence entre BIC et MICL :
# - BIC privilégie un bon compromis entre ajustement et complexité du modèle
# - MICL favorise davantage les partitions bien séparées

# Les variables sélectionnées sont celles qui contribuent le plus à la séparation des classes


############################################################
# Vérification des hypothèses du modèle
############################################################

cor(dataToCluster)

# Interprétation :
# - Si certaines variables sont corrélées, l’hypothèse d’indépendance conditionnelle
#   du modèle diagonal est discutable
# - Le modèle diagonal peut alors être moins adapté qu’un modèle gaussien complet


############################################################
# 4) Mélange gaussien complet (mclust)
############################################################

res_mclust <- Mclust(dataToCluster, G = 1:8)
summary(res_mclust)

# mclust explore :
  # plusieurs nombres de classes (G = 1 à 8)
  # plusieurs structures de covariance
# puis sélectionne le meilleur modèle selon le BIC

res_mclust$G

# Le modèle de mélange gaussien sélectionné par le critère BIC est un modèle à 3 classes (modèle VEI, à covariance diagonale et forme égale). Les trois groupes contiennent respectivement 22, 14 et 7 observations. Cette structure est cohérente avec celle obtenue précédemment avec le modèle de classes latentes (BIC), ce qui confirme la robustesse du partitionnement.

############################################################
# Comparaison des partitions
############################################################

adjustedRandIndex(fitted(res_bic), res_mclust$classification)

# Interprétation :
# - ARI proche de 1 : partitions très similaires


############################################################
# Conclusion
############################################################

# - Le modèle VarSelLCM est plus parcimonieux et permet la sélection de variables
# - Le modèle mclust est plus flexible car il autorise des covariances non diagonales
# - Si les variables sont corrélées, mclust peut être plus adapté
# - Si les deux partitions sont proches, cela renforce la robustesse du clustering



#### EXERCICE 3 (Sélection de variables et données manquantes)


############################################################
# 1) Génération des données
############################################################

##### 1) Écrire la fonction \texttt{generdata} qui prend pour argument la taille de l'échantillon $n$, le nombre $r$, le nombre de variables $d$ et le paramètre $\varepsilon$. Cette fonction retourne l'échantillon généré ainsi que la vraie partition.

generdata <- function(n, r, d, epsilon) {
  # n : nombre d'observations
  # r : nombre de variables réellement informatives
  # d : nombre total de variables
  # epsilon : écart entre les moyennes des 2 classes
  
  # 1. Génération de la vraie classe pour chaque individu (1 ou 2)
  z <- sample(1:2, n, replace = TRUE)
  
  # 2. Création des variables discriminantes (les r premières)
  x <- matrix(rnorm(n * r), n, r)
  x[z == 1, ] <- x[z == 1, ] + epsilon
  x[z == 2, ] <- x[z == 2, ] - epsilon
  
  # 3. Ajout de variables "bruit" (non discriminantes)
  x_bruit <- matrix(rnorm(n * (d - r), sd = sqrt(2)), n, d - r)
  x <- cbind(x, x_bruit)
  
  # Optionnel : nommer les variables pour plus de lisibilité
  colnames(x) <- paste0("X", 1:ncol(x))
  
  # 4. Résultat : les données + la vraie partition
  list(z = z, x = x)
}

# Exemple d'utilisation
set.seed(123)
simulation <- generdata(n = 100, r = 3, d = 6, epsilon = 1)

str(simulation)

# Interprétation :
# - les r premières variables discriminent les classes
# - les d-r autres variables sont du bruit
# Plus ε est grand, plus les deux classes sont séparées.


############################################################
# 2) Importance de la sélection de variables
############################################################

giveARI <- function(ech) {
  # Clustering avec sélection de variables
  res.with <- VarSelCluster(ech$x, 2, vbleSelec = TRUE, crit.varsel = "BIC")
  
  # Clustering sans sélection de variables
  res.without <- VarSelCluster(ech$x, 2, vbleSelec = FALSE)
  
  c(
    ARI(ech$z, fitted(res.with)),
    ARI(ech$z, fitted(res.without))
  )
}

# Exemple
set.seed(123)

resARI_sv <- list()
D <- c(3, 6, 20)

for (i in seq_along(D)) {
  d <- D[i]
  # Génère 20 échantillons pour chaque valeur de d
  all.ech <- replicate(20, generdata(101, 3, d, 1), simplify = FALSE)
  resARI_sv[[i]] <- sapply(all.ech, giveARI)
}

layout(matrix(1:3, 1, 3))
for (i in 1:3) {
  boxplot(t(resARI_sv[[i]]),
          main = paste("ARI pour d =", D[i]),
          names = c("Avec sélection", "Sans sélection"),
          col = c("skyblue", "tomato"))
}

############################################################
# Interprétation
############################################################

# Quand d augmente :
# - plus de variables non informatives
# - le bruit augmente
# - la qualité du clustering diminue

# La sélection de variables améliore fortement l’ARI
# car elle élimine les variables inutiles


############################################################
# 3) Introduction de données manquantes (MCAR)
############################################################

generdata_NA <- function(n, r, d, epsilon, tau) {
  data <- generdata(n, r, d, epsilon)
  
  x_na <- data$x
  
  # MCAR : suppression aléatoire
  mask <- matrix(runif(n * d) < tau, n, d)
  x_na[mask] <- NA
  
  return(list(
    x_complete = data$x,
    x_na = x_na,
    z = data$z
  ))
}

# Exemple avec tau = 0.3
set.seed(123)
sim_na <- generdata_NA(n = 100, r = 3, d = 6, epsilon = 1, tau = 0.3)
head(sim_na$x_na)


# Construction d'une matrice binaire 0/1 : 1 = NA
mat_na <- is.na(sim_na$x_na)
df_na <- as.data.frame(mat_na)
df_na$row <- 1:nrow(df_na)


df_na_long <- pivot_longer(df_na, -row, names_to = "variable", values_to = "isNA")
df_na_long$isNA <- factor(df_na_long$isNA,
                          levels = c(FALSE, TRUE),
                          labels = c("Présent", "Manquant"))

ggplot(df_na_long, aes(x = variable, y = row, fill = isNA)) +
  geom_tile() +
  scale_fill_manual(values = c("white", "red")) +
  labs(title = "Carte des valeurs manquantes", x = "Variable", y = "Individu") +
  theme_minimal()


############################################################
# 4) Comparaison de deux méthodes en présence de NA
############################################################

############################################################
# 4) Comparaison de deux méthodes en présence de NA
############################################################

set.seed(123)

giveARI.na <- function(ech) {
  # Imputation si nécessaire
  if (anyNA(ech$x_na)) {
    x.impute <- imputePCA(ech$x_na, scale = FALSE)$completeObs
  } else {
    x.impute <- ech$x_na
  }
  
  # ARI k-means
  ari.kmeans <- ARI(ech$z, kmeans(x.impute, 2, nstart = 10)$cluster)
  
  # Modèle de mélange
  res.vsc <- VarSelCluster(ech$x_na, 2, vbleSelec = TRUE)
  ari.vsc <- ARI(ech$z, fitted(res.vsc, type = "partition"))
  
  # Qui gagne ?
  gagnant <- if (ari.kmeans > ari.vsc) "kmeans" else "vsc"
  
  # Variables sélectionnées
  vbles.sel <- colnames(ech$x_na)[res.vsc@model@omega]
  
  # Résumé complet
  list(
    ari_kmeans = ari.kmeans,
    ari_vsc = ari.vsc,
    meilleur = gagnant,
    variables = vbles.sel
  )
}

d_vals <- c(3, 6, 20)
tau_vals <- c(0, 0.1, 0.2, 0.3)

resARI_all <- list()

# Barre de progression
total <- length(tau_vals) * length(d_vals) * 20
pb <- txtProgressBar(min = 0, max = total, style = 3)
step <- 0

for (tau in tau_vals) {
  res_tau <- list()
  
  for (d in d_vals) {
    all.ech <- replicate(20, {
      step <<- step + 1
      setTxtProgressBar(pb, step)
      generdata_NA(100, 3, d, 1, tau)
    }, simplify = FALSE)
    
    res_tau[[paste0("d=", d)]] <- lapply(all.ech, giveARI.na)
  }
  
  resARI_all[[paste0("tau=", tau)]] <- res_tau
}

close(pb)

############################################################
# Résumé des ARI moyens
############################################################

for (tau in tau_vals) {
  cat("\n====================\n")
  cat("tau =", tau, "\n")
  cat("====================\n")
  
  for (d in d_vals) {
    res_list <- resARI_all[[paste0("tau=", tau)]][[paste0("d=", d)]]
    
    ari_kmeans_vals <- sapply(res_list, function(x) x$ari_kmeans)
    ari_vsc_vals <- sapply(res_list, function(x) x$ari_vsc)
    
    cat(
      "d =", d,
      "| ARI moyen kmeans =", round(mean(ari_kmeans_vals), 3),
      "| ARI moyen mélange =", round(mean(ari_vsc_vals), 3), "\n"
    )
  }
}

############################################################
# Boxplots
############################################################

plot_resARI_one_tau <- function(resARI_all, tau_val, d_vals) {
  layout(matrix(1:3, 1, 3))
  tau_label <- paste0("tau=", tau_val)
  
  for (i in seq_along(d_vals)) {
    d <- d_vals[i]
    res_list <- resARI_all[[tau_label]][[paste0("d=", d)]]
    
    ari_kmeans_vals <- sapply(res_list, function(x) x$ari_kmeans)
    ari_vsc_vals <- sapply(res_list, function(x) x$ari_vsc)
    mat <- cbind(ari_kmeans_vals, ari_vsc_vals)
    
    boxplot(
      mat,
      main = paste("tau =", tau_val, ", d =", d),
      names = c("Imputation + K-means", "Modèle de mélange"),
      col = c("lightblue", "salmon"),
      ylab = "ARI"
    )
  }
}

for (tau in tau_vals) {
  plot_resARI_one_tau(resARI_all, tau, d_vals)
}


############################################################
# Interprétation
############################################################

# - Les mélanges gèrent naturellement les données manquantes
# - L’imputation + k-means peut dégrader les performances
# - L’écart augmente quand tau augmente


############################################################
# 5) Données MNAR : x_ij observé seulement si x_ij > 1
############################################################

generdata_MNAR <- function(n, r, d, epsilon) {
  z <- sample(1:2, n, replace = TRUE)
  x <- matrix(rnorm(n * r), n, r)
  x[z == 1, ] <- x[z == 1, ] + epsilon
  x[z == 2, ] <- x[z == 2, ] - epsilon
  x <- cbind(x, matrix(rnorm(n * (d - r), sd = sqrt(2)), n, d - r))
  x.notna <- x
  
  for (j in 1:ncol(x)) {
    x[x[, j] <= 1, j] <- NA
  }
  
  list(z = z, x = x, x.notna = x.notna)
}

giveARI.na <- function(ech) {
  if (anyNA(ech$x)) {
    x.impute <- imputePCA(ech$x, scale = FALSE)$completeObs
  } else {
    x.impute <- ech$x
  }
  
  ari.kmeans <- ARI(ech$z, kmeans(x.impute, 2)$cluster)
  
  res.vsc <- VarSelCluster(ech$x, 2, vbleSelec = TRUE)
  ari.vsc <- ARI(ech$z, fitted(res.vsc, type = "partition"))
  
  c(ari.kmeans, ari.vsc)
}

set.seed(123)

all.ech <- replicate(20, generdata_MNAR(100, 3, 6, 1), simplify = FALSE)
res_ari_mnar <- t(sapply(all.ech, giveARI.na))

boxplot(res_ari_mnar,
        main = "MNAR : x_ij > 1, d = 6",
        names = c("Imputation + K-means", "Modèle de mélange"),
        col = c("lightblue", "salmon"),
        ylab = "ARI")

cat("k-means > VSC :", sum(res_ari_mnar[, 1] > res_ari_mnar[, 2]), "fois\n")
cat("VSC > k-means :", sum(res_ari_mnar[, 2] > res_ari_mnar[, 1]), "fois\n")
cat("Égalité :", sum(res_ari_mnar[, 1] == res_ari_mnar[, 2]), "fois\n")

############################################################
# Conclusion finale
############################################################

# - Quand les données sont MCAR :
#   les modèles de mélange sont plus robustes que k-means

# - Quand les données sont MNAR :
#   l’imputation est biaisée
#   les performances se dégradent fortement

# - Les modèles de mélange restent globalement plus adaptés
#   car ils intègrent le mécanisme probabiliste des données


