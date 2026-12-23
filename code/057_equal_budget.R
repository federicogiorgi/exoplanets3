# Step 057. Which rule finds the most planet hosts among the same number of stars? Every rule ranks the stars of one survey; what it learns, it learns in the other.
# The stars with a detected small planet (1.4 to 4 Earth radii, 1 to 25 days) are counted in the best 5, 10, 20 and 30%.
# "Detectability" is the chance that the survey sees such a planet if the star has one; it depends on the survey and says nothing about the frequency of planets.
# Usage: 057_equal_budget.R <Kepler|K2: the survey that teaches>. Out: results/057_equal_budget_<survey>.tsv, results/057_pairs_<survey>.tsv
suppressPackageStartupMessages({library(data.table); library(RANN); library(mgcv)}); setDTthreads(1); set.seed(1); from <- commandArgs(TRUE)[1]
st <- readRDS("planet_data/processed/star_table.rds")[survey %in% c("Kepler", "K2") & teff > 3900 & teff < 6800]; Z <- scale(as.matrix(st[, .(teff, logg, mh)])); Z[Z > 4] <- 4; Z[Z < -4] <- -4
A <- which(st$survey == from); B <- which(st$survey != from); nA <- st$n_small[A]; eA <- st$e_small[A]; k <- sum(nA) / sum(eA); eB <- st$e_small[B]; host <- st$n_small[B] > 0
# neighbourhoods as in steps 013 and 055
size <- min(8000, max(1000, ceiling(20 / (sum(eA) * k / length(A))))); site <- suppressWarnings(kmeans(Z[B, ], 1500, iter.max = 15, algorithm = "MacQueen")); nb <- nn2(Z[A, ], site$centers, size)$nn.idx
near <- ((rowSums(matrix(nA[nb], nrow(nb))) + 5) / (rowSums(matrix(eA[nb], nrow(nb))) * k + 5))[site$cluster]
# regressions on the same features
f3 <- c("teff", "logg", "mh"); d <- data.frame(n = nA, le = log(eA), st[A, ..f3])[eA > 0, ]; new <- data.frame(st[B, ..f3], le = 0); hold <- function(m) { l <- range(predict(m, transform(d, le = 0))); exp(pmin(pmax(as.vector(predict(m, new)), l[1]), l[2])) }
cool <- hold(gam(n ~ s(teff, k = 10) + offset(le), family = poisson, data = d)); quad <- hold(glm(n ~ poly(teff, 2) + poly(logg, 2) + poly(mh, 2) + offset(le), poisson, d))
flex <- hold(bam(n ~ s(teff, k = 12) + s(logg, k = 8) + s(mh, k = 8) + ti(teff, logg, k = 5) + ti(teff, mh, k = 5) + ti(logg, mh, k = 5) + offset(le), family = poisson, data = d, discrete = TRUE))
rules <- list("brightest stars" = -st$G[B], "coolest stars" = -st$teff[B], "detectability" = eB, "quadratic regression" = quad, "flexible regression" = flex, "neighborhoods" = near, "temperature and detectability" = cool * eB, "flexible regression and detectability" = flex * eB, "neighborhoods and detectability" = near * eB)
tie <- runif(length(B)); share <- c(.05, .1, .2, .3); best <- function(v, s) { z <- logical(length(v)); z[order(-v, tie)[seq_len(round(s * length(v)))]] <- TRUE; z }
o <- rbind(data.table(learned_in = from, tested_in = setdiff(c("Kepler", "K2"), from), rule = "stars taken at random (expected)", hosts = sum(host), t(setNames(round(share * sum(host), 1), paste0("best_", 100 * share)))),
  rbindlist(lapply(names(rules), function(r) data.table(learned_in = from, tested_in = setdiff(c("Kepler", "K2"), from), rule = r, hosts = sum(host), t(setNames(sapply(share, function(s) sum(host[best(rules[[r]], s)])), paste0("best_", 100 * share)))))))
fwrite(o, sprintf("results/057_equal_budget_%s.tsv", from), sep = "\t"); print(o)
# is the difference larger than chance? hosts found by one rule only (McNemar test), best 20%
vs <- function(a, b) { x <- best(rules[[a]], .2); y <- best(rules[[b]], .2); i <- sum(host & x & !y); j <- sum(host & y & !x); data.table(learned_in = from, first = a, second = b, only_first = i, only_second = j, p = signif(binom.test(i, i + j)$p.value, 2)) }
q <- rbind(vs("neighborhoods", "coolest stars"), vs("neighborhoods", "flexible regression"), vs("neighborhoods", "detectability"), vs("neighborhoods and detectability", "detectability"), vs("neighborhoods and detectability", "flexible regression and detectability")); fwrite(q, sprintf("results/057_pairs_%s.tsv", from), sep = "\t"); print(q)
