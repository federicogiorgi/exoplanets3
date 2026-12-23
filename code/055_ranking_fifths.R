# Step 055. Does pooling similar stars raise the odds of finding a planet host? Stars of one survey are ranked by the planet frequency of their neighbours
# in the OTHER survey (same neighbourhoods as step 013); then the stars with a detected small planet are counted in the top and the bottom fifth.
# Usage: 055_ranking_fifths.R <Kepler|K2, the survey that teaches> <seed>. Out: results/055_ranking_fifths_<survey>_<seed>.tsv
suppressPackageStartupMessages({library(data.table); library(RANN)}); setDTthreads(1); a <- commandArgs(TRUE); set.seed(as.integer(a[2]))
st <- readRDS("planet_data/processed/star_table.rds")[survey %in% c("Kepler", "K2") & teff > 3900 & teff < 6800]
Z <- scale(as.matrix(st[, .(teff, logg, mh)])); Z[Z > 4] <- 4; Z[Z < -4] <- -4; A <- which(st$survey == a[1]); B <- which(st$survey != a[1]); n <- st$n_small; e <- st$e_small; k <- sum(n[A]) / sum(e[A])
size <- min(max(1000, ceiling(20 / (sum(e[A]) * k / length(A)))), 8000); site <- kmeans(Z[B, ], 1500, iter.max = 15, algorithm = "MacQueen"); nb <- nn2(Z[A, ], site$centers, size)$nn.idx
f <- (rowSums(matrix(n[A][nb], nrow(nb))) + 5) / (rowSums(matrix(e[A][nb], nrow(nb))) * k + 5); d <- data.table(f = f[site$cluster], n = n[B], e = e[B]); d[, fifth := ceiling(5 * frank(f, ties.method = "average") / .N)]; kb <- sum(d$n) / sum(d$e)
o <- d[order(fifth), .(learned_in = a[1], seed = a[2], stars = .N, stars_with_small_planet = sum(n > 0), per_1000 = round(1000 * mean(n > 0), 2), planets = sum(n), relative_frequency_corrected = round(sum(n) / (sum(e) * kb), 2)), fifth]
fwrite(o, sprintf("results/055_ranking_fifths_%s_%s.tsv", a[1], a[2]), sep = "\t"); r <- o[c(1, 5)]; h <- r$stars_with_small_planet; m <- r$stars - h; or <- h[2] / m[2] / (h[1] / m[1]); ci <- exp(log(or) + c(-1, 1) * 1.96 * sqrt(sum(1 / h) + sum(1 / m)))
print(o); cat(sprintf("odds of a host, top against bottom fifth: %.2f (%.2f to %.2f)\n", or, ci[1], ci[2])); fwrite(data.table(learned_in = a[1], seed = a[2], odds_ratio = round(or, 2), low = round(ci[1], 2), high = round(ci[2], 2)), sprintf("results/055_odds_%s_%s.tsv", a[1], a[2]), sep = "\t")
