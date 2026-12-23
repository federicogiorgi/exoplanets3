# Step 004. Dropout test on Kepler. (a) For every searched dwarf star, the probability that a planet it has
# would have been detected (transit geometry x pipeline sensitivity). (b) How many stars must be pooled before
# planet content separates two kinds of star. (c) Planet occurrence per cluster of stars built from stellar
# features alone, with and without the detection correction, against a common-rate null.
# Pipeline efficiency: gamma cumulative curve commonly used for DR25 FGK dwarfs (shape 30.87, scale 0.271, plateau 0.940).
suppressPackageStartupMessages({library(data.table); library(igraph); library(uwot)}); setDTthreads(1); set.seed(1)
s <- fread("planet_data/raw/nasa_kepler_stellar/kepler_dr25_stars.csv")
s <- s[logg > 4 & teff > 3000 & teff < 7000 & is.finite(rrmscdpp06p0) & rrmscdpp06p0 > 0 & is.finite(dataspan * dutycycle * mass * radius * feh)]
k <- fread("planet_data/raw/nasa_koi_dr25_auto/koi_dr25_auto.csv")[koi_pdisposition == "CANDIDATE" & kepid %in% s$kepid]   # automated DR25 list, as in step 007
cat("searched dwarfs:", nrow(s), " with a planet or candidate:", uniqueN(k$kepid), " planets:", nrow(k), "\n")
Pb <- c(1, 10, 100, 400); Rb <- c(1, 2, 4, 8, 16)
bins <- CJ(ip = 1:3, ir = 1:4); bins[, name := sprintf("P %g-%g d, R %g-%g", Pb[ip], Pb[ip + 1], Rb[ir], Rb[ir + 1])]
pdet <- function(P, R) {
  a <- (s$mass * (P / 365.25)^2)^(1/3); geom <- pmin(1, 0.00465 * s$radius / a)
  dur <- 13 * (P / 365.25)^(1/3) * s$radius / s$mass^(1/3) * pi / 4
  cdpp <- fifelse(dur < 4.5, s$rrmscdpp03p0, fifelse(dur < 9, s$rrmscdpp06p0, s$rrmscdpp12p0))
  ntr <- s$dataspan * s$dutycycle / P
  mes <- (R * 0.00916 / s$radius)^2 * 1e6 / cdpp * sqrt(ntr)
  list(geom = geom, all = geom * 0.940 * pgamma(mes, 30.87, scale = 0.271) * pmin(1, pmax(0, ntr - 2)))
}
D <- matrix(0, nrow(s), nrow(bins)); G <- D                       # averaged over a 4 x 4 log grid inside each bin
for (b in seq_len(nrow(bins))) { gp <- exp(log(Pb[bins$ip[b]]) + (1:4 - .5) / 4 * log(Pb[bins$ip[b] + 1] / Pb[bins$ip[b]]))
  gr <- exp(log(Rb[bins$ir[b]]) + (1:4 - .5) / 4 * log(2)); for (P in gp) for (R in gr) { x <- pdet(P, R); D[, b] <- D[, b] + x$all / 16; G[, b] <- G[, b] + x$geom / 16 } }
k[, b := { ip <- findInterval(koi_period, Pb); ir <- findInterval(koi_prad, Rb); fifelse(ip %in% 1:3 & ir %in% 1:4, (ip - 1L) * 4L + ir, NA_integer_) }]
N <- tabulate(k$b, nrow(bins)); f <- N / colSums(D)
drop <- data.table(bin = bins$name, detected = N, detection_probability = signif(colMeans(D), 3), geometry_alone = signif(colMeans(G), 3),
  dropout_percent = round(100 * (1 - colMeans(D)), 1), occurrence_per_100_stars = round(100 * f, 2))
fwrite(drop, "results/004_dropout.tsv", sep = "\t"); print(drop)
# (b) two hidden kinds of star: B has half the small planets and three times the giants of A
fA <- f; fB <- f * ifelse(bins$ir <= 2, .5, 3); L <- function(n) { reps <- 2000
  mean(replicate(reps, { m <- colSums(D[sample(nrow(s), n, TRUE), , drop = FALSE]); truth <- runif(1) < .5
    x <- rpois(length(m), m * (if (truth) fA else fB)); ll <- sum(dpois(x, m * fA, log = TRUE)) - sum(dpois(x, m * fB, log = TRUE)); (ll > 0) == truth })) }
pool <- data.table(stars_pooled = c(1, 10, 30, 100, 300, 1000, 3000)); pool[, correct_assignment := round(sapply(stars_pooled, L), 3)]
fwrite(pool, "results/004_pooling.tsv", sep = "\t"); print(pool)
# feature provenance: were hosts and other stars measured in the same way?
s[, host := kepid %in% k$kepid]; prov <- s[, .N, by = .(host, feh_prov)][, share := round(N / sum(N), 3), by = host][order(host, -N)]
fwrite(prov, "results/004_provenance.tsv", sep = "\t"); print(prov[share > .01])
sp <- s[, .(stars = .N, hosts = sum(host), hosts_per_100 = round(100 * mean(host), 2), median_feh = median(feh)), by = feh_prov][stars > 200][order(-stars)]; print(sp)
if (length(commandArgs(TRUE))) { keep <- s$feh_prov == commandArgs(TRUE)[1]; s <- s[keep]; D <- D[keep, ]; k <- k[kepid %in% s$kepid]; f <- tabulate(k$b, nrow(bins)) / colSums(D); cat("restricted to provenance", commandArgs(TRUE)[1], ":", nrow(s), "stars", nrow(k), "planets\n") }
tag <- if (length(commandArgs(TRUE))) paste0("_", commandArgs(TRUE)[1]) else ""
# (c) clusters of stars from stellar features only
X <- scale(as.matrix(s[, .(teff, logg, feh, log10(mass), log10(radius))])); X[X > 5] <- 5; X[X < -5] <- -5
km <- kmeans(X, 2000, iter.max = 30, algorithm = "MacQueen")      # metacells of about 60 stars
nn <- uwot::umap(km$centers, n_neighbors = 15, ret_nn = TRUE, n_threads = 1, n_sgd_threads = 1)$nn[[1]]$idx
g <- simplify(graph_from_edgelist(cbind(rep(nn[, 1], 14), as.vector(nn[, -1])), FALSE))
s[, cl := as.integer(membership(cluster_leiden(g, "modularity", resolution = .6, n_iterations = 5)))[km$cluster]]
s[, cl := frank(-tabulate(cl)[cl], ties.method = "dense")]
k[, cl := s$cl[match(kepid, s$kepid)]]; nc <- max(s$cl)
type <- c("small", "small", "giant", "giant")[bins$ir]; ok <- bins$ip <= 2
tab <- rbindlist(lapply(1:nc, function(c) { i <- s$cl == c; rbindlist(lapply(c("small", "giant"), function(t) { b <- which(type == t & ok)
  data.table(cluster = c, stars = sum(i), teff = median(s$teff[i]), feh = median(s$feh[i]), radius = median(s$radius[i]), planets = t,
    detected = sum(k$cl == c & k$b %in% b, na.rm = TRUE), exposure = sum(D[i, b] %*% (f[b] / sum(f[b])))) })) }))
tab[, raw_per_100 := round(100 * detected / stars, 2)][, corrected_per_100 := round(100 * detected / exposure, 1)]
tab[, expected_common_rate := exposure * sum(detected) / sum(exposure), by = planets][, expected_raw := stars * sum(detected) / sum(stars), by = planets]
fwrite(tab, paste0("results/004_cluster_occurrence", tag, ".tsv"), sep = "\t"); print(tab[, !c("exposure")])
dev <- function(o, e) 2 * sum(ifelse(o > 0, o * log(o / e), 0) - (o - e))
het <- tab[, .(clusters = .N, chi2_raw = round(dev(detected, expected_raw), 1), chi2_corrected = round(dev(detected, expected_common_rate), 1),
  p_corrected = signif(pchisq(dev(detected, expected_common_rate), .N - 1, lower.tail = FALSE), 2)), by = planets]
fwrite(het, paste0("results/004_heterogeneity", tag, ".tsv"), sep = "\t"); print(het)
