# Step 007. The clean version of the Kepler test: every star described by Gaia DR4 only, hosts and non-hosts alike.
# Clusters use stellar features and never see the planets; planet content is compared afterwards.
# Positive control: giant planets must be more common around metal-rich stars.
# Out: results/007_*.tsv
suppressPackageStartupMessages({library(data.table); library(igraph); library(uwot)}); setDTthreads(1); set.seed(1)
RAW <- "planet_data/raw/"
ks <- fread(paste0(RAW, "nasa_kepler_stellar/kepler_dr25_stars.csv"))[is.finite(rrmscdpp06p0) & rrmscdpp06p0 > 0 & is.finite(dataspan * dutycycle)]
ga <- rbindlist(lapply(list.files(paste0(RAW, "gaia_dr4_kepler_field"), "csv$", full.names = TRUE), fread, colClasses = list(character = "source_id")))
ga <- ga[is.finite(teff * logg * mh)]; cat("Gaia dwarfs in the field:", nrow(ga), "\n")
ga[, `:=`(r0 = ra - fcoalesce(pmra, 0) * 17 / 3.6e6 / cospi(dec / 180), d0 = dec - fcoalesce(pmdec, 0) * 17 / 3.6e6)]   # back to 2000
cell <- 0.002; ks[, `:=`(ci = floor(dec / cell), cj = floor(ra * cospi(dec / 180) / cell))]; near <- CJ(di = -1:1, dj = -1:1)
ga[, `:=`(ci = floor(d0 / cell), cj = floor(r0 * cospi(d0 / 180) / cell))]; setkey(ga, ci, cj)
m <- rbindlist(lapply(1:9, function(i) ga[ks[, .(ci = ci + near$di[i], cj = cj + near$dj[i], kepid, kra = ra, kdec = dec, kepmag)], on = .(ci, cj), nomatch = NULL, allow.cartesian = TRUE]))
m[, sep := 3600 * sqrt((d0 - kdec)^2 + ((r0 - kra) * cospi(kdec / 180))^2)]
m <- m[sep < 2 & abs(phot_g_mean_mag - kepmag) < 0.6][order(sep)][!duplicated(kepid)][!duplicated(source_id)]
s <- merge(m[, .(kepid, source_id, teff, logg, mh, ruwe)], ks[, .(kepid, dutycycle, dataspan, rrmscdpp03p0, rrmscdpp06p0, rrmscdpp12p0, feh_old = feh, prov = feh_prov)], by = "kepid")
s[, mass := pmin(1.5, pmax(.2, (teff / 5772)^1.7))][, radius := sqrt(mass / 10^(logg - 4.438))]
# Planets: the candidates of the automated DR25 list (Robovetter), because the detection curve used below was measured on that list and on no other.
k <- fread(paste0(RAW, "nasa_koi_dr25_auto/koi_dr25_auto.csv"))[koi_pdisposition == "CANDIDATE" & kepid %in% s$kepid & is.finite(koi_ror)]
k[, R := koi_ror * s$radius[match(kepid, s$kepid)] / 0.00916]; s[, host := kepid %in% k$kepid]
cat("matched searched dwarfs:", nrow(s), " hosts:", sum(s$host), " planets:", nrow(k), "\n")
# Expected planets per star if all stars were alike, summed over narrow cells (0.1 in log period, a factor 2^(1/4) in radius): with cells
# a decade wide the transit chance is averaged over the wrong orbits (found at Gate 1, step 010).
pe <- 10^seq(0, 2, .1); re <- 2^seq(0, 4, .25); type <- c("small (1-4 Earth radii)", "giant (4-16)"); D <- matrix(0, nrow(s), 2); f <- c(1, 1)
k[, b := fifelse(koi_period >= 1 & koi_period < 100 & R >= 1 & R < 16, fifelse(R < 4, 1L, 2L), NA_integer_)]
for (i in 1:20) { P <- sqrt(pe[i] * pe[i + 1]); a <- (s$mass * (P / 365.25)^2)^(1/3); dur <- 13 * (P / 365.25)^(1/3) * s$radius / s$mass^(1/3) * pi / 4; ntr <- s$dataspan * s$dutycycle / P
  cdpp <- fifelse(dur < 4.5, s$rrmscdpp03p0, fifelse(dur < 9, s$rrmscdpp06p0, s$rrmscdpp12p0)); w <- pmin(1, 0.00465 * s$radius / a) * 0.94 * pmin(1, pmax(0, ntr - 2))
  for (j in 1:16) { p <- w * pgamma((sqrt(re[j] * re[j + 1]) * 0.00916 / s$radius)^2 * 1e6 / cdpp * sqrt(ntr), 30.87, scale = 0.271)
    n <- k[koi_period >= pe[i] & koi_period < pe[i + 1] & R >= re[j] & R < re[j + 1], .N]; if (n) D[, 1 + (j > 8)] <- D[, 1 + (j > 8)] + p * n / sum(p) } }
rate <- function(group) rbindlist(lapply(sort(unique(group)), function(c) { i <- which(group == c); kk <- k[kepid %in% s$kepid[i]]
  rbindlist(lapply(unique(type), function(t) { b <- which(type == t); n <- sum(kk$b %in% b); e <- sum(colSums(D[i, b, drop = FALSE]) * f[b])
    data.table(group = c, stars = length(i), teff = round(median(s$teff[i])), logg = round(median(s$logg[i]), 2), mh = round(median(s$mh[i]), 2), planets = t, detected = n, expected = round(e, 1),
      relative_rate = round(n / e, 2), low = round(qgamma(.025, n) / e, 2), high = round(qgamma(.975, n + 1) / e, 2)) })) }))
qt <- function(x) as.integer(cut(x, quantile(x, 0:4 / 4), include.lowest = TRUE)); ok <- is.finite(s$feh_old)
ctl <- rbind(cbind(metallicity = "Gaia DR4, same source for all stars", rate(qt(s$mh))), cbind(metallicity = "Kepler table, mixed sources", rate(ifelse(ok, qt(ifelse(ok, s$feh_old, 0)), 1L))))
fwrite(ctl, "results/007_metallicity_control.tsv", sep = "\t"); print(ctl[, .(metallicity, quartile = group, stars, planets, detected, relative_rate, low, high)])
cluster <- function(seed, res = .6) { set.seed(seed); X <- scale(as.matrix(s[, .(teff, logg, mh)])); X[X > 5] <- 5; X[X < -5] <- -5
  km <- suppressWarnings(kmeans(X, 1500, iter.max = 30, algorithm = "MacQueen"))
  nn <- uwot::umap(km$centers, n_neighbors = 15, ret_nn = TRUE, n_epochs = 1, n_threads = 1, n_sgd_threads = 1)$nn[[1]]$idx
  g <- simplify(graph_from_edgelist(cbind(rep(nn[, 1], 14), as.vector(nn[, -1])), FALSE)); as.integer(membership(cluster_leiden(g, "modularity", resolution = res, n_iterations = 10)))[km$cluster] }
runs <- lapply(1:4, cluster); ari <- combn(4, 2, function(p) compare(runs[[p[1]]], runs[[p[2]]], "adjusted.rand"))
cat("clusters per run:", sapply(runs, uniqueN), " agreement between runs (adjusted Rand):", round(range(ari), 2), "\n")
occ <- rate(frank(-tabulate(runs[[1]])[runs[[1]]], ties.method = "dense")); fwrite(occ, "results/007_cluster_occurrence.tsv", sep = "\t"); print(occ)
dev <- function(o, e) 2 * sum(ifelse(o > 0, o * log(o / e), 0) - (o - e))
het <- occ[, .(clusters = .N, chi2 = round(dev(detected, expected), 1), p = signif(pchisq(dev(detected, expected), .N - 1, lower.tail = FALSE), 2), lowest = min(relative_rate), highest = max(relative_rate)), by = planets]
fwrite(het, "results/007_heterogeneity.tsv", sep = "\t"); print(het)
# Do the groups add anything to a smooth regression on the same three features? Star-level Poisson models with the
# detection probability as offset, likelihood-ratio tests, for each of the four clustering runs.
add <- rbindlist(lapply(unique(type), function(t) { b <- which(type == t); e <- as.vector(D[, b, drop = FALSE] %*% f[b]); n <- tabulate(match(k$kepid[k$b %in% b], s$kepid), nrow(s)); u <- e > 0
  d <- data.table(n = n, e = e, s[, .(teff, logg, mh)])[u]; g <- function(form, dd = d) glm(form, poisson, dd, offset = log(e))
  m0 <- g(n ~ 1); m1 <- g(n ~ poly(teff, 2)); m3 <- g(n ~ poly(teff, 2) + poly(logg, 2) + poly(mh, 2)); lr <- function(a, b) c(a$deviance - b$deviance, a$df.residual - b$df.residual)
  pv <- function(x) signif(pchisq(x[1], x[2], lower.tail = FALSE), 2); rows <- list(c("temperature against nothing", lr(m0, m1), pv(lr(m0, m1))), c("gravity and metallicity added to temperature", lr(m1, m3), pv(lr(m1, m3))))
  for (r in 1:4) { d[, cl := factor(runs[[r]][u])]; m4 <- g(n ~ poly(teff, 2) + poly(logg, 2) + poly(mh, 2) + cl); rows[[length(rows) + 1]] <- c(paste("groups added to all three, run", r), lr(m3, m4), pv(lr(m3, m4))) }
  x <- as.data.table(do.call(rbind, rows)); setnames(x, c("test", "chi2", "df", "p")); x[, chi2 := round(as.numeric(chi2), 1)]; cbind(planets = t, x) }))
fwrite(add, "results/007_groups_against_regression.tsv", sep = "\t"); print(add)
# The same comparison without borders: planet frequency among the 1,000 stars most similar to each of 400 index stars,
# measured on two separate halves of the sample. Repeatable structure gives a positive correlation between halves;
# the null gives every star the common rate, scaled by its own detection probability.
set.seed(2); Z <- scale(as.matrix(s[, .(teff, logg, mh)])); Z[Z > 5] <- 5; Z[Z < -5] <- -5; half <- sample(rep(1:2, length.out = nrow(s))); idx <- sample(nrow(s), 400)
near <- lapply(1:2, function(h) { w <- which(half == h); W <- t(Z[w, ]); lapply(idx, function(i) w[order(colSums((W - Z[i, ])^2))[1:1000]]) })
nb <- rbindlist(lapply(unique(type), function(t) { b <- which(type == t); e <- as.vector(D[, b, drop = FALSE] %*% f[b]); n <- tabulate(match(k$kepid[k$b %in% b], s$kepid), nrow(s))
  agree <- function(n) { r <- sapply(near, function(l) vapply(l, function(j) sum(n[j]) / sum(e[j]), 0)); c(cor(r[, 1], r[, 2], method = "spearman"), quantile(rowMeans(r), c(.05, .95))) }
  a <- agree(n); z <- replicate(100, agree(rpois(length(e), e))[1])
  data.table(planets = t, correlation_between_halves = round(a[1], 2), null_95th_percentile = round(quantile(z, .95), 2), relative_rate_5pc = round(a[2], 2), relative_rate_95pc = round(a[3], 2)) }))
fwrite(nb, "results/007_neighbourhoods.tsv", sep = "\t"); print(nb)
