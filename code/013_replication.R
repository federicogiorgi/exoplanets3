# Step 013. Does what one survey teaches about groups of similar stars predict what the other survey finds?
# Four descriptions of planet frequency are learned in survey A and scored in survey B, which is never used for learning:
# temperature only; a smooth regression on temperature, gravity and metallicity; groups of stars; neighbourhoods of similar stars.
# slope: 1 = B repeats the differences seen in A, 0 = nothing repeats. gain: log-likelihood gained in B over "all stars alike".
# Both surveys share Gaia's temperatures and gravities, so an error in them could repeat in both and pass for a real pattern. Tests against that:
# "single" drops suspected double stars, "bright" keeps the best measured half, "tight" hides the edges (hot, cool and evolved stars);
# the adjusted slope also corrects for brightness and for the detection probability itself.
# "independent" describes the K2 stars with another team's spectra and photometry instead of Gaia DR4.
# "firm" leaves out the low-priority candidates of K2; "own" weighs the detection probabilities with the planets of K2 instead of those of Kepler.
# Error of the slope: the stars of BOTH surveys are drawn again with replacement, each with all its planets; se_model is the error of the regression alone.
# Chance: the planets of survey A are dealt again to its stars, each star according to its own detection probability, and everything after that is repeated.
# A map learned from such planets is nearly flat, so its slope is badly measured and can be large; the gain says whether it predicts anything.
# Usage: 013_replication.R <small|giant_short> <all|single|bright|tight|independent|firm|own> <Kepler|K2: survey A>, any number at once; then 013_replication.R collect
# Out: results/013_replication.tsv, results/013_metallicity.tsv
suppressPackageStartupMessages({library(data.table); library(igraph); library(uwot); library(RANN); library(Matrix)}); setDTthreads(1); set.seed(1)
st <- readRDS("planet_data/processed/star_table.rds"); arg <- commandArgs(TRUE); if (length(arg) < 3) arg <- c(arg[1], "all", "")
for (cl in c("small", "giant_short")) if (arg[2] == "firm") st[[paste0("n_", cl)]] <- st[[paste0("firm_", cl)]] else if (arg[2] == "own") st[[paste0("e_", cl)]] <- st[[paste0("own_", cl)]]
if (arg[2] == "independent") { st <- st[survey != "K2"]; st[survey != "Kepler", survey := "K2"] } else st <- st[survey %in% c("Kepler", "K2")]
st <- st[teff > 3900 & teff < 6800]; dir.create("results/013_parts", showWarnings = FALSE)
if (arg[1] == "collect") { run <- rbindlist(lapply(list.files("results/013_parts", full.names = TRUE), fread), fill = TRUE); fwrite(run, "results/013_replication.tsv", sep = "\t")
  print(run[stars == "all", .(planets = substr(planets, 1, 5), learned_in, tested_in, n = planets_tested, description, slope, se_model, p, gain, p_beyond_regression)], nrows = 99)
  print(run[description == "neighbourhoods", .(planets = substr(planets, 1, 5), stars, learned_in, tested_in, n = planets_tested, slope, se, low, high, gain, scrambled_gain_95, scrambled_gain_max, p_scrambled, scrambled_slope_95, adjusted_slope, adjusted_se)], nrows = 99) }
st <- switch(arg[2], single = st[ruwe < 1.1], bright = st[G < 14.6], tight = st[teff > 4600 & teff < 6300 & logg > 4.15], st)
f3 <- c("teff", "logg", "mh"); mid <- sapply(st[, ..f3], mean); sdv <- sapply(st[, ..f3], sd); Z <- scale(as.matrix(st[, ..f3]), mid, sdv); Z[Z > 4] <- 4; Z[Z < -4] <- -4
sv <- split(seq_len(nrow(st)), st$survey); label <- c(small = "small (1.4-4 Earth radii, 1-25 d)", giant_short = "giant (4-16 Earth radii, 1-25 d)")
groups <- function(w, seed = 1) { set.seed(seed); km <- suppressWarnings(kmeans(Z[w, ], 1000, iter.max = 25, algorithm = "MacQueen")); nn <- nn2(km$centers, k = 15)$nn.idx
  g <- simplify(graph_from_edgelist(cbind(rep(nn[, 1], 14), as.vector(nn[, -1])), FALSE)); list(centre = km$centers, group = as.integer(membership(cluster_leiden(g, "modularity", resolution = .6, n_iterations = 10)))) }
score <- function(n, e, x) { u <- e > 0; n <- n[u]; e <- e[u]; x <- x[u]; m0 <- glm(n ~ 1, poisson, offset = log(e)); m <- glm(n ~ x, poisson, offset = log(e)); b <- summary(m)$coefficients[2, ]
  list(slope = round(b[1], 2), se_model = round(b[2], 2), p = signif(pchisq(m0$deviance - m$deviance, 1, lower.tail = FALSE), 2), gain = round((m0$deviance - m$deviance) / 2, 1)) }
if (arg[1] != "collect") { run <- rbindlist(lapply(arg[1], function(cl) rbindlist(lapply(list(c(arg[3], setdiff(c("Kepler", "K2"), arg[3]))), function(ab) { A <- sv[[ab[1]]]; B <- sv[[ab[2]]]
  n <- st[[paste0("n_", cl)]]; e <- st[[paste0("e_", cl)]]; k <- sum(n[A]) / sum(e[A]); d <- data.table(n, e, Z); da <- d[A][e > 0]
  shrink <- function(n, e) log((n + 5) / (e * k + 5))                                                   # a gentle pull to the mean, so empty groups stay finite
  m1 <- glm(n ~ poly(teff, 2), poisson, da, offset = log(e)); m3 <- glm(n ~ poly(teff, 2) + poly(logg, 2) + poly(mh, 2), poisson, da, offset = log(e)); u <- copy(d[B])[, e := 1]
  G <- groups(A); ga <- G$group[nn2(G$centre, Z[A, ], 1)$nn.idx]; gb <- G$group[nn2(G$centre, Z[B, ], 1)$nn.idx]; r <- shrink(tapply(n[A], ga, sum), tapply(e[A], ga, sum))
  size <- max(1000, ceiling(20 / (sum(e[A]) * k / length(A)))); size <- min(size, 8000)                    # neighbourhoods large enough to expect about 20 planets
  site <- kmeans(Z[B, ], 1500, iter.max = 15, algorithm = "MacQueen"); nb <- nn2(Z[A, ], site$centers, size)$nn.idx; nA <- n[A]; eA <- e[A]; rs <- shrink(rowSums(matrix(nA[nb], nrow(nb))), rowSums(matrix(eA[nb], nrow(nb)))); rn <- rs[site$cluster]; es <- as.vector(rowsum(e[B], site$cluster)); keep <- es > 0
  x <- list("temperature only" = predict(m1, u, type = "link"), "regression on three features" = predict(m3, u, type = "link"), "groups of stars" = as.vector(r[as.character(gb)]), "neighbourhoods" = rn)
  o <- rbindlist(lapply(names(x), function(v) c(list(planets = label[[cl]], learned_in = ab[1], tested_in = ab[2], planets_tested = sum(n[B]), description = v), score(n[B], e[B], x[[v]]))))
  # does the map of neighbourhoods or groups know anything that the regression does not?
  q <- e[B] > 0; nq <- n[B][q]; off <- log(e[B][q]); xr <- x[[2]][q]; m <- glm(nq ~ xr, poisson, offset = off)
  o[, p_beyond_regression := c(NA, NA, sapply(x[3:4], function(v) { m2 <- glm(nq ~ xr + v[q], poisson, offset = off); signif(pchisq(m$deviance - m2$deviance, 1, lower.tail = FALSE), 2) }))]
  # error and chance (see the top). The neighbours of each site stay the same; stars of one site share one prediction, so their planets are summed first.
  M <- sparseMatrix(i = rep(seq_len(nrow(nb)), ncol(nb)), j = as.vector(nb), x = 1, dims = c(nrow(nb), length(A))); nB <- n[B]; eB <- e[B]; sB <- site$cluster
  fit <- function(rs, ns, es) { q <- es > 0; m <- glm.fit(cbind(1, rs[q]), ns[q], offset = log(es[q]), family = poisson()); mu <- es[q] * sum(ns) / sum(es); c(m$coefficients[2], sum(ifelse(ns[q] > 0, ns[q] * log(ns[q] / mu), 0)) - m$deviance / 2) }
  total <- function(x) { v <- numeric(nrow(nb)); z <- rowsum(x, sB); v[as.integer(rownames(z))] <- z[, 1]; v }; ns <- total(nB); es <- total(eB); eM <- as.vector(M %*% eA); hosts <- which(nA > 0); size_of <- nA[hosts]
  real <- fit(shrink(as.vector(M %*% nA), eM), ns, es); stopifnot(abs(real[1] - o[description == "neighbourhoods", slope]) < .011, abs(real[2] - o[description == "neighbourhoods", gain]) < .11)
  set.seed(7); boot <- replicate(500, { a <- tabulate(sample.int(length(A), replace = TRUE), length(A)); b <- tabulate(sample.int(length(B), replace = TRUE), length(B)); k <- sum(nA * a) / sum(eA * a)
    fit(log((as.vector(M %*% (nA * a)) + 5) / (as.vector(M %*% (eA * a)) * k + 5)), total(nB * b), total(eB * b))[1] })
  null <- replicate(if (arg[2] == "all") 2000 else 200, { h <- sample.int(length(A), length(hosts), prob = eA); fit(shrink(as.vector(M[, h] %*% sample(size_of)), eM), ns, es) })
  o[description == "neighbourhoods", `:=`(se = round(sd(boot), 2), low = round(quantile(boot, .025), 2), high = round(quantile(boot, .975), 2), scrambled_runs = ncol(null), scrambled_gain_95 = round(quantile(null[2, ], .95), 1), scrambled_gain_max = round(max(null[2, ]), 1), p_scrambled = signif((1 + sum(null[2, ] >= real[2])) / (1 + ncol(null)), 2), scrambled_slope_95 = round(quantile(abs(null[1, ]), .95), 2))]
  adj <- summary(glm(nq ~ rn[q] + off + st$G[B][q] + I(st$G[B][q]^2), poisson, offset = off))$coefficients[2, ]; o[description == "neighbourhoods", `:=`(adjusted_slope = round(adj[1], 2), adjusted_se = round(adj[2], 2))]; o }))), fill = TRUE)
run[, stars := arg[2]]; fwrite(run, sprintf("results/013_parts/%s_%s_%s.tsv", arg[1], arg[2], arg[3]), sep = "\t"); quit("no") }
ctl <- st[, { q <- cut(mh, quantile(st$mh, 0:3 / 3), labels = c("poor", "middle", "rich"), include.lowest = TRUE); .(metals = q, n_small, e_small, n_giant_short, e_giant_short) }, by = survey][, .(stars = .N, giants = sum(n_giant_short), giant_rate = sum(n_giant_short) / sum(e_giant_short), small = sum(n_small), small_rate = sum(n_small) / sum(e_small)), by = .(survey, metals)]
ctl[, `:=`(giant_se = giant_rate / sqrt(giants), small_se = small_rate / sqrt(small))]; ctl <- ctl[order(survey, metals)][, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)]; fwrite(ctl, "results/013_metallicity.tsv", sep = "\t"); print(ctl)
