# Step 021. Do mass, age, motion or signs of a companion improve the neighbourhoods of step 013? And do neighbourhoods beat a flexible regression?
# Learned in one survey, scored in the other. Settings: Text S1 of the paper, part A.
# Usage: 021_more_features.R prepare; then <small|giant_short> <Kepler|K2: survey to learn from> <regression|mass|age|speed|companion sign|all four>, any number at once; last: collect
suppressPackageStartupMessages({library(data.table); library(mgcv)}); setDTthreads(1); set.seed(1); arg <- commandArgs(TRUE)
table <- "planet_data/processed/021_stars.rds"; raw <- "planet_data/raw/"; dir.create("results/021_parts", showWarnings = FALSE)
if (arg[1] == "collect") { d <- rbindlist(lapply(list.files("results/021_parts", full.names = TRUE), fread)); d[, accepted := .N == 2 & all(p_added < .005), .(planets, description)]; d <- d[order(planets, description, learned_in)]
  fwrite(d, "results/021_more_features.tsv", sep = "\t"); print(d, nrows = 99); quit("no") }
if (arg[1] == "prepare") {
  st <- readRDS("planet_data/processed/star_table.rds")[survey %in% c("Kepler", "K2") & teff > 3900 & teff < 6800]; one <- function(files, ...) unique(rbindlist(lapply(files, fread, colClasses = list(character = "source_id"), ...)), by = "source_id")
  x <- one(list.files(paste0(raw, "gaia_dr4_phase2"), "^searched_[0-9]+[.]csv", full.names = TRUE)); pm <- one(list.files(paste0(raw, c("gaia_dr4_kepler_field", "gaia_dr4_k2_fields")), "csv$", full.names = TRUE), select = c("source_id", "pmra", "pmdec"))
  st <- merge(merge(st, x, by = "source_id", all.x = TRUE), pm, by = "source_id", all.x = TRUE)
  # speed across the sky, after removing the Sun's motion (11.1, 12.2, 7.3 km/s towards the centre, the rotation, the north pole)
  r <- pi / 180; a <- st$ra * r; d <- st$dec * r; N <- rbind(c(-.0548755604, -.8734370902, -.4838350155), c(.4941094279, -.4448296300, .7469822445), c(-.8676661490, -.1980763734, .4559837762)); sun <- as.vector(t(N) %*% c(11.1, 12.24, 7.25))
  east <- -sin(a) * sun[1] + cos(a) * sun[2]; north <- -sin(d) * cos(a) * sun[1] - sin(d) * sin(a) * sun[2] + cos(d) * sun[3]
  st[, `:=`(speed = log(pmax(1, sqrt((4.74047 * pmra / parallax + east)^2 + (4.74047 * pmdec / parallax + north)^2))), companion = log(pmin(pmax(ruwe, .8), 5)), age = age_flame, mass_f = mass_flame)]
  saveRDS(st, table); print(st[, .(stars = .N, mass = sum(!is.na(mass_f)), age = sum(!is.na(age)), speed = sum(!is.na(speed)), companion = sum(!is.na(companion))), survey]); quit("no") }

base <- c("teff", "logg", "mh"); more <- list(regression = NULL, mass = "mass_f", age = "age", speed = "speed", "companion sign" = "companion", "all four" = c("mass_f", "age", "speed", "companion")); cl <- arg[1]; part <- arg[3]; v <- more[[part]]
st <- readRDS(table); st <- st[complete.cases(st[, c(base, v), with = FALSE])]                                  # base and added neighbourhoods are compared on the same stars
A <- which(st$survey == arg[2]); B <- which(st$survey != arg[2]); n <- st[[paste0("n_", cl)]]; e <- st[[paste0("e_", cl)]]; k <- sum(n[A]) / sum(e[A]); size <- min(8000, max(1000, ceiling(20 / (sum(e[A]) * k / length(A))))); nA <- n[A]; eA <- e[A]
near <- function(v) { set.seed(1); z <- scale(as.matrix(st[, ..v])); z[z > 4] <- 4; z[z < -4] <- -4; site <- suppressWarnings(kmeans(z[B, ], 1500, iter.max = 5, algorithm = "MacQueen")); zA <- z[A, ]; own <- rowSums(zA^2)
  sums <- do.call(rbind, lapply(split(1:1500, ceiling(1:1500 / 50)), function(i) { D <- own - 2 * tcrossprod(zA, site$centers[i, , drop = FALSE]); t(apply(D, 2, function(d) { w <- d <= sort.int(d, partial = size)[size]; c(sum(nA[w]), sum(eA[w])) })) }))
  log((sums[, 1] + 5) / (sums[, 2] * k + 5))[site$cluster] }
use <- e[B] > 0; nB <- n[B][use]; off <- log(e[B][use]); null <- deviance(glm(nB ~ 1, poisson, offset = off)); x0 <- near(base)[use]
row <- function(name, x1, against) { m1 <- glm(nB ~ x1, poisson, offset = off); m2 <- glm(nB ~ against + x1, poisson, offset = off); m <- glm(nB ~ against, poisson, offset = off); b <- summary(m1)$coefficients[2, ]
  data.table(planets = cl, learned_in = arg[2], description = name, stars_tested = sum(use), planets_tested = sum(nB), slope = round(b[1], 2), se = round(b[2], 2), gain = round((null - deviance(m1)) / 2, 1), gain_compared = round((null - deviance(m)) / 2, 1),
             p_added = signif(if (isTRUE(coef(m2)[["x1"]] > 0)) pchisq(deviance(m) - deviance(m2), 1, lower.tail = FALSE) else 1, 2)) }
out <- if (part != "regression") row(paste("base +", part), near(c(base, v))[use], x0) else {
  d <- data.frame(n = nA, le = log(eA), st[A, ..base])[eA > 0, ]
  g <- bam(n ~ s(teff, k = 12) + s(logg, k = 8) + s(mh, k = 8) + ti(teff, logg, k = 5) + ti(teff, mh, k = 5) + ti(logg, mh, k = 5) + offset(le), family = poisson, data = d, discrete = TRUE); d$le <- 0; lim <- range(predict(g, d))
  xg <- pmax(pmin(as.vector(predict(g, data.frame(le = 0, st[B][use, ..base]))), lim[2]), lim[1]); rbind(row("neighbourhoods, beyond the flexible regression", x0, xg), row("flexible regression, beyond the neighbourhoods", xg, x0)) }
fwrite(out, sprintf("results/021_parts/%s_%s_%s.tsv", cl, arg[2], gsub(" ", "_", part)), sep = "\t"); print(out)
