# Step 011. One table of searched stars for two surveys, Kepler and K2, all described by Gaia DR4 with the same cuts.
# For every star: the number of planets a survey should have found if the star had the average Kepler planets. The average is measured in
# narrow cells (0.1 in log period, a factor 2^(1/4) in radius); K2 stars get the same planets seen through the K2 detection curve.
# Two more sets of columns serve as checks of step 013: own_* are the expected planets with the average planets of K2 instead of Kepler, so that nothing
# measured by Kepler enters a test that learns from K2; firm_* are the planets found without the low-priority candidates of Zink 2021 (flag LPPC).
# Out: planet_data/processed/star_table.rds, results/011_star_table.tsv
suppressPackageStartupMessages(library(data.table)); setDTthreads(1); set.seed(1); RAW <- "planet_data/raw/"; dir.create("planet_data/processed", showWarnings = FALSE)
code <- readLines("code/007_kepler_homogeneous.R"); eval(parse(text = code[seq_len(grep("^# Expected planets per star", code) - 1)])); ks_s <- merge(s, ga[, .(source_id, ra, dec, parallax, G = phot_g_mean_mag)], by = "source_id"); ks_k <- k
# --- K2 stars: noise of every searched star and campaign, matched to Gaia by position with the rule used for Kepler
rd <- function(f) { x <- readLines(paste0(RAW, "k2/", f)); x <- x[!startsWith(x, "#") & nzchar(x)]; fread(text = x[-(2:3)], sep = "\t", colClasses = "character", strip.white = TRUE)[, lapply(.SD, trimws)] }
cd <- rd("zink2021_cdpp.tsv")[, .(epic = as.integer(EPIC), camp = as.integer(CAMP), c1 = as.numeric(CDPP10), c3 = as.numeric(CDPP30), c7 = as.numeric(CDPP70), c10 = as.numeric(CDPP100))][is.finite(c1 * c3 * c7 * c10) & c3 > 0]
cat("K2 noise rows:", nrow(cd), " repeated star-campaign rows:", sum(duplicated(cd[, .(epic, camp)])), "\n"); cd <- unique(cd, by = c("epic", "camp"))
tg <- unique(fread(paste0(RAW, "k2/nasa_k2targets.csv"), select = c("epic_number", "ra", "dec", "k2_kepmag")), by = "epic_number")[epic_number %in% cd$epic, .(epic = epic_number, kra = ra, kdec = dec, kepmag = k2_kepmag)]
g2 <- rbindlist(lapply(list.files(paste0(RAW, "gaia_dr4_k2_fields"), "csv$", full.names = TRUE), fread, colClasses = list(character = "source_id")))[is.finite(teff * logg * mh)]
g2[, `:=`(r0 = ra - fcoalesce(pmra, 0) * 17 / 3.6e6 / cospi(dec / 180), d0 = dec - fcoalesce(pmdec, 0) * 17 / 3.6e6)]
cell <- 0.002; g2[, `:=`(ci = floor(d0 / cell), cj = floor(r0 * cospi(round(d0) / 180) / cell))]; tg[, `:=`(ci = floor(kdec / cell), cj = floor(kra * cospi(round(kdec) / 180) / cell))]; setkey(g2, ci, cj); nb <- CJ(di = -1:1, dj = -1:1)
m <- rbindlist(lapply(1:9, function(i) g2[tg[, .(ci = ci + nb$di[i], cj = cj + nb$dj[i], epic, kra, kdec, kepmag)], on = .(ci, cj), nomatch = NULL, allow.cartesian = TRUE]))
m[, sep := 3600 * sqrt((d0 - kdec)^2 + ((r0 - kra) * cospi(kdec / 180))^2)]; m <- m[sep < 2 & (is.na(kepmag) | abs(phot_g_mean_mag - kepmag) < 0.6)][order(sep)][!duplicated(epic)][!duplicated(source_id)]
k2 <- m[, .(id = epic, source_id, ra, dec, parallax, G = phot_g_mean_mag, teff, logg, mh, ruwe)][, mass := pmin(1.5, pmax(.2, (teff / 5772)^1.7))][, radius := sqrt(mass / 10^(logg - 4.438))]
# the same K2 stars described without Gaia DR4: temperatures, gravities and metallicities of Hardegree-Ullman 2020 (LAMOST spectra and photometry), put on
# Gaia's scale with one straight line per quantity
hu <- unique(rd("hardegree2020_stars.tsv")[, .(id = as.integer(EPIC), teff_h = as.numeric(Teff), logg_h = as.numeric(logg), mh_h = as.numeric(`[Fe/H]`))][is.finite(teff_h * logg_h * mh_h)], by = "id")
alt <- merge(k2, hu, by = "id"); for (v in c("teff", "logg", "mh")) { h <- alt[[paste0(v, "_h")]]; cat("independent", v, ": correlation with Gaia", round(cor(h, alt[[v]], method = "spearman"), 2), " median difference", round(median(h - alt[[v]]), 2), "\n")
  q <- abs(h - alt[[v]] - median(h - alt[[v]])) < 3 * mad(h - alt[[v]]); alt[, (v) := (h - mean(h[q])) / sd(h[q]) * sd(get(v)[q]) + mean(get(v)[q])] }
alt <- alt[logg > 3.9 & teff > 3000 & teff < 7000][, mass := pmin(1.5, pmax(.2, (teff / 5772)^1.7))][, radius := sqrt(mass / 10^(logg - 4.438))]; cd0 <- cd
cd <- cd[epic %in% k2$id][, i := match(epic, k2$id)]
p <- rd("zink2021_planets.tsv")[, .(id = as.integer(EPIC), period = as.numeric(Per), ror = as.numeric(Ratio), flag = VFlag, dur = as.numeric(tDur))]; nall <- nrow(p); p <- p[flag != "FP"][order(id, period)]
p <- p[!(id == shift(id, fill = -1L) & abs(log(period / shift(period, fill = 1))) < .005)]; cat("K2 candidates:", nall, " without false positives and repeats:", nrow(p), " around matched dwarfs:", sum(p$id %in% k2$id), "\n")
p0 <- p; p <- p[id %in% k2$id][, R := ror * k2$radius[match(id, k2$id)] / 0.00916]
# --- narrow cells
dp <- .1; dr <- .25; pe <- 10^seq(0, 2, dp); re <- 2^seq(0, 4, dr); np <- length(pe) - 1; nr <- length(re) - 1; Pm <- sqrt(pe[-1] * pe[-(np + 1)]); Rm <- sqrt(re[-1] * re[-(nr + 1)])
geo <- function(d, P) pmin(1, 0.00465 * d$radius / (d$mass * (P / 365.25)^2)^(1/3)); hours <- function(d, P) 13 * (P / 365.25)^(1/3) * d$radius / d$mass^(1/3) * pi / 4; ppm <- function(d, R) (R * 0.00916 / d$radius)^2 * 1e6
s <- ks_s; det_kepler <- function(P) { ntr <- s$dataspan * s$dutycycle / P; dur <- hours(s, P); cdpp <- fifelse(dur < 4.5, s$rrmscdpp03p0, fifelse(dur < 9, s$rrmscdpp06p0, s$rrmscdpp12p0)); w <- geo(s, P) * .94 * pmin(1, pmax(0, ntr - 2))
  vapply(Rm, function(R) w * pgamma(ppm(s, R) / cdpp * sqrt(ntr), 30.87, scale = .271), numeric(nrow(s))) }
# K2: detection curve of Zink 2021, table 3 (A-K stars; M dwarfs below 3900 K have their own), at least three transits; campaign lengths in days
span <- c(`1` = 80, `2` = 77, `3` = 69, `4` = 69, `5` = 74, `6` = 78, `7` = 81, `8` = 78, `10` = 69, `11` = 70, `12` = 78, `13` = 80, `14` = 79, `15` = 88, `16` = 79, `17` = 67, `18` = 50)
det_k2 <- function(P) { d <- k2[cd$i]; dur <- hours(d, P); cdpp <- cd[, fifelse(dur < 1.7, c1, fifelse(dur < 4.6, c3, fifelse(dur < 8.4, c7, c10)))]; ntr <- span[as.character(cd$camp)] / P; cool <- d$teff < 3900
  w <- pmin(1, pmax(0, ntr - 2)); g <- geo(k2, P); vapply(Rm, function(R) { mes <- .9488 * ppm(d, R) / cdpp * sqrt(ntr); q <- w * fifelse(cool, .6039 / (1 + exp(-.8455 * (mes - 10.5636))), .6095 / (1 + exp(-.6088 * (mes - 10.8986))))
    miss <- numeric(nrow(k2)); z <- rowsum(log1p(-q), cd$i); miss[as.integer(rownames(z))] <- z[, 1]; g * (1 - exp(miss)) }, numeric(nrow(k2))) }
count <- function(per, R) { t <- table(factor(findInterval(per, pe), 1:np), factor(findInterval(R, re), 1:nr)); matrix(t, np, nr) }
nk <- count(ks_k$koi_period, ks_k$R); n2 <- count(p$period, p$R)
# planet classes used later; long orbits only where Kepler can see them
cls <- list(small_short = list(P = c(1, 10), R = c(1, 4)), small = list(P = c(1, 10^1.4), R = c(2^.5, 4)), small_long = list(P = c(10, 100), R = c(2^.5, 4)), giant = list(P = c(1, 100), R = c(4, 16)), giant_short = list(P = c(1, 10^1.4), R = c(4, 16)))
inside <- function(c, P, R) P >= c$P[1] & P < c$P[2] & R >= c$R[1] & R < c$R[2]
e1 <- matrix(0, nrow(ks_s), length(cls)); e2 <- matrix(0, nrow(k2), length(cls)); sum2 <- sum1 <- matrix(0, np, nr); o1 <- 0 * e1; o2 <- 0 * e2
for (i in seq_len(np)) { d1 <- det_kepler(Pm[i]); d2 <- det_k2(Pm[i]); sum1[i, ] <- colSums(d1); sum2[i, ] <- colSums(d2); f <- nk[i, ] / pmax(sum1[i, ], 1e-9); g <- n2[i, ] / pmax(sum2[i, ], 1e-9)
  for (c in seq_along(cls)) { j <- which(inside(cls[[c]], Pm[i], Rm)); if (length(j)) { e1[, c] <- e1[, c] + d1[, j, drop = FALSE] %*% f[j]; e2[, c] <- e2[, c] + d2[, j, drop = FALSE] %*% f[j]; o1[, c] <- o1[, c] + d1[, j, drop = FALSE] %*% g[j]; o2[, c] <- o2[, c] + d2[, j, drop = FALSE] %*% g[j] } } }
f <- nk / sum1; tot <- sapply(cls, function(c) sum(f[outer(Pm, Rm, function(P, R) inside(c, P, R))])); colnames(e1) <- colnames(e2) <- paste0("e_", names(cls)); colnames(o1) <- colnames(o2) <- paste0("own_", names(cls)); k5 <- c("small", "giant_short")
tally <- function(id, per, R, ids) { x <- sapply(cls, function(c) tabulate(match(id[inside(c, per, R)], ids), length(ids))); colnames(x) <- paste0("n_", names(cls)); x }
firm <- function(x) { x <- x[, paste0("n_", k5)]; colnames(x) <- paste0("firm_", k5); x }
A <- cbind(ks_s[, .(survey = "Kepler", id = kepid, source_id, ra, dec, parallax, G, teff, logg, mh, ruwe, mass, radius)], e1, tally(ks_k$kepid, ks_k$koi_period, ks_k$R, ks_s$kepid), o1[, paste0("own_", k5)], firm(tally(ks_k$kepid, ks_k$koi_period, ks_k$R, ks_s$kepid)), planets = tabulate(match(ks_k$kepid, ks_s$kepid), nrow(ks_s)))
B <- cbind(k2[, .(survey = "K2", id, source_id, ra, dec, parallax, G, teff, logg, mh, ruwe, mass, radius)], e2, tally(p$id, p$period, p$R, k2$id), o2[, paste0("own_", k5)], firm(p[flag != "LPPC", tally(id, period, R, k2$id)]), planets = tabulate(match(p$id, k2$id), nrow(k2)))
# the independent description goes through the same detection curve with the same Kepler planets
k2 <- alt; cd <- cd0[epic %in% k2$id][, i := match(epic, k2$id)]; pa <- p0[id %in% k2$id][, R := ror * k2$radius[match(id, k2$id)] / 0.00916]; e3 <- matrix(0, nrow(k2), length(cls), dimnames = list(NULL, colnames(e1)))
for (i in seq_len(np)) { d2 <- det_k2(Pm[i]); for (c in seq_along(cls)) { j <- which(inside(cls[[c]], Pm[i], Rm)); if (length(j)) e3[, c] <- e3[, c] + d2[, j, drop = FALSE] %*% f[i, j] } }
C <- cbind(k2[, .(survey = "K2, independent parameters", id, source_id, ra, dec, parallax, G, teff, logg, mh, ruwe, mass, radius)], e3, tally(pa$id, pa$period, pa$R, k2$id), planets = tabulate(match(pa$id, k2$id), nrow(k2)))
st <- rbind(A, B, C, fill = TRUE); attr(st, "planets_per_star") <- tot; saveRDS(st, "planet_data/processed/star_table.rds")
o <- rbindlist(lapply(names(cls), function(c) st[, .(class = c, planets_per_100_stars = round(100 * tot[c], 2), stars = .N, found = sum(get(paste0("n_", c))), expected = round(sum(get(paste0("e_", c))), 1), chance_to_see_one = signif(mean(get(paste0("e_", c))) / tot[c], 2)), by = survey]))
o[, `:=`(ratio = round(found / expected, 2), low = round(qgamma(.025, found) / expected, 2), high = round(qgamma(.975, found + 1) / expected, 2))]; fwrite(o, "results/011_star_table.tsv", sep = "\t"); print(o)
print(st[survey == "K2", .(firm_small = sum(firm_small), expected = sum(e_small), firm_giants = sum(firm_giant_short), expected_giants = sum(e_giant_short), own_small = sum(own_small), own_giants = sum(own_giant_short))])
cat("searched K2 stars with a Gaia dwarf:", nrow(B), " match rate for hosts and for all bright targets:", round(c(mean(unique(rd("zink2021_planets.tsv")$EPIC) %in% B$id), tg[kepmag < 16.3, mean(epic %in% B$id)]), 3), "\n")
print(st[, .(stars = .N, hosts = sum(planets > 0), teff = median(teff), logg = median(logg), mh = median(mh), G = median(G), pc = median(1000 / parallax[parallax > 0])), by = survey])
