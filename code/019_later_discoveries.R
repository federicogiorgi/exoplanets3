# Step 019. Do groups of similar stars, learned from the Kepler list of 2017, predict which stars gained a planet from 2019 on?
# Settings: Text S1 of the paper, part B. The list of 2017 is the automated DR25 list, also in the star table (step 007).
# The area under the curve comes from ten folds, drawn 20 times; its gain is also measured on 1,000 samples of the stars drawn with replacement.
# Out: results/019_later_discoveries.tsv
suppressPackageStartupMessages({library(data.table); library(bit64); library(RANN)}); setDTthreads(2); set.seed(1)
raw <- "planet_data/raw/"; st <- readRDS("planet_data/processed/star_table.rds")[survey == "Kepler" & teff > 3900 & teff < 6800]
p <- fread("data/008_planets.tsv.gz", colClasses = list(character = "gaia_dr3"))[status == "confirmed"]                     # NASA's list, which dates every planet
g <- rbindlist(lapply(list.files(paste0(raw, "gaia_dr4_hosts"), "block.*csv", full.names = TRUE), fread, colClasses = list(character = c("dr3", "dr4_source_id"))))
g <- g[order(angular_distance)][!duplicated(dr3)]
f3 <- c("teff", "logg", "mh"); mid <- sapply(st[, ..f3], mean); sdv <- sapply(st[, ..f3], sd)
zed <- function(d) { z <- scale(as.matrix(d[, ..f3]), mid, sdv); z[z > 4] <- 4; z[z < -4] <- -4; z }; Z <- zed(st)
k <- sum(st$n_small) / sum(st$e_small)
# frequency of small planets (1.4 to 4 Earth radii, 1 to 25 days) among the most similar Kepler stars; own = the star may itself be among them and is left out
size <- min(8000, max(1000, ceiling(20 / (sum(st$e_small) * k / nrow(st)))))
near <- function(z, own = FALSE) { site <- if (own) suppressWarnings(kmeans(z, 3000, iter.max = 15, algorithm = "MacQueen")) else list(centers = z, cluster = seq_len(nrow(z)))
  q <- nn2(Z, site$centers, size); n <- st$n_small; e <- st$e_small; n2 <- rowSums(matrix(n[q$nn.idx], nrow(q$nn.idx)))[site$cluster]; e2 <- rowSums(matrix(e[q$nn.idx], nrow(q$nn.idx)))[site$cluster]
  if (own) { inside <- sqrt(rowSums((z - site$centers[site$cluster, ])^2)) <= q$nn.dists[site$cluster, size] + 1e-9; n2 <- n2 - inside * n; e2 <- e2 - inside * e }
  log((n2 + 5) / (e2 * k + 5)) }
auc <- function(y, x) { r <- rank(x); (sum(r[y]) - sum(y) * (sum(y) + 1) / 2) / (sum(y) * sum(!y)) }
test <- function(name, d, base) { m0 <- glm(reformulate(base, "later"), binomial, d); m1 <- update(m0, . ~ . + freq); b <- summary(m1)$coefficients["freq", ]
  folds <- function(f, seed) { set.seed(seed); fold <- integer(nrow(d)); for (y in c(FALSE, TRUE)) { w <- which(d$later == y); fold[w] <- sample(rep(1:10, length.out = length(w))) }
    s <- numeric(nrow(d)); for (i in 1:10) s[fold == i] <- predict(suppressWarnings(glm(f, binomial, d[fold != i])), d[fold == i]); s }
  R <- if (nrow(d) > 5000) 2 else 20; s0 <- sapply(1:R, folds, f = formula(m0)); s1 <- sapply(1:R, folds, f = formula(m1)); a0 <- apply(s0, 2, auc, y = d$later); a1 <- apply(s1, 2, auc, y = d$later)
  p0 <- rowMeans(s0); p1 <- rowMeans(s1); set.seed(2); gain <- replicate(if (nrow(d) > 5000) 200 else 1000, { i <- sample.int(nrow(d), replace = TRUE); auc(d$later[i], p1[i]) - auc(d$later[i], p0[i]) })
  data.table(test = name, stars = nrow(d), gained = sum(d$later), slope = round(b[1], 2), se = round(b[2], 2), p_one_sided = signif(pnorm(b[3], lower.tail = FALSE), 2), auc_simple = round(mean(a0), 3), auc_with_groups = round(mean(a1), 3), auc_gain = round(mean(a1) - mean(a0), 3), auc_gain_low = round(quantile(gain, .025), 3), auc_gain_high = round(quantile(gain, .975), 3), auc_groups_alone = round(auc(d$later, d$freq), 3)) }

# Test 1: stars known to have planets by 2018, outside the Kepler list
all <- fread(paste0(raw, "nasa_koi_dr25_auto/koi_dr25_auto.csv")); koi <- all[koi_pdisposition == "CANDIDATE"]
h <- p[, .(first = min(year), known = sum(year <= 2018), later = any(year > 2018), method = method[which.min(year)], kepler = any(facility == "Kepler" | grepl("^(Kepler|KOI|KIC)", planet)), gaia_dr3 = gaia_dr3[1], ra = ra[1], dec = dec[1]), star][first <= 2018]
h <- merge(h, g[, .(gaia_dr3 = dr3, dr4_source_id, G = phot_g_mean_mag, teff, logg, mh)], by = "gaia_dr3"); h[, how := fifelse(method %in% c("Transit", "Radial Velocity"), method, "Other")]
d1 <- h[!kepler & !dr4_source_id %in% st$source_id & teff > 3900 & teff < 6800 & logg > 3.9 & !is.na(mh) & !is.na(G)]; d1[, freq := near(zed(d1))]
base <- c("poly(G, 2)", "how", "log(known)", "first"); out <- test("1. known hosts outside the Kepler list", d1, base)
out <- rbind(out, test("1a. only hosts found by transit", d1[how == "Transit"], setdiff(base, "how")), test("1b. only hosts found by radial velocity", d1[how == "Radial Velocity"], setdiff(base, "how")))

# Test 2: searched Kepler stars that gained a planet which was not in the list of 2017
hg <- merge(p, g[, .(gaia_dr3 = dr3, dr4_source_id)], by = "gaia_dr3")[dr4_source_id %in% st$source_id]; hg[, kepid := st$id[match(dr4_source_id, st$source_id)]]
hit <- koi[hg, on = .(kepid), allow.cartesian = TRUE, nomatch = NA][, .(listed = any(abs(koi_period / period_d - 1) < .01, na.rm = TRUE), year = year[1], facility = facility[1], period_d = period_d[1], radius_e = radius_e[1]), .(planet, kepid)]
new <- hit[year > 2018 & !listed]; cat("planets confirmed since 2019 around searched Kepler stars:", sum(hit$year > 2018), " not in the list of 2017:", nrow(new), "\n"); print(new[, .N, facility]); print(new[order(period_d)][1:12])
st[, `:=`(later = id %in% new$kepid, known = planets, freq = near(Z, TRUE))]; b2 <- c("log(e_small + 1e-6)", "poly(G, 2)", "known")
out <- rbind(out, test("2. searched Kepler stars", st, b2), test("2a. without any planet in the list of 2017", st[known == 0], setdiff(b2, "known")))
# most of the planets of test 2 had been in the list of 2017 as rejected signals; without them
seen <- all[new, on = .(kepid), allow.cartesian = TRUE, nomatch = NA][, .(rejected = any(abs(koi_period / period_d - 1) < .01, na.rm = TRUE)), .(planet, kepid)]; cat("of the new ones, rejected in the list of 2017:", sum(seen$rejected), "\n")
st[, later := id %in% seen[rejected == FALSE, kepid]]; out <- rbind(out, test("2b. without the planets that the list of 2017 had rejected", st, b2))
fwrite(out, "results/019_later_discoveries.tsv", sep = "\t"); print(out); cat("neighbourhood size:", size, "\n")
