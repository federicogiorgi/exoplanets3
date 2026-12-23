# Step 010. Gate 1: planets per 100 stars from our star table and detection probabilities, against three published
# analyses of the same telescope (Petigura 2018, Hsu 2019, Kunimoto & Matthews 2020). Our Kepler tables are those of step 007.
# Out: results/010_gate1_rates.tsv
suppressPackageStartupMessages(library(data.table)); setDTthreads(1); set.seed(1)
code <- readLines("code/007_kepler_homogeneous.R"); eval(parse(text = code[seq_len(grep("^# Expected planets per star", code) - 1)]))   # star table s, planets k
s0 <- s; k0 <- k
# The chance of a transit changes several-fold within a decade of period, and planets are not spread evenly in it, so rates
# are measured in narrow cells (period step `dp` in log10, radius step a factor 2^dr) and then summed.
measure <- function(Pb, Rb, keep, dp = .1, dr = .25) { s <- s0[keep]; k <- k0[kepid %in% s$kepid]
  rbindlist(lapply(seq_len(length(Pb) - 1), function(i) { np <- max(1, round(log10(Pb[i + 1] / Pb[i]) / dp)); pe <- exp(seq(log(Pb[i]), log(Pb[i + 1]), length.out = np + 1)); re <- 2^seq(log2(Rb[1]), log2(Rb[5]), dr)
    cell <- CJ(ip = seq_len(np), ir = seq_len(length(re) - 1)); cell[, e := { P <- sqrt(pe[ip] * pe[ip + 1]); a <- (s$mass * (P / 365.25)^2)^(1/3); dur <- 13 * (P / 365.25)^(1/3) * s$radius / s$mass^(1/3) * pi / 4; ntr <- s$dataspan * s$dutycycle / P
      cdpp <- fifelse(dur < 4.5, s$rrmscdpp03p0, fifelse(dur < 9, s$rrmscdpp06p0, s$rrmscdpp12p0)); geo <- pmin(1, 0.00465 * s$radius / a) * 0.94 * pmin(1, pmax(0, ntr - 2)); unit <- (0.00916 / s$radius)^2 * 1e6 / cdpp * sqrt(ntr)
      vapply(ir, function(r) sum(geo * pgamma(re[r] * re[r + 1] * unit, 30.87, scale = 0.271)), 0) }, by = ip]
    kk <- k[koi_period >= pe[1] & koi_period < pe[np + 1] & R >= re[1] & R < re[length(re)]]; h <- kk[, .N, by = .(ip = findInterval(koi_period, pe), ir = findInterval(R, re))]; cell <- merge(cell, h, by = c("ip", "ir"), all.x = TRUE)[is.na(N), N := 0L]
    cell[, .(detected = sum(N), ours = 100 * sum(N / e), se = 100 * sqrt(sum(N / e^2))), by = .(j = findInterval(re[ir] * 1.0001, Rb))][, .(days = paste(Pb[i], Pb[i + 1], sep = "-"), radii = paste(Rb[j], Rb[j + 1], sep = "-"), detected, ours, se)] })) }
Rb <- c(1, 2, 4, 8, 16); fgk <- s0$teff > 4700 & s0$teff < 6500
pub <- rbind(data.table(study = "Petigura 2018", days = rep(c("1-10", "10-100"), each = 4), radii = rep(c("1-2", "2-4", "4-8", "8-16"), 2), published = c(8.2, 3.3, .37, .52, 23.1, 29.6, 2.85, .74)),
  data.table(study = "Kunimoto 2020", days = rep(c("0.78-12.5", "12.5-100"), each = 4), radii = rep(c("1-2", "2-4", "4-8", "8-16"), 2), published = c(9.4, 5.4, .53, .74, 8.5, 29.9, 2.4, 1.7)),
  data.table(study = "Hsu 2019", days = rep(c("1-8", "8-16", "16-128"), each = 4), radii = rep(c("1-2", "2-4", "4-8", "8-16"), 3), published = c(8.9, 2.95, .28, .60, 9.9, 6.4, .46, .26, 35.9, 38.8, 3.7, 2.7)))
our <- rbind(measure(c(1, 10, 100), Rb, fgk), measure(c(.78, 12.5, 100), Rb, fgk), measure(c(1, 8, 16, 128), Rb, fgk))
g <- merge(pub, our, by = c("days", "radii"), sort = FALSE)[, ratio := round(ours / published, 2)]; g[, `:=`(ours = signif(ours, 3), se = signif(se, 2))]
fwrite(g, "results/010_gate1_rates.tsv", sep = "\t"); wide <- measure(c(1, 10, 100), Rb, fgk, dp = 1, dr = 1); fine <- measure(c(1, 10, 100), Rb, fgk, dp = .05, dr = .125)
cat("does the cell size matter? rate per 100 stars with one-decade cells, 0.1 cells, 0.05 cells\n"); print(cbind(wide[, .(days, radii, wide = round(ours, 2))], used = round(measure(c(1, 10, 100), Rb, fgk)$ours, 2), finer = round(fine$ours, 2)))
cat("FGK stars:", sum(fgk), "\n"); print(g)
cat("median ratio by study:\n"); print(g[, .(median_ratio = median(ratio), lowest = min(ratio), highest = max(ratio)), by = study]); print(g[, .(median_ratio = median(ratio), n = .N), by = radii])
