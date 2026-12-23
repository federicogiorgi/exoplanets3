# Step 020. Which Gaia candidates are pairs of stars? Their lines should separate and merge along the orbit, so the measured width varies.
# Each star is compared with its 200 most similar quiet stars, single as far as Gaia can tell. The velocity scatter is compared in the same way; it finds unequal pairs. Settings: Text S1 of the paper, part C.
# Out: data/020_line_width.tsv.gz (all candidates), results/020_flag_rates.tsv, results/020_pair_share.tsv, results/020_pair_share_alternatives.tsv
suppressPackageStartupMessages({library(data.table); library(RANN)}); setDTthreads(2); set.seed(1)
raw <- "planet_data/raw/gaia_dr4_phase2/"; rd <- function(f) fread(paste0(raw, f), colClasses = list(character = "source_id"))
usable <- function(d) d[vbroad_nb_transits > 7 & !is.na(vbroad_std_dev) & !is.na(teff) & grvs_mag < 11 & !is.na(rv_std_dev)]
ctl <- rbindlist(lapply(list.files(raw, "^control_[0-9]+[.]csv"), rd)); ctl <- unique(ctl, by = "source_id"); cand <- unique(rd("candidates_rvs.csv"), by = "source_id"); pairs <- unique(rbindlist(lapply(list.files(raw, "^pairs_"), rd)), by = "source_id")      # real pairs with a measured brightness ratio; Gaia gives no widths for its double-lined stars
ctl <- usable(ctl)[!source_id %in% c(cand$source_id, pairs$source_id) & logg > 3.5]; cat("comparison stars:", nrow(ctl), " candidates that can be compared:", nrow(usable(cand)), "of", nrow(cand), " known pairs:", nrow(usable(pairs)), "\n")
random <- ctl[sample(.N, 4000)]; ctl <- ctl[ruwe < 1.15 & rv_chisq_pvalue > .01]; cat("quiet stars:", nrow(ctl), "\n")
hold <- sample(nrow(ctl), nrow(ctl) %/% 5); test <- ctl[hold]; ref <- ctl[-hold]
f <- function(d) cbind(d$teff / 200, d$logg / .15, d$grvs_mag / .3, log(d$vbroad_nb_transits) / .3)      # one unit = a difference that still counts as similar
rank200 <- function(d) { nb <- nn2(f(ref), f(d), 200); at <- function(v, x) rowMeans(matrix(v[nb$nn.idx], nrow(d)) < x)
  d[, `:=`(width_rank = at(ref$vbroad_std_dev, vbroad_std_dev), velocity_rank = at(ref$rv_std_dev, rv_std_dev), usual_scatter = apply(matrix(ref$vbroad_std_dev[nb$nn.idx], nrow(d)), 1, median),
           limit = apply(matrix(ref$vbroad_std_dev[nb$nn.idx], nrow(d)), 1, quantile, .99), farthest = nb$nn.dists[, 200])]; d }
test <- rank200(copy(test)); random <- rank200(copy(random)); cand <- merge(cand, rank200(usable(cand))[, .(source_id, width_rank, velocity_rank, usual_scatter, limit, farthest)], by = "source_id", all.x = TRUE); pairs <- rank200(usable(pairs))
info <- fread("data/002_gaia_candidates.tsv.gz", colClasses = list(character = "source_id"))[, .(source_id, gaia_candidate_id, known_system, origin, solution_type_cat, comments, period, eccentricity, inclination, m1, m2_dark, m2_luminous, pexo, plow, dist_pc)]
cand <- merge(unique(info, by = "source_id"), cand, by = "source_id")[grepl("ASOI", gaia_candidate_id)]
dup <- rd("criteria_k1_a0.csv")[order(-strict_sample)]; cand <- merge(cand, unique(dup, by = "source_id")[, .(source_id, tier, gold_sample, p_dark, c_bright)], by = "source_id", all.x = TRUE)

pairs <- pairs[is.finite(fluxratio) & fluxratio < 1.2]
kind <- function(d) fcase(grepl("REJ|SPUR|SB2", d$comments), "candidates: rejected or double-lined for the Gaia team", d$known_system != "", "candidates: planets known before", d$gold_sample %in% TRUE, "candidates: Gaia's gold sample", d$pexo > .5, "candidates: planet probability above 0.5", default = "candidates: the others")
cand[, kind := kind(cand)]; grp <- rbind(test[, .(group = "quiet stars held out", width_rank, velocity_rank)], random[, .(group = "random stars", width_rank, velocity_rank)], pairs[, .(group = fifelse(fluxratio > .4, "known pairs, second star above 40% of the light of the first", "known pairs, second star 20 to 40%"), width_rank, velocity_rank)], cand[!is.na(width_rank), .(group = kind, width_rank, velocity_rank)])
rate <- grp[, { w <- sum(width_rank > .99); b <- binom.test(w, .N)$conf.int; v <- sum(velocity_rank > .99); .(stars = .N, width_flagged = w, percent = round(100 * w / .N, 1), low = round(100 * b[1], 1), high = round(100 * b[2], 1), velocity_flagged = v, velocity_percent = round(100 * v / .N, 1), both = sum(width_rank > .99 & velocity_rank > .99)) }, group]
print(rate); fwrite(rate, "results/020_flag_rates.tsv", sep = "\t")

cand[, verdict := fcase(is.na(width_rank), "no widths", width_rank > .99, "width varies", velocity_rank > .99, "velocity varies", default = "quiet")]
print(cand[, .N, keyby = .(kind, verdict)] |> dcast(kind ~ verdict, value.var = "N", fill = 0))
# share of near-equal pairs in each kind of candidate: (flagged - false alarms) / (sensitivity - false alarms); ranges from 20,000 draws of the three measured rates
b <- function(x, n) rbeta(20000, x + .5, n - x + .5); near <- pairs[fluxratio > .4]; fa <- b(sum(test$width_rank > .99), nrow(test)); po <- b(sum(near$width_rank > .99), nrow(near))
lim <- cand[!is.na(width_rank), { x <- (b(sum(width_rank > .99), .N) - fa) / (po - fa); q <- round(100 * pmax(0, quantile(x, c(.5, .025, .975))), 1); .(candidates = .N, flagged = sum(width_rank > .99), pairs_percent = q[1], low = q[2], high = q[3]) }, by = kind]
print(lim); fwrite(lim, "results/020_pair_share.tsv", sep = "\t")
# the same with other choices: false flags from the random stars, which include real pairs; sensitivity from the known pairs with a fainter second star too
alt <- rbindlist(lapply(c("quiet stars held out", "random stars"), function(g) rbindlist(lapply(c("above 40%", "above 20%"), function(l) { w <- if (g == "random stars") random else test; q <- if (l == "above 40%") near else pairs[fluxratio > .2]; fa <- b(sum(w$width_rank > .99), nrow(w)); po <- b(sum(q$width_rank > .99), nrow(q))
  cand[!is.na(width_rank), { x <- round(100 * pmax(0, quantile((b(sum(width_rank > .99), .N) - fa) / (po - fa), c(.5, .025, .975))), 1); .(false_flags_from = g, second_star_light = l, sensitivity = round(mean(q$width_rank > .99), 3), pairs_percent = x[1], low = x[2], high = x[3]) }, by = kind] }))))
print(alt[grepl("gold|above|others", kind)]); fwrite(alt, "results/020_pair_share_alternatives.tsv", sep = "\t"); cat("sensitivity on near-equal pairs:", round(mean(near$width_rank > .99), 2), "\n")
fwrite(cand[, .(source_id, gaia_candidate_id, kind, period, m2_dark, pexo, dist_pc, grvs_mag, teff, vbroad_nb_transits, vbroad_mean, vbroad_std_dev, usual_scatter, width_rank, velocity_rank, verdict)], "data/020_line_width.tsv.gz", sep = "\t")
