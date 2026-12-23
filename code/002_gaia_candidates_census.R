# Step 002. What the Gaia DR4 planet candidates are, and what public data can test them.
# In: tables of step 001. Out: results/002_gaia_census.tsv, data/002_gaia_candidates.tsv.gz
suppressPackageStartupMessages(library(data.table)); setDTthreads(1)
raw <- "planet_data/raw/gaia_dr4/"
rd <- function(f) fread(paste0(raw, f, ".csv"), colClasses = list(character = "source_id"))
cand <- rd("gaia_candidates"); src <- rd("gaia_cand_source"); rvs <- rd("gaia_cand_rvs")
orb <- rd("gaia_cand_orbits"); mas <- rd("gaia_cand_masses")
asoi <- cand[grepl("ASOI", gaia_candidate_id)]
# one orbit and one mass per star: astrometric solutions first, highest significance first
orb <- orb[solution_type %like% "Orbital|Astro"][order(-significance)][!duplicated(source_id)]
mas <- mas[order(-exoplanet_candidate_hrd_proba, na.last = TRUE)][!duplicated(source_id)]
star <- unique(asoi, by = "source_id")[, .(source_id, gaia_candidate_id, known_system, origin, solution_type_cat = solution_type, comments)]
rvs[, grvs_mag := NULL]
star <- merge(star, src, by = "source_id", all.x = TRUE)
star <- merge(star, rvs, by = "source_id", all.x = TRUE)
star <- merge(star, orb[, .(source_id, period, eccentricity, inclination, significance)], by = "source_id", all.x = TRUE)
star <- merge(star, mas[, .(source_id, m1, m2, m2_dark = m2_lower, m2_luminous = m2_upper, pexo = exoplanet_candidate_hrd_proba, plow = lowmass_candidate_hrd_proba)], by = "source_id", all.x = TRUE)
star[, dist_pc := 1000 / parallax]
star[, a_au := (fifelse(is.na(m1), 1, m1) * (period / 365.25)^2)^(1/3)]
star[, rstar := fifelse(is.na(m1), 1, m1)^0.9]                    # dwarf mass-radius relation, for transit odds only
star[, p_transit := 0.00465 * rstar / a_au]
star[, M_G := phot_g_mean_mag + 5 * log10(parallax) - 10 - fifelse(is.na(ag), 0, ag)]
out <- list()
add <- function(what, value) out[[length(out) + 1]] <<- data.table(quantity = what, value = as.character(value))
q <- function(x, p = c(.05, .5, .95)) paste(signif(quantile(x, p, na.rm = TRUE), 3), collapse = " / ")
add("rows in the Gaia candidate table", nrow(cand)); add("astrometric entries", nrow(asoi)); add("astrometric candidate stars", nrow(star))
add("of these, already known planet hosts (Gaia's own flag)", star[known_system != "", .N])
add("with comment REJECTED, SPURIOUS or SB2", star[comments %like% "REJECT|SPUR|SB2", .N])
add("exoplanet probability > 0.5", star[pexo > .5, .N]); add("companion < 13 Jupiter masses if it is dark", star[m2_dark * 1047.6 < 13, .N])
add("the same stars: median companion mass in Jupiter masses if it shines", star[m2_dark * 1047.6 < 13, round(median(m2_luminous * 1047.6, na.rm = TRUE))])
add("G magnitude 5/50/95%", q(star$phot_g_mean_mag)); add("distance pc 5/50/95%", q(star$dist_pc)); add("period d 5/50/95%", q(star$period))
add("with 10 or more Gaia velocity epochs", star[rv_nb_transits >= 10, .N])
add("with a mean single-epoch velocity error < 2 km/s", star[rv_mean_of_errors < 2, .N])
add("some epochs double-lined", star[fraction_double_lined > 0, .N])
add("velocity scatter inconsistent with constant (p < 0.001)", star[rv_chisq_pvalue < .001, .N])
add("the same among exoplanet probability > 0.5", star[pexo > .5 & rv_chisq_pvalue < .001, .N])
add("G < 11 (reach of archival high-precision velocities)", star[phot_g_mean_mag < 11, .N])
add("G < 13.5 (TESS light curves already extracted)", star[phot_g_mean_mag < 13.5, .N])
add("expected number that transit at all, whole list if all were planets", round(sum(star$p_transit, na.rm = TRUE), 1))
add("expected number with a transit inside 150 days of TESS data", round(sum(star$p_transit * pmin(1, 150 / star$period), na.rm = TRUE), 1))
# velocity scatter against random stars of the same brightness (dwarfs and subgiants, G_RVS 7 to 12)
ctl <- rd("gaia_control_rvs")[rv_template_logg > 3.5 & !source_id %in% cand$source_id & rv_nb_transits >= 10 & !is.na(rv_chisq_pvalue)]
mg <- function(x) cut(x, c(7, 9, 10, 11, 12)); ctl[, bin := mg(grvs_mag)]
s2 <- star[rv_nb_transits >= 10 & !is.na(rv_chisq_pvalue) & rv_template_logg > 3.5][, bin := mg(grvs_mag)]
frac <- function(d) d[!is.na(bin), .(n = .N, variable = mean(rv_chisq_pvalue < .001), double = mean(fraction_double_lined > 0)), keyby = bin]
grp <- list(`random stars` = ctl, `candidates, planet probability > 0.5` = s2[pexo > .5], `candidates, probability 0.1 to 0.5` = s2[pexo > .1 & pexo <= .5], `candidates, other` = s2[is.na(pexo) | pexo <= .1])
vel <- rbindlist(lapply(grp, frac), idcol = "group"); fwrite(vel, "results/002_velocity_scatter.tsv", sep = "\t"); print(vel)
res <- rbindlist(out); fwrite(res, "results/002_gaia_census.tsv", sep = "\t"); print(as.data.frame(res), right = FALSE)
fwrite(star, "data/002_gaia_candidates.tsv.gz", sep = "\t")
