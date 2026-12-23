# Step 028. Verdicts of the velocity check of step 026. Out: results/028_velocity_verdicts.tsv
suppressPackageStartupMessages(library(data.table)); D <- "planet_data/raw/velocities/"; cc <- list(character = "source_id")
r <- rbindlist(lapply(list.files("results/026_parts", "^2017.5.*of8", full.names = TRUE), fread, colClasses = cc), fill = TRUE)[!is.na(p)]; r[is.na(known), known := ""]
o <- rbindlist(lapply(c("orbits.csv", "orbits_supp.csv"), function(f) fread(paste0(D, f), colClasses = cc)), fill = TRUE)[is.finite(semi_major_axis)][order(-significance)]; o <- unique(o, by = c("source_id", "solution_type"))
m <- unique(fread(paste0(D, "matches.tsv"), colClasses = cc)[order(sep), .(source_id, sep, pexo)], by = "source_id")
r <- merge(merge(r, o[, .(source_id, solution = solution_type, tilt = inclination, tilt_error = inclination_error, rel = sqrt((semi_major_axis_error / semi_major_axis)^2 + (inclination_error * pi / 180 / tan(inclination * pi / 180))^2))], by = c("source_id", "solution"), all.x = TRUE), m, by = "source_id")
r[, below := (1 - A) / sqrt(pmin(se, 9)^2 + rel^2)]
r[, verdict := fcase(sep > 2, "another star nearby, not judged", p < .01 & abs(A - 1) < 2 * se, "agrees", below > 3 & se < .2, "contradicted", scatter > 5 * K_predicted, "varies far more than predicted", default = "not decided")]
fwrite(r[order(known == "", verdict, p)], "results/028_velocity_verdicts.tsv", sep = "\t"); print(r[, .N, keyby = .(known_before = known != "", verdict)]); cat("median A of the known planets with p < 0.05:", r[known != "" & p < .05, round(median(A), 2)], "of", r[known != "" & p < .05, .N], "\n")
options(width = 200); print(r[known == "" | verdict == "contradicted", .(known, id, star, P, K = K_predicted, A, se, rel = round(rel, 2), below = round(below, 1), p = round(p, 3), scatter, pexo, sep = round(sep, 1), verdict)][order(verdict)])
