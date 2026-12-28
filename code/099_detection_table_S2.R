# Step 099. The detection probabilities of step 004 (Figure 2c, Section 3.1), computed again for the 141,720 Kepler stars of Table S2 instead of the 151,119 of the first selection.
# Out: results/099_detection_table_S2.tsv
suppressPackageStartupMessages(library(data.table)); setDTthreads(1)
s0 <- fread("planet_data/raw/nasa_kepler_stellar/kepler_dr25_stars.csv")
t2 <- fread("paper/supp/Table_S2_searched_stars.csv")[survey == "Kepler"]
cat("Table S2 Kepler stars:", nrow(t2), "\n")
ok <- function(s) s[is.finite(rrmscdpp06p0) & rrmscdpp06p0 > 0 & is.finite(dataspan * dutycycle * mass * radius)]
A <- ok(s0[logg > 4 & teff > 3000 & teff < 7000 & is.finite(feh)]); B <- ok(s0[kepid %in% t2$survey_id])
cat("first selection:", nrow(A), " Table S2 stars found in the Kepler table with usable values:", nrow(B), " in both:", sum(B$kepid %in% A$kepid), "\n")
Pb <- c(1, 10, 100, 400); Rb <- c(1, 2, 4, 8, 16); bins <- CJ(ip = 1:3, ir = 1:4)
f <- function(s) { pdet <- function(P, R) { a <- (s$mass * (P / 365.25)^2)^(1/3); geom <- pmin(1, 0.00465 * s$radius / a); dur <- 13 * (P / 365.25)^(1/3) * s$radius / s$mass^(1/3) * pi / 4
    cdpp <- fifelse(dur < 4.5, s$rrmscdpp03p0, fifelse(dur < 9, s$rrmscdpp06p0, s$rrmscdpp12p0)); ntr <- s$dataspan * s$dutycycle / P; mes <- (R * 0.00916 / s$radius)^2 * 1e6 / cdpp * sqrt(ntr)
    geom * 0.940 * pgamma(mes, 30.87, scale = 0.271) * pmin(1, pmax(0, ntr - 2)) }
  sapply(seq_len(nrow(bins)), function(b) { gp <- exp(log(Pb[bins$ip[b]]) + (1:4 - .5) / 4 * log(Pb[bins$ip[b] + 1] / Pb[bins$ip[b]])); gr <- exp(log(Rb[bins$ir[b]]) + (1:4 - .5) / 4 * log(2)); mean(sapply(gp, function(P) sapply(gr, function(R) mean(pdet(P, R), na.rm = TRUE)))) }) }
o <- data.table(P = paste(Pb[bins$ip], Pb[bins$ip + 1], sep = "-"), R = paste(Rb[bins$ir], Rb[bins$ir + 1], sep = "-"), first_151119 = signif(100 * f(A), 3), table_S2 = signif(100 * f(B), 3)); print(o); fwrite(o, "results/099_detection_table_S2.tsv", sep = "\t")
