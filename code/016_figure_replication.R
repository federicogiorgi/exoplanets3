# Step 016. Figure of the main result of Phase 1: planet frequency among similar stars, learned in one survey and found in the other.
# Stars of the tested survey are put in eight classes by the frequency that the other survey predicts for stars like them.
# Out: plots/016_replication.png, results/016_replication_bins.tsv
suppressPackageStartupMessages({library(data.table); library(RANN); library(ggplot2)}); setDTthreads(1); set.seed(1)
st <- readRDS("planet_data/processed/star_table.rds"); tot <- 100 * attr(st, "planets_per_star"); st <- st[survey %in% c("Kepler", "K2") & teff > 3900 & teff < 6800]
cat("stars present in both surveys:", length(intersect(st[survey == "Kepler", source_id], st[survey == "K2", source_id])), "\n")
f3 <- c("teff", "logg", "mh"); Z <- scale(as.matrix(st[, ..f3])); Z[Z > 4] <- 4; Z[Z < -4] <- -4; sv <- split(seq_len(nrow(st)), st$survey)
name <- c(small = "Small planets (1.4 to 4 Earth radii)", giant_short = "Giant planets (4 to 16 Earth radii)")
o <- rbindlist(lapply(names(name), function(cl) rbindlist(lapply(list(c("Kepler", "K2"), c("K2", "Kepler")), function(ab) { A <- sv[[ab[1]]]; B <- sv[[ab[2]]]; n <- st[[paste0("n_", cl)]]; e <- st[[paste0("e_", cl)]]
  e <- e * ifelse(st$survey == ab[1], sum(n[A]) / sum(e[A]), sum(n[B]) / sum(e[B]))                         # each survey on its own average
  size <- min(8000, max(1000, ceiling(20 / (sum(e[A]) / length(A))))); site <- kmeans(Z[B, ], 1500, iter.max = 15, algorithm = "MacQueen"); nb <- nn2(Z[A, ], site$centers, size)$nn.idx; nA <- n[A]; eA <- e[A]
  r <- ((rowSums(matrix(nA[nb], nrow(nb))) + 5) / (rowSums(matrix(eA[nb], nrow(nb))) + 5))[site$cluster]
  q <- frank(r, ties.method = "first"); w <- cumsum(e[B][order(r)]); k <- integer(length(B)); k[order(r)] <- pmin(8L, 1L + as.integer(8 * w / max(w) * .999999))    # equal expected planets per class
  data.table(r, k, n = n[B], e = e[B])[, .(stars = .N, predicted = tot[cl] * sum(r * e) / sum(e), planets = sum(n), found = tot[cl] * sum(n) / sum(e), low = tot[cl] * qgamma(.025, sum(n)) / sum(e), high = tot[cl] * qgamma(.975, sum(n) + 1) / sum(e)), by = k][order(k)][, `:=`(class = name[[cl]], test = sprintf("Learned in %s, found in %s", ab[1], ab[2]))] }))))
fwrite(o, "results/016_replication_bins.tsv", sep = "\t"); print(o[, .(class, test, k, stars, planets, predicted = round(predicted, 1), found = round(found, 1), low = round(low, 1), high = round(high, 1))], nrows = 40)
o[, class := factor(class, name)][, test := factor(test, c("Learned in Kepler, found in K2", "Learned in K2, found in Kepler"))]
p <- ggplot(o, aes(predicted, found)) + geom_abline(slope = 1, colour = "#9a9a9a", linetype = "22") + geom_linerange(aes(ymin = low, ymax = high), colour = "#257de0", linewidth = .7) + geom_point(colour = "#257de0", size = 2.6) +
  facet_wrap(~ class + test, scales = "free", labeller = labeller(.multi_line = TRUE)) + expand_limits(x = 0, y = 0) +
  labs(x = "Planets per 100 stars predicted by the other survey, from similar stars", y = "Planets per 100 stars found", title = "Groups of similar stars keep their planets from one survey to the next",
    subtitle = "Orbits of 1 to 25 days, corrected for missed planets. Dashed line: perfect agreement. Bars: 95% range.") +
  theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"), strip.text = element_text(hjust = 0, size = 10), plot.background = element_rect(fill = "white", colour = NA))
ggsave("plots/016_replication.png", p, width = 8, height = 7, dpi = 150)
