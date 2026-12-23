# Step 003. Naive test: cluster all known planet hosts like single cells (scale, PCA, shared-neighbour
# graph, Leiden) and ask whether the clusters are types of star or the surveys that found them.
# Out: results/003_pilot_hosts.tsv, results/003_cluster_by_survey.tsv, plots/003_pilot_hosts.png
suppressPackageStartupMessages({library(data.table); library(igraph); library(uwot); library(ggplot2)}); setDTthreads(1); set.seed(1)
p <- fread("planet_data/raw/nasa_pscomppars/pscomppars.csv")
p[, survey := fcase(discoverymethod == "Microlensing", "Microlensing", discoverymethod == "Radial Velocity", "Radial velocity",
  discoverymethod == "Imaging", "Imaging", disc_facility == "Kepler", "Kepler", disc_facility == "K2", "K2",
  disc_facility %like% "TESS", "TESS", discoverymethod == "Transit", "Ground transit", default = "Other")]
measured <- p[, .(planets = .N, both_measured = sum(pl_bmassprov == "Mass" & !is.na(pl_rade) & !pl_rade_reflink %like% "Calculated"),
                  mass_calculated = sum(pl_bmassprov %like% "M-R"), radius_calculated = sum(pl_rade_reflink %like% "Calculated"))]
print(measured)
h <- p[, .(survey = survey[order(disc_year)][1], n = .N, teff = st_teff[1], mass = st_mass[1], rad = st_rad[1], met = st_met[1],
  dist = sy_dist[1], glon = glon[1], glat = glat[1], pm = sqrt(sy_pmra[1]^2 + sy_pmdec[1]^2),
  lp_min = log10(min(pl_orbper)), lp_max = log10(max(pl_orbper)), lr_max = log10(max(pl_rade)), lm_max = log10(max(pl_bmasse))), by = hostname]
h[, `:=`(lteff = log10(teff), lmass = log10(mass), lrad = log10(rad), vtan = log10(4.74e-3 * pm * dist),
  rgal = sqrt((8200 - dist * cospi(glat/180) * cospi(glon/180))^2 + (dist * cospi(glat/180) * sinpi(glon/180))^2), z = asinh(dist * sinpi(glat/180) / 50))]
sets <- list(`star + planets + Galaxy position` = c("lteff","lmass","lrad","met","vtan","rgal","z","n","lp_min","lp_max","lr_max","lm_max"),
  `star + planets` = c("lteff","lmass","lrad","met","vtan","n","lp_min","lp_max","lr_max","lm_max"),
  `star only` = c("lteff","lmass","lrad","met","vtan"), `planets only` = c("n","lp_min","lp_max","lr_max","lm_max"))
nmi <- function(a, b) compare(as.integer(factor(a)), as.integer(factor(b)), "nmi")
clust <- function(X, k = 20, res = 0.5) {
  X <- scale(X); X[X > 5] <- 5; X[X < -5] <- -5
  nn <- uwot::umap(X, n_neighbors = k, ret_nn = TRUE, n_threads = 1, n_sgd_threads = 1)
  id <- nn$nn[[1]]$idx; e <- cbind(rep(id[, 1], k - 1), as.vector(id[, -1]))
  A <- Matrix::sparseMatrix(i = c(row(id)), j = c(id), x = 1, dims = rep(nrow(X), 2)); S <- Matrix::tcrossprod(A)
  w <- S[e] / (2 * k - S[e]); g <- simplify(graph_from_edgelist(e, FALSE) |> set_edge_attr("weight", value = w), edge.attr.comb = "max")
  g <- delete_edges(g, which(E(g)$weight < 1/15))
  list(cl = membership(cluster_leiden(g, "modularity", resolution = res, n_iterations = 5)), xy = nn$embedding, id = id)
}
rows <- list(); keep <- NULL
for (s in names(sets)) for (grp in c("all surveys", "Kepler only")) {
  d <- h[complete.cases(h[, sets[[s]], with = FALSE]) & (grp == "all surveys" | survey == "Kepler")]
  d <- d[is.finite(rowSums(d[, sets[[s]], with = FALSE]))]
  f <- clust(as.matrix(d[, sets[[s]], with = FALSE]))
  same <- mean(matrix(d$survey[f$id[, -1]], nrow(d)) == d$survey); chance <- sum(prop.table(table(d$survey))^2)
  rows[[length(rows) + 1]] <- data.table(features = s, sample = grp, hosts = nrow(d), clusters = uniqueN(f$cl),
    nmi_with_survey = if (grp == "Kepler only") NA else round(nmi(f$cl, d$survey), 3),
    neighbours_same_survey = round(same, 3), expected_by_chance = round(chance, 3))
  if (s == "star + planets + Galaxy position" && grp == "all surveys") keep <- cbind(d, cl = as.integer(f$cl), x = f$xy[, 1], y = f$xy[, 2])
}
res <- rbindlist(rows); fwrite(res, "results/003_pilot_hosts.tsv", sep = "\t"); print(res)
tab <- dcast(keep, cl ~ survey, fun.aggregate = length, value.var = "hostname"); fwrite(tab, "results/003_cluster_by_survey.tsv", sep = "\t"); print(tab)
fwrite(keep, "results/003_hosts_umap.tsv", sep = "\t")
cols <- c(Kepler = "#2a78d6", K2 = "#1baf7a", TESS = "#eda100", `Ground transit` = "#008300", `Radial velocity` = "#eb6834", Microlensing = "#4a3aa7", Imaging = "#e34948", Other = "#8a8a86")
g1 <- ggplot(keep[sample(.N)], aes(x, y, colour = survey)) + geom_point(size = .7) + scale_colour_manual(values = cols, name = NULL) + guides(colour = guide_legend(override.aes = list(size = 3))) +
  labs(title = "Known planet hosts clustered as single cells, no correction", subtitle = "Each dot is a star; colour is the survey that found its first planet", x = "UMAP 1", y = "UMAP 2") + theme_minimal(base_size = 12) + theme(panel.grid = element_blank(), axis.text = element_blank())
ggsave("plots/003_pilot_hosts.png", g1, width = 8, height = 5.6, dpi = 150, bg = "white")
