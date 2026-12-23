# Step 051, first part. The star table as text for the supplement. Out: planet_data/processed/paper_stars.tsv
suppressPackageStartupMessages(library(data.table)); setDTthreads(1); P <- "planet_data/processed/"
st <- readRDS(paste0(P, "star_table.rds")); tot <- attr(st, "planets_per_star"); st <- st[survey %in% c("Kepler", "K2")]; a <- readRDS(paste0(P, "022_assigned.rds")); st[a, cluster := i.cluster, on = .(survey, id)]
fwrite(st[order(-survey, id), .(survey, id, source_id, ra = round(ra, 6), dec = round(dec, 6), G = round(G, 3), teff = round(teff), logg = round(logg, 3), mh = round(mh, 3), cluster, p_small = signif(e_small / tot[["small"]], 3), p_giant = signif(e_giant_short / tot[["giant_short"]], 3), n_small, n_giant_short)], paste0(P, "paper_stars.tsv"), sep = "\t")
cat(nrow(st), "stars, without a cluster:", sum(is.na(st$cluster)), "\n")
