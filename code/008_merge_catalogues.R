# Step 008. One table of planets and one of host stars, from the NASA Exoplanet Archive and the Extrasolar Planets
# Encyclopaedia, plus the public candidates of Gaia, TESS and Kepler. Systems are matched by position, then planets by
# period or name. Measured and calculated sizes and masses are kept apart.
# Out: data/008_planets.tsv.gz, data/008_stars.tsv.gz, results/008_merge_summary.tsv
suppressPackageStartupMessages(library(data.table)); setDTthreads(1); RAW <- "planet_data/raw/"
norm <- function(x) gsub("[^a-z0-9]", "", tolower(x))
near <- function(a, b, arcsec) {                                    # nearest b for each a, by sky cells
  a <- copy(a)[, ia := .I]; b <- copy(b)[, ib := .I]; cell <- arcsec / 3600 * 1.05
  key <- function(d) d[, `:=`(cy = floor(dec / cell), cx = floor(ra * cospi(round(dec, 1) / 180) / cell))]
  b <- key(b[is.finite(ra * dec)]); g <- CJ(dy = -1:1, dx = -1:1); a <- key(a[is.finite(ra * dec)])
  m <- rbindlist(lapply(1:9, function(k) b[a[, .(cy = cy + g$dy[k], cx = cx + g$dx[k], ia, ra1 = ra, de1 = dec)], on = .(cy, cx), nomatch = NULL, allow.cartesian = TRUE]))
  m[, sep := 3600 * sqrt((dec - de1)^2 + ((ra - ra1) * cospi(de1 / 180))^2)]; m[sep <= arcsec][order(sep)][!duplicated(ia), .(ia, ib, sep)] }
# --- NASA
n <- fread(paste0(RAW, "nasa_pscomppars/pscomppars.csv"), quote = "\"")
np <- n[, .(planet = pl_name, star = hostname, ra, dec, dist_pc = sy_dist, method = discoverymethod, facility = disc_facility, year = disc_year,
  period_d = pl_orbper, a_au = pl_orbsmax, ecc = pl_orbeccen, radius_e = pl_rade, mass_e = pl_bmasse, radius_measured = !is.na(pl_rade) & !pl_rade_reflink %like% "Calculated",
  mass_kind = fcase(pl_bmassprov == "Mass", "measured", pl_bmassprov %like% "sin", "lower limit", pl_bmassprov %like% "M-R", "calculated", default = NA_character_),
  controversial = pl_controv_flag == 1, teff = st_teff, st_mass, st_rad, feh = st_met, vmag = sy_vmag, gaia_dr3 = gsub("[^0-9]", "", sub(".*DR3", "", gaia_dr3_id)))]
# --- Encyclopaedia
e <- fread(paste0(RAW, "exoplanet_eu/exoplanet_eu.csv"))[planet_status == "Confirmed"]
ep <- e[, .(planet = name, star = fifelse(star_name == "" | is.na(star_name), sub(" [a-z]$", "", name), star_name), no_star = star_name == "" | is.na(star_name), alt = alternate_names, star_alt = star_alternate_names, ra, dec, dist_pc = star_distance, method = detection_type, facility = NA_character_, year = discovered,
  period_d = orbital_period, a_au = semi_major_axis, ecc = eccentricity, radius_e = radius * 11.209, mass_e = fcoalesce(as.numeric(mass), as.numeric(mass_sini)) * 317.83, radius_measured = !is.na(radius) & !radius_measurement_type %like% "Theoretical",
  mass_kind = fcase(!is.na(mass) & !mass_measurement_type %like% "Theoretical", "measured", !is.na(mass_sini), "lower limit", default = NA_character_), teff = star_teff, st_mass = star_mass, st_rad = star_radius, feh = star_metallicity, vmag = mag_v)]
hn <- unique(np, by = "star")[, .(star, ra, dec)]; he <- unique(ep, by = "star")[, .(star, ra, dec)]
m <- near(he, hn, 20); he[, nasa_star := NA_character_]; he[m$ia, nasa_star := hn$star[m$ib]]
byname <- match(norm(he$star), norm(hn$star)); use <- which(is.na(he$nasa_star) & !is.na(byname)); set(he, use, "nasa_star", hn$star[byname[use]])
ep[, nasa_star := he$nasa_star[match(star, he$star)]]
# same name apart from the component letter, within 2 arcmin (nearby stars move, so catalogue positions differ)
base <- function(x) norm(sub("( [AB]|L|'s( Star)?)$", "", sub("Proxima Centauri", "Proxima Cen", trimws(x)))); far <- near(he, hn, 120)
far <- far[base(he$star[ia]) == base(hn$star[ib])]; al <- setNames(hn$star[far$ib], he$star[far$ia]); ep[is.na(nasa_star) & star %in% names(al), nasa_star := al[star]]
# second chance through the alternative names of star and planet
altkey <- rbind(ep[is.na(nasa_star), .(nm = norm(unlist(strsplit(as.character(star_alt), ",")))), by = star], ep[is.na(nasa_star), .(nm = norm(sub(" [a-z]$", "", trimws(unlist(strsplit(as.character(alt), ",")))))), by = star])[nm != ""]
altkey[, hit := hn$star[match(nm, norm(hn$star))]]; altkey <- altkey[!is.na(hit)][!duplicated(star)]; cat("hosts recovered by alternative names:", nrow(altkey), "\n")
ep[star %in% altkey$star & is.na(nasa_star), nasa_star := altkey$hit[match(star, altkey$star)]]
ep[, matched := { s <- np[star == nasa_star[1]]; an <- norm(s$planet); vapply(seq_len(.N), function(i) { if (is.na(nasa_star[1])) return(FALSE)
  nm <- norm(c(planet[i], strsplit(as.character(alt[i]), ",")[[1]])); any(nm %in% an) || any(abs(log(s$period_d / period_d[i])) < .02, na.rm = TRUE) || (nrow(s) == 1 && .N == 1) }, NA) }, by = nasa_star]
extra <- ep[matched == FALSE]; extra[, group := fcase(mass_e > 13 * 317.83, "above 13 Jupiter masses", !is.na(nasa_star), "further planet of a NASA host", no_star, "free-floating object, no star", default = "host not in NASA")]
# --- one planet table; candidates keep their own status and are never called planets
planets <- rbind(np[, status := "confirmed"][, source := "NASA"], extra[(mass_e <= 13 * 317.83 | is.na(mass_e)) & group != "free-floating object, no star"][!is.na(nasa_star), star := nasa_star][, status := "confirmed, Encyclopaedia only"][, source := "Encyclopaedia"][, controversial := FALSE], fill = TRUE)
planets[, c("alt", "star_alt", "no_star", "nasa_star", "matched", "group") := NULL]
t <- fread(paste0(RAW, "nasa_toi/toi.csv")); t[, toi := as.character(toi)]
tc <- t[tfopwg_disp %in% c("PC", "APC"), .(planet = paste0("TOI-", toi), star = paste0("TIC ", tid), ra, dec, dist_pc = st_dist, method = "Transit", facility = "TESS", year = NA_integer_, period_d = fifelse(pl_orbper > 0, pl_orbper, NA_real_), radius_e = pl_rade,
  radius_measured = TRUE, teff = st_teff, st_rad, vmag = NA_real_, status = "candidate", source = fifelse(tfopwg_disp == "APC", "TESS, ambiguous", "TESS"))]
k <- fread(paste0(RAW, "nasa_koi/koi_cumulative.csv"))[koi_disposition == "CANDIDATE", .(planet = kepoi_name, star = paste0("KIC ", kepid), ra, dec, method = "Transit", facility = "Kepler", period_d = koi_period, radius_e = koi_prad, radius_measured = TRUE, teff = koi_steff, st_rad = koi_srad, status = "candidate", source = "Kepler")]
g <- fread("data/002_gaia_candidates.tsv.gz", colClasses = list(character = "source_id"))[!comments %like% "REJECT|SPUR|SB2" & known_system == "", .(planet = gaia_candidate_id, star = paste0("Gaia DR4 ", source_id), ra, dec, dist_pc, method = "Astrometry", facility = "Gaia", period_d = period,
  mass_e = m2_dark * 332946, mass_kind = "if the companion is dark", teff, st_mass = m1, feh = mh, status = "candidate", source = "Gaia", gaia_probability = pexo)]
allp <- rbind(planets, tc, k, g, fill = TRUE)
# a candidate whose star already has a confirmed planet is attached to that star
conf <- unique(allp[status != "candidate"], by = "star")[, .(star, ra, dec)]; cs <- unique(allp[status == "candidate"], by = "star")[, .(star, ra, dec)]
m <- near(cs, conf, 5); link <- setNames(conf$star[m$ib], cs$star[m$ia]); allp[status == "candidate" & star %in% names(link), star := link[star]]
# a candidate with the period of a confirmed planet of the same star (or half, or double) is that planet
cp <- allp[status != "candidate" & is.finite(period_d), .(star, pc = period_d)]; allp[, row := .I]
same <- allp[status == "candidate" & is.finite(period_d), .(star, period_d, row)][cp, on = "star", nomatch = NULL, allow.cartesian = TRUE][abs(log(period_d / pc)) < .01 | abs(log(2 * period_d / pc)) < .01 | abs(log(period_d / 2 / pc)) < .01, unique(row)]
cat("candidates removed because already confirmed:", length(same), "\n"); print(allp[same, .N, by = source]); if (length(same)) allp <- allp[!same]; allp[, row := NULL]
stars <- allp[, .(ra = ra[1], dec = dec[1], dist_pc = dist_pc[!is.na(dist_pc)][1], teff = teff[!is.na(teff)][1], confirmed = sum(status != "candidate"), candidates = sum(status == "candidate"), methods = paste(sort(unique(method)), collapse = "; "),
  first_year = suppressWarnings(min(as.numeric(year), na.rm = TRUE)), sources = paste(sort(unique(source)), collapse = "; ")), by = star][!is.finite(first_year), first_year := NA]
fwrite(allp, "data/008_planets.tsv.gz", sep = "\t"); fwrite(stars, "data/008_stars.tsv.gz", sep = "\t")
sm <- rbind(data.table(what = "NASA planets", n = nrow(np)), data.table(what = "NASA hosts", n = uniqueN(np$star)), data.table(what = "Encyclopaedia, confirmed", n = nrow(ep)), data.table(what = "  matched to a NASA planet", n = sum(ep$matched)),
  extra[, .(n = .N), by = .(what = paste0("  only in the Encyclopaedia: ", group))], allp[, .(n = .N), by = .(what = paste("final table:", status, "/", source))], data.table(what = "stars with a confirmed planet", n = stars[confirmed > 0, .N]),
  data.table(what = "stars with candidates only", n = stars[confirmed == 0, .N]), data.table(what = "stars without a distance", n = stars[is.na(dist_pc), .N]))
fwrite(sm, "results/008_merge_summary.tsv", sep = "\t"); print(as.data.frame(sm), right = FALSE)
cat("\nexamples only in the Encyclopaedia:\n"); print(extra[order(group)][, head(.SD, 6), by = group, .SDcols = c("planet", "star", "method", "year", "period_d", "mass_e")])
print(extra[, .N, by = .(group, method)][order(group, -N)][, head(.SD, 5), by = group])
