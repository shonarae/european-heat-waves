###############################################################################
# European heat summers 1807 and 1811
# Data: ModE-RA ensemble mean (temp2, geopotential height, SLP, totprec)
# Authors: Antonia Schibbe, Shona Rae, Federica Bruno
#
# Structure:
#   0. Packages, working directory, PARAMETERS
#   1. Functions (reading, seasonal means, indices, maps)
#   2. Read data + checks
#   3. MAIN ANALYSIS: summer JJA, spring MAM  -> figures 1, 2, 3
#   4. CHECK:         summer JA,  spring AM   -> same figures + comparison table
#   5. EXTRA: PCA of SLP, winter vs. summer   -> figures 4, 5, 6
###############################################################################


###############################################################################
# 0. PACKAGES, WORKING DIRECTORY, PARAMETERS
###############################################################################

library(ncdf4)
library(maps)

setwd("~/Universität Bern/HS2026/Climatology III")

### files
file.temp <- "european heatwaves/ModE-RA_ensmean_temp2_abs_1420-2009nc.sec"
file.z500 <- "european heatwaves/ModE-RA_ensmean_geopoth_50000_abs_1420-2009.nc"
file.slp  <- "european heatwaves/ModE-RA_ensmean_slp_abs_1420-2009nc.sec"
file.prec <- "european heatwaves/ModE-RA_ensmean_totprec_abs_1420-2009nc.sec"

### target years and periods
yrs     <- c(1807, 1811)
per.ref <- setdiff(1806:1835, yrs)   # reference period as in Stucki et al. (2026), without target years
per.reg <- setdiff(1781:1850, yrs)   # regression period (without target years)

### seasons
seasons <- list(JJA = 6:8, JA = 7:8, MAM = 3:5, AM = 4:5)

### spatial domains: lon.min, lon.max, lat.min, lat.max
box.map <- c(-30, 45, 30, 72)        # map domain (all figures)
box.eu  <- c(-10, 40, 35, 72)        # European index, land points only

### important settings
thr.z    <- 1.5                      # relevant in standard deviations
highpass <- FALSE 
hp.win   <- 31
z.step   <- 10                       # Z500 contour interval 
slp.step <- 1                        # SLP contour interval


###############################################################################
# 1. FUNCTIONS
###############################################################################

### ---- 1a. Read --------

first_date <- function(val, units) {
  org <- as.Date(substr(sub(".*since\\s*", "", units), 1, 10))
  if (is.na(org)) return(NA)
  if (grepl("^days",  units)) return(org + val)
  if (grepl("^hours", units)) return(org + val / 24)
  if (grepl("^months", units)) {
    m <- as.integer(format(org, "%Y")) * 12 + as.integer(format(org, "%m")) - 1 + floor(val)
    return(as.Date(sprintf("%04d-%02d-15", m %/% 12, m %% 12 + 1)))
  }
  NA
}

read_modera <- function(file) {
  f  <- nc_open(file)
  vn <- names(f$var)[which.max(sapply(f$var, function(v) v$ndims))]
  v  <- f$var[[vn]]
  dims <- v$dim[sapply(v$dim, function(d) d$len) > 1]       
  dn   <- sapply(dims, function(d) d$name)
  i.lon <- grep("lon",  dn, ignore.case = TRUE)
  i.lat <- grep("lat",  dn, ignore.case = TRUE)
  i.tim <- grep("time", dn, ignore.case = TRUE)
  lon <- dims[[i.lon]]$vals
  lat <- dims[[i.lat]]$vals
  tim <- dims[[i.tim]]$vals
  tun <- dims[[i.tim]]$units
  
  ### select map domain (both axes ascending)
  lon2 <- ifelse(lon > 180, lon - 360, lon)
  il <- which(lon2 >= box.map[1] & lon2 <= box.map[2]); il <- il[order(lon2[il])]
  jl <- which(lat  >= box.map[3] & lat  <= box.map[4]); jl <- jl[order(lat[jl])]
  
  x <- ncvar_get(f, vn)
  nc_close(f)
  x <- aperm(x, c(i.lon, i.lat, i.tim))[il, jl, , drop = FALSE]
  invisible(gc())
  
  ### time axis: first date -> start year/month; cut to complete years (Jan-Dec)
  d1 <- first_date(tim[1], tun)
  nt <- length(tim)
  if (is.na(d1)) {                                          # fallback if the unit cannot be read
    y1 <- if (nt / 12 == 590) 1420 else 1421; m1 <- 1
    warning("Time unit not readable (", tun, "). Assumption: start January ", y1)
  } else {
    y1 <- as.integer(format(d1, "%Y")); m1 <- as.integer(format(d1, "%m"))
  }
  skip <- (13 - m1) %% 12                                   # months until the first January
  if (skip > 0) y1 <- y1 + 1
  nyr  <- (nt - skip) %/% 12
  x    <- x[, , skip + seq_len(nyr * 12), drop = FALSE]
  years <- y1:(y1 + nyr - 1)
  
  cat(sprintf("%-55s variable '%s' [%s] | time: %s | first month: %s | years %d-%d (%d)\n",
              basename(file), vn, v$units, tun,
              ifelse(is.na(d1), "?", format(d1)), years[1], tail(years, 1), nyr))
  
  ### seasonal means
  nlo <- length(il); nla <- length(jl)
  dim(x) <- c(nlo * nla, 12, nyr)
  sea <- lapply(seasons, function(m) {
    s <- Reduce(`+`, lapply(m, function(k) x[, k, ])) / length(m)
    array(s, c(nlo, nla, nyr))
  })
  list(var = vn, units = v$units, lon = lon2[il], lat = lat[jl], years = years, sea = sea)
}

### ---- 1b. Anomalies and statistics ----

iy      <- function(y) match(y, years)
ref_mn  <- function(a) apply(a[, , iy(per.ref)], 1:2, mean)
ref_sd  <- function(a) apply(a[, , iy(per.ref)], 1:2, sd)
anom    <- function(a, y) a[, , iy(y)] - ref_mn(a)                     # anomaly
zscore  <- function(a, y) (a[, , iy(y)] - ref_mn(a)) / ref_sd(a)      # standardised anomaly
pct     <- function(a, y) { m <- ref_mn(a)                              # % of the reference mean
m[m < 0.2 * median(m)] <- NA                                          # mask very dry regions in mediterranean
100 * (a[, , iy(y)] - m) / m }

eu_index  <- function(a) apply(a, 3, function(m) sum(m * w.eu) / sum(w.eu))   # European land
z.eu_s    <- function(a, y) { ti <- eu_index(a)                      # z value of the European index
(ti[iy(y)] - mean(ti[iy(per.ref)])) / sd(ti[iy(per.ref)]) }
area_frac <- function(z2, thr) 100 * sum((z2 > thr) * w.eu, na.rm = TRUE) / sum(w.eu)
eu_pct    <- function(a, y) { m <- ref_mn(a)
100 * (sum(a[, , iy(y)] * w.eu) / sum(m * w.eu) - 1) }

# pattern correlation of two maps (weight sqrt(cos(lat)))
patcor <- function(a, b) {
  w  <- matrix(sqrt(cos(lat * pi / 180)), length(lon), length(lat), byrow = TRUE)
  ok <- !is.na(a) & !is.na(b)
  cov.wt(cbind(a[ok], b[ok]), wt = w[ok] / sum(w[ok]), cor = TRUE)$cor[1, 2]
}

# running mean
runmean <- function(v) as.numeric(stats::filter(v, rep(1 / hp.win, hp.win), sides = 2))
hp_ts   <- function(v) v - runmean(v)
hp_fld  <- function(a) aperm(apply(a, 1:2, hp_ts), c(2, 3, 1))

# regression of a field on a standardised index (slope per 1 SD)
reg_map <- function(index, field, per) {
  ii <- iy(per); n <- length(ii)
  xs <- as.numeric(scale(index[ii]))
  Y  <- t(matrix(field[, , ii], ncol = n))                 # years x grid points
  r  <- as.vector(cor(xs, Y))
  tt <- r * sqrt((n - 2) / (1 - r^2))
  sh <- dim(field)[1:2]
  list(slope = array(r * apply(Y, 2, sd), sh),
       r     = array(r, sh),
       p     = array(2 * pt(-abs(tt), n - 2), sh))
}

### ---- 1c. Design maps ----

col.rb <- c("#053061","#2166AC","#4393C3","#92C5DE","#D1E5F0",
            "#FDDBC7","#F4A582","#D6604D","#B2182B","#67001F")       
col.bg <- c("#543005","#8C510A","#BF812D","#DFC27D","#F6E8C3",
            "#C7EAE5","#80CDC1","#35978F","#01665E","#003C30")    

br.z    <- seq(-3,   3,  length.out = 11)    # z values (SD)
br.prec <- seq(-60, 60,  length.out = 11)    # precipitation (% of mean)

draw_panel <- function(field, breaks, cols, title, subtitle = NULL, note = NULL, overlay = NULL) {
  d <- pmax(pmin(field, max(breaks) - 1e-6), min(breaks) + 1e-6)
  image(lon, lat, d, breaks = breaks, col = cols,
        xlim = box.map[1:2], ylim = box.map[3:4],
        axes = FALSE, xlab = "", ylab = "")
  xt <- seq(-30, 45, 15); yt <- seq(30, 70, 10)
  axis(1, at = xt, labels = paste0(abs(xt), "\u00B0", ifelse(xt < 0, "W", ifelse(xt > 0, "E", ""))),
       tck = -0.015)
  axis(2, at = yt, labels = paste0(yt, "\u00B0N"), tck = -0.015, las = 1)
  abline(h = yt, v = xt, col = adjustcolor("grey20", 0.25), lty = 3)
  map("world", add = TRUE, col = "grey15", lwd = 1.3)
  map("world", add = TRUE, col = adjustcolor("grey15", 0.5), lwd = 0.5, interior = TRUE)
  if (!is.null(overlay)) overlay()
  box(lwd = 1)
  mtext(title, side = 3, line = if (is.null(subtitle)) 1 else 2.2, adj = 0, font = 2, cex = 1.3)
  if (!is.null(subtitle)) mtext(subtitle, side = 3, line = 0.8, adj = 0, cex = 0.9, col = "grey30")
  if (!is.null(note))     mtext(note, side = 1, line = 2.4, adj = 0, cex = 0.75, col = "grey30")
}

draw_colourbar <- function(breaks, cols, legtitle) {
  mids <- (head(breaks, -1) + tail(breaks, -1)) / 2
  image(x = c(0, 1), y = breaks, z = matrix(mids, nrow = 1),
        breaks = breaks, col = cols, axes = FALSE, xlab = "", ylab = "")
  lab <- breaks[seq(1, length(breaks), by = 2)]
  axis(4, at = lab, labels = round(lab, 2), las = 1, tck = -0.2, cex.axis = 0.9)
  box(lwd = 1.2)
  mtext(legtitle, side = 3, line = 0.6, font = 2, cex = 0.95)
}

# contours
contour_overlay <- function(fld, step) function() {
  lev <- seq(step, 50 * step, step)
  contour(lon, lat, fld, levels =  lev, add = TRUE, col = "black", lwd = 1.3, lty = 1, labcex = 0.7)
  contour(lon, lat, fld, levels = -lev, add = TRUE, col = "black", lwd = 1.3, lty = 2, labcex = 0.7)
}

# two panels with shared colour bar
fig_two <- function(file, fields, titles, subtitles, notes, breaks, cols, legtitle, overlays) {
  png(file, width = 3800, height = 1750, res = 250)
  layout(matrix(1:3, nrow = 1), widths = c(1, 1, 0.13))
  for (k in 1:2) {
    par(mar = c(4, 4.5, 4.5, 1.2), cex.axis = 0.9)
    draw_panel(fields[[k]], breaks, cols, titles[k], subtitles[k], notes[k], overlays[[k]])
  }
  par(mar = c(4, 0.4, 4.5, 3.8))
  draw_colourbar(breaks, cols, legtitle)
  dev.off()
}


###############################################################################
# 2. READ DATA + CHECKS
###############################################################################

T5 <- read_modera(file.temp); invisible(gc())
Z5 <- read_modera(file.z500); invisible(gc())
SL <- read_modera(file.slp);  invisible(gc())
PR <- read_modera(file.prec); invisible(gc())

### check. same grid and same years
for (D in list(Z5, SL, PR)) {
  stopifnot(isTRUE(all.equal(D$lon, T5$lon)), isTRUE(all.equal(D$lat, T5$lat)),
            identical(D$years, T5$years))
}
lon <- T5$lon; lat <- T5$lat; years <- T5$years

### units
cnv <- function(D, f) { D$sea <- lapply(D$sea, f); D }
if (mean(T5$sea$JJA) > 200)   T5 <- cnv(T5, function(a) a - 273.15)   # K -> degC
if (mean(Z5$sea$JJA) > 20000) Z5 <- cnv(Z5, function(a) a / 9.80665)  # m2/s2 -> m
if (mean(SL$sea$MAM) > 2000)  SL <- cnv(SL, function(a) a / 100)      # Pa -> hPa
cat("Means JJA:  T =", round(mean(T5$sea$JJA), 1), "degC | Z500 =", round(mean(Z5$sea$JJA)),
    "m | SLP (MAM) =", round(mean(SL$sea$MAM), 1), "hPa\n")

grid <- expand.grid(lon = lon, lat = lat)
land <- matrix(!is.na(map.where("world", grid$lon, grid$lat)), length(lon), length(lat))
in.eu <- outer(lon >= box.eu[1] & lon <= box.eu[2], lat >= box.eu[3] & lat <= box.eu[4], "&")
w.eu  <- outer(rep(1, length(lon)), cos(lat * pi / 180)) * (land & in.eu)

### further checks
ti.jja <- eu_index(T5$sea$JJA)
z.eu   <- (ti.jja - mean(ti.jja[iy(per.ref)])) / sd(ti.jja[iy(per.ref)])
cat("\n--- CHECKS ---\n")
cat("Time axis: 1816 ('year without a summer') should be clearly negative: z(1816) =",
    round(z.eu[iy(1816)], 2), "\n")
ii <- iy(1750:2000)
rk <- rank(-ti.jja[ii])
cat("Rank among the summers 1750-2000 (1 = warmest; Berkeley Earth: 1807 in top 10):",
    "1807 =", rk[match(1807, 1750:2000)], "| 1811 =", rk[match(1811, 1750:2000)], "\n\n")


###############################################################################
# 3./4. ANALYSIS FUNCTION: creates figures 1-3 for one combination of summer/spring
###############################################################################

run_analysis <- function(su, sp) {
  T.su <- T5$sea[[su]]; Z.su <- Z5$sea[[su]]
  P.sp <- PR$sea[[sp]]; S.sp <- SL$sea[[sp]]
  
  out <- data.frame(year = yrs, summer = su, spring = sp)
  
  ### ---------- FIGURE 1: temperature + Z500 anomaly ----------
  zT  <- lapply(yrs, function(y) zscore(T.su, y))
  aZ  <- lapply(yrs, function(y) anom(Z.su, y))
  out$T_Europe_z  <- sapply(yrs, function(y) z.eu_s(T.su, y))
  out$area_gt     <- sapply(zT, area_frac, thr = thr.z)
  for (k in 1:2) cat(su, yrs[k], ": Z500 anomaly from", round(min(aZ[[k]]), 1), "to",
                     round(max(aZ[[k]]), 1), "m\n")
  
  fig_two(paste0("graphs/fig1_T_Z500_", su, ".png"), zT,
          titles    = paste0("Summer ", yrs, " (", su, "): temperature and Z500"),
          subtitles = sprintf("European land area with z > %.1f: %.0f %%", thr.z, out$area_gt),
          notes     = rep(sprintf("Colours: temperature anomaly (SD) | Contours: Z500 anomaly (m), solid = high, dashed = low | Ref. %d-%d",
                                  min(per.ref), max(per.ref)), 2),
          breaks = br.z, cols = col.rb, legtitle = "SD",
          overlays = lapply(aZ, contour_overlay, step = z.step))
  
  ### ---------- FIGURE 2: spring precipitation (%) + SLP anomaly ----------
  pP <- lapply(yrs, function(y) pct(P.sp, y))
  aS <- lapply(yrs, function(y) anom(S.sp, y))
  out$P_Europe_pct <- sapply(yrs, function(y) eu_pct(P.sp, y))
  
  fig_two(paste0("graphs/fig2_Prec_SLP_", sp, ".png"), pP,
          titles    = paste0("Spring ", yrs, " (", sp, "): precipitation and sea-level pressure"),
          subtitles = sprintf("Precipitation, European land area: %+.0f %%", out$P_Europe_pct),
          notes     = rep(sprintf("Colours: precipitation (%% of mean %d-%d) | Contours: SLP anomaly (hPa) | white: dry regions masked",
                                  min(per.ref), max(per.ref)), 2),
          breaks = br.prec, cols = col.bg, legtitle = "%",
          overlays = lapply(aS, contour_overlay, step = slp.step))
  
  ### ---------- FIGURE 3: regression of Z500 on the European temperature index ----------
  ti <- eu_index(T.su); Zr <- Z.su
  if (highpass) { ti <- hp_ts(ti); Zr <- hp_fld(Z.su) }
  res <- reg_map(ti, Zr, per.reg)
  out$pattern_cor_Z500 <- sapply(yrs, function(y) patcor(res$slope, anom(Z.su, y)))
  
  col.reg <- c("#313695","#4575B4","#74ADD1","#ABD9E9","#E0F3F8",     # 5 x blue (negative)
               "#FFFFBF","#FDAE61","#F46D43","#D73027","#A50026")     # 5 x yellow-red (positive)
  zmax <- ceiling(max(abs(res$slope)) / 5) * 5
  br.reg <- seq(-zmax, zmax, length.out = 11)
  pm  <- res$p
  sig <- which(pm < 0.05, arr.ind = TRUE)
  
  png(paste0("graphs/fig3_Regression_Z500_", su, ".png"), width = 2100, height = 1800, res = 250)
  layout(matrix(1:2, nrow = 1), widths = c(1, 0.15))
  par(mar = c(4, 4.5, 4.5, 1.2), cex.axis = 0.9)
  draw_panel(res$slope, br.reg, col.reg,
             title    = paste0("Typical hot summer: Z500 per 1 SD of temperature (", su, ")"),
             subtitle = sprintf("Pattern correlation with Z500 anomaly: 1807 r = %.2f | 1811 r = %.2f",
                                out$pattern_cor_Z500[1], out$pattern_cor_Z500[2]),
             note     = sprintf("Regression %d-%d%s | dots: p < 0.05 | dashed box: area of the temperature index (land only)",
                                min(per.reg), max(per.reg),
                                ifelse(highpass, paste0(", ", hp.win, "-yr high-pass"), "")),
             overlay  = function() {
               points(lon[sig[, 1]], lat[sig[, 2]], pch = 16, cex = 0.35, col = "grey10")
               rect(box.eu[1], box.eu[3], box.eu[2], box.eu[4], lty = 2, lwd = 1.5)
             })
  par(mar = c(4, 0.4, 4.5, 3.8))
  draw_colourbar(br.reg, col.reg, "m / SD")
  dev.off()
  
  out
}


###############################################################################
# 3. MAIN ANALYSIS: summer JJA, spring MAM
###############################################################################

res.main <- run_analysis("JJA", "MAM")
print(res.main, digits = 2)


###############################################################################
# 4. CHECK: better seasons? JA (hot phases 1807, Stucki et al. 2026), spring AM
###############################################################################

res.check <- run_analysis("JA", "AM")

cat("\n--- COMPARISON MAIN ANALYSIS vs. CHECK ---\n")
print(rbind(res.main, res.check), digits = 2)


###############################################################################
# 5.  PCA of SLP north of 20 N - winter (DJF) vs. summer (JJA)
#    Procedure similar to course script
#    standardise, weight by sqrt(cos(lat)), matrix years x grid points, prcomp()
###############################################################################

per.su <- 1781:1850
per.wi <- 1782:1851                  # winters

### read SLPfor NH (20-90 N) with the reading function from part 1
box.save <- box.map; sea.save <- seasons
box.map  <- c(-180, 180, 20, 90); seasons <- list(JJA = 6:8, DEC = 12, JF = 1:2)
NH <- read_modera(file.slp); invisible(gc())
box.map  <- box.save; seasons <- sea.save
lon.nh <- NH$lon; lat.nh <- NH$lat; ny <- length(NH$years)

slp.su <- NH$sea$JJA                                          # summer
slp.wi <- array(NA, dim(slp.su))                              # winter = Dec (previous year), Jan, Feb
slp.wi[, , -1] <- (NH$sea$DEC[, , -ny] + 2 * NH$sea$JF[, , -1]) / 3

### PCA as in the course script
do_pca <- function(fld, per) {
  ii <- match(per, NH$years)
  y.scaled   <- apply(fld[, , ii], c(1, 2), scale)            # standardise (years x lon x lat)
  y.scaled[is.na(y.scaled)] <- 0                              
  y.weighted <- apply(y.scaled, c(1, 2), "*", sqrt(cos(3.14159 * lat.nh / 180)))
  y.perm <- aperm(y.weighted, c(2, 3, 1))
  y.mat  <- matrix(y.perm, nrow = length(per), ncol = length(lon.nh) * length(lat.nh))
  pc <- prcomp(y.mat, retx = TRUE, scale. = FALSE)
  pc$explained <- pc$sdev^2 / sum(pc$sdev^2) * 100            # explained variance (%)
  pc$years <- per
  pc
}

pc.wi <- do_pca(slp.wi, per.wi)
pc.su <- do_pca(slp.su, per.su)

cat("\n--- PCA SLP > 20 N: explained variance (%) ---\n")
print(round(rbind(Winter = pc.wi$explained[1:5], Summer = pc.su$explained[1:5]), 1))
cat("Cumulative PC1-5: winter", round(sum(pc.wi$explained[1:5]), 1),
    "% | summer", round(sum(pc.su$explained[1:5]), 1), "%\n")

### ---------- FIGURE 4: EOF patterns (pc$rotation) 2 x 2 ----------
nh_panel <- function(z, title) {
  lev <- 1.001 * max(abs(z)) * (0:10 - 5) / 5                
  image(lon.nh, lat.nh, z, breaks = lev, col = col.rb,
        xlim = c(-180, 180), ylim = c(20, 90), axes = FALSE, xlab = "", ylab = "")
  xt <- seq(-180, 180, 60); yt <- seq(20, 80, 20)
  axis(1, at = xt, labels = paste0(abs(xt), "\u00B0", ifelse(xt < 0, "W", ifelse(xt > 0, "E", ""))),
       tck = -0.02)
  axis(2, at = yt, labels = paste0(yt, "\u00B0N"), tck = -0.02, las = 1)
  abline(h = yt, v = xt, col = adjustcolor("grey20", 0.25), lty = 3)
  map("world", add = TRUE, col = "grey15", lwd = 0.8)
  box(lwd = 1)
  mtext(title, side = 3, line = 0.6, adj = 0, font = 2, cex = 1.1)
}

png("graphs/fig4_EOF_SLP_Winter_Summer.png", width = 3800, height = 1900, res = 250)
par(mfrow = c(2, 2), mar = c(3, 4, 3, 1), cex.axis = 0.85)
for (P in list(list(pc.wi, "Winter (DJF)"), list(pc.su, "Summer (JJA)"))) {
  for (k in 1:2) {
    z <- matrix(P[[1]]$rotation[, k], nrow = length(lon.nh), ncol = length(lat.nh))
    nh_panel(z, sprintf("%s: EOF%d (%.0f %% variance)", P[[2]], k, P[[1]]$explained[k]))
  }
}
invisible(dev.off())

### ---------- FIGURE 5: PC time series (pc$x) 2 x 2, 1807 and 1811 marked ----------
png("graphs/fig5_PC_TimeSeries_Winter_Summer.png", width = 3800, height = 1900, res = 250)
par(mfrow = c(2, 2), mar = c(3, 4.5, 3, 1), cex.axis = 0.9, las = 1)
for (P in list(list(pc.wi, "Winter (DJF)"), list(pc.su, "Summer (JJA)"))) {
  for (k in 1:2) {
    ts.k <- P[[1]]$x[, k]
    plot(P[[1]]$years, ts.k, type = "l", col = "grey45", xlab = "", ylab = "PC", bty = "l")
    abline(h = 0, col = "grey60")
    j <- match(yrs, P[[1]]$years)
    points(yrs, ts.k[j], pch = 19, col = "#B2182B", cex = 1.2)
    text(yrs, ts.k[j], labels = yrs, pos = c(3, 1), cex = 0.8, col = "#B2182B")
    mtext(sprintf("%s: PC%d (%.0f %% variance)", P[[2]], k, P[[1]]$explained[k]),
          side = 3, line = 0.8, adj = 0, font = 2, cex = 1)
  }
}
invisible(dev.off())

### ---------- FIGURE 6: bar chart of explained variance PC1-5 ----------
M <- rbind(pc.wi$explained[1:5], pc.su$explained[1:5])
png("graphs/fig6_EOF_Variance_Winter_Summer.png", width = 1800, height = 1400, res = 250)
par(mar = c(4.2, 4.5, 3.5, 1), las = 1)
bp <- barplot(M, beside = TRUE, col = c("#2166AC", "#B2182B"), border = "white",
              names.arg = paste0("PC", 1:5), ylim = c(0, max(M) * 1.2),
              ylab = "Explained variance (%)", space = c(0.15, 0.8))
text(bp[, 1], M[, 1], sprintf("%.0f %%", M[, 1]), pos = 3, cex = 0.85)
legend("topright", fill = c("#2166AC", "#B2182B"), border = "white", bty = "n",
       legend = c("Winter (DJF)", "Summer (JJA)"))
mtext(sprintf("SLP north of 20\u00B0N: explained variance of the first 5 PCs (ModE-RA, %d-%d)",
              min(per.su), max(per.su)),
      side = 3, line = 1, adj = 0, font = 2, cex = 0.95)
invisible(dev.off())