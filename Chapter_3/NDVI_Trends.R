# =====================================================================
# Taiwan alpine vegetation | NDVI trends 2000-2025
#
# Sen's slope + Mann-Kendall on annual NDVImax / NDVImean stacks (GEE exports)
#
# Inputs : Taiwan_alpine_annual_NDVImax_stack.tif   (bands NDVImax_2000..2025)
#          Taiwan_alpine_annual_NDVImean_stack.tif  (bands NDVImean_2000..2025)
#          elevation.tif
# Outputs: pixel trend GeoTIFFs, summary tables, and figures A-D
#
# =====================================================================

# ---- 0. Packages ------------------------------------------------------
# install.packages(c("terra", "trend", "Kendall", "dplyr", "ggplot2",
#                    "scales", "patchwork"))
library(terra)
library(trend)      # sens.slope(), mk.test()
library(Kendall)    # MannKendall()
library(dplyr)
library(ggplot2)
library(scales)
library(patchwork)

# ---- 1. Settings ------------------------------------------------------
in_dir  <- "/Volumes/Mercer_PhD_2/PhD_Data/Chapter2/Revised_chpt3_alpine/031126"
out_dir <- in_dir                                   # change if needed
f_elev  <- "/Users/catherinemercer/Downloads/elevation.tif"

years      <- 2000:2025
veg_thresh <- 0.1      # NDVImax >= 0.1 = vegetated
min_years  <- 15       # min valid years for a pixel trend
alpha      <- 0.05

# Elevation-band analysis
bin_width      <- 50   # m
min_pix        <- 100  # min pixels for a bin to be analysed
min_bins       <- 12
early_p        <- 2000:2009
late_p         <- 2016:2025
min_yrs_period <- 6    # min valid years per period for a pixel to be kept
n_boot         <- 1000 # block-bootstrap resamples
block_len      <- 3    # bins per block (3 x 50 m = 150 m)

set.seed(123)

# ---- 2. Read data -----------------------------------------------------
ndvimax  <- rast(file.path(in_dir, "Taiwan_alpine_annual_NDVImax_stack.tif"))
ndvimean <- rast(file.path(in_dir, "Taiwan_alpine_annual_NDVImean_stack.tif"))
names(ndvimax)  <- years
names(ndvimean) <- years
stopifnot(nlyr(ndvimax) == length(years), nlyr(ndvimean) == length(years))

# Vegetated pixels only (NDVImax-based mask, applied to both stacks)
ndvimax_veg  <- ifel(ndvimax >= veg_thresh, ndvimax, NA)
ndvimean_veg <- mask(ndvimean, ndvimax_veg)

elev_rst <- rast(f_elev)

# ---- 3. Elevation range of the study area -----------------------------
elev_study <- resample(elev_rst, ndvimean_veg[[1]], method = "bilinear")
elev_study <- mask(elev_study, ndvimean_veg[[1]])

elev_min <- global(elev_study, "min", na.rm = TRUE)[1, 1]
elev_max <- global(elev_study, "max", na.rm = TRUE)[1, 1]
cat("Study-area minimum:", round(elev_min, 1), "m\n")
cat("Study-area maximum:", round(elev_max, 1), "m\n")

# ---- 4. Pixel-wise Sen's slope + Mann-Kendall -------------------------
trend_fun <- function(y) {
  ok <- !is.na(y)
  if (sum(ok) < min_years) return(rep(NA_real_, 4))
  
  x <- years[ok]
  y <- y[ok]
  if (length(unique(y)) < 3) return(rep(NA_real_, 4))
  
  # Sen's slope using actual calendar years
  slopes <- unlist(lapply(seq_along(y)[-length(y)], function(i) {
    (y[(i + 1):length(y)] - y[i]) / (x[(i + 1):length(x)] - x[i])
  }))
  sl <- median(slopes, na.rm = TRUE)
  
  mk <- Kendall::MannKendall(y)
  c(sl, as.numeric(mk$tau), as.numeric(mk$sl), sum(ok))
}

pixel_trend <- function(r, label) {
  out <- app(r, trend_fun, cores = 1)
  names(out) <- c("slope", "tau", "p", "nYears")
  
  out$sigGreening <- ifel(out$slope > 0 & out$p < alpha, 1, 0)
  out$sigBrowning <- ifel(out$slope < 0 & out$p < alpha, 1, 0)
  out$greening    <- ifel(out$slope > 0, 1, 0)
  
  writeRaster(out, file.path(out_dir, sprintf("Taiwan_%s_trend_R.tif", label)),
              overwrite = TRUE)
  out
}

trend_max  <- pixel_trend(ndvimax_veg,  "NDVImax")
trend_mean <- pixel_trend(ndvimean_veg, "NDVImean")
plot(trend_max)
plot(trend_mean)

# ---- 5. Proportion of pixels greening ---------------------------------
prop <- function(tr, label) {
  n <- global(!is.na(tr$slope), "sum", na.rm = TRUE)[1, 1]
  data.frame(
    variable          = label,
    n_pixels          = n,
    prop_greening     = global(tr$greening,    "sum", na.rm = TRUE)[1, 1] / n,
    prop_sig_greening = global(tr$sigGreening, "sum", na.rm = TRUE)[1, 1] / n,
    prop_sig_browning = global(tr$sigBrowning, "sum", na.rm = TRUE)[1, 1] / n
  )
}

props <- rbind(prop(trend_max, "NDVImax"), prop(trend_mean, "NDVImean"))
print(props)
write.csv(props, file.path(out_dir, "Taiwan_pixel_proportions_R.csv"), row.names = FALSE)

# ---- 6. Whole-area trends on area-mean series -------------------------
area_series <- data.frame(
  year         = years,
  meanNDVImax  = as.numeric(global(ndvimax_veg,  "mean", na.rm = TRUE)[, 1]),
  meanNDVImean = as.numeric(global(ndvimean_veg, "mean", na.rm = TRUE)[, 1]),
  vegFraction  = as.numeric(global(ifel(is.na(ndvimax), NA, ndvimax >= veg_thresh),
                                   "mean", na.rm = TRUE)[, 1])
)

area_trend <- function(v) {
  y  <- area_series[[v]]
  y  <- y[!is.na(y)]
  mk <- mk.test(y)
  data.frame(variable = v, n = length(y),
             sen_slope_per_yr = as.numeric(sens.slope(y)$estimates),
             mk_tau = as.numeric(mk$estimates["tau"]),
             mk_p   = mk$p.value)
}

area_res <- do.call(rbind, lapply(c("meanNDVImax", "meanNDVImean", "vegFraction"),
                                  area_trend))
print(area_res)
write.csv(area_series, file.path(out_dir, "Taiwan_area_mean_series_R.csv"), row.names = FALSE)
write.csv(area_res,    file.path(out_dir, "Taiwan_area_trends_R.csv"),      row.names = FALSE)

# =====================================================================
# FIGURE A: NDVImean over time (mean +/- 1 SD across pixels, Sen's slope)
# =====================================================================
scale_fac  <- 1            # use 1000 for NDVI x1000
col_line   <- "darkgreen"
col_ribbon <- "#a8d5a2"
panel_tag  <- NULL         # panel letters are added in the combined figure

vals  <- values(ndvimean_veg)                       # pixels x years
yr_df <- data.frame(
  year = years,
  mean = colMeans(vals, na.rm = TRUE) * scale_fac,
  sd   = apply(vals, 2, sd, na.rm = TRUE) * scale_fac
)
yr_df$lo <- yr_df$mean - yr_df$sd
yr_df$hi <- yr_df$mean + yr_df$sd

sen <- sens.slope(yr_df$mean)
mk  <- mk.test(yr_df$mean)
b   <- as.numeric(sen$estimates)                    # slope per year
a   <- median(yr_df$mean - b * yr_df$year)          # Sen's intercept
yr_df$trend <- a + b * yr_df$year

lab <- sprintf("Sen's slope = %.4f per yr\nMann-Kendall p = %.3f", b, mk$p.value)

fig_trend <- ggplot(yr_df, aes(x = year)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = col_ribbon, alpha = 0.6) +
  geom_line(aes(y = mean), colour = col_line, linewidth = 1) +
  geom_line(aes(y = trend), colour = "black", linetype = "dashed", linewidth = 0.7) +
  annotate("text", x = max(years), y = max(yr_df$hi), label = lab,
           hjust = 1, vjust = 1, size = 5) +
  scale_x_continuous(breaks = seq(min(years), max(years), by = 2),
                     expand = expansion(mult = c(0.02, 0.05))) +
  labs(x = "Year", y = "Mean greenness\n(NDVImean)", tag = panel_tag) +
  theme_classic(base_size = 20) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.tag = element_text(size = 28))

print(fig_trend)
ggsave(file.path(out_dir, "Fig_NDVImean_trend_over_time.png"),
       fig_trend, width = 7, height = 7, dpi = 300)
write.csv(yr_df, file.path(out_dir, "NDVImean_trend_plot_data.csv"), row.names = FALSE)

# =====================================================================
# FIGURE B: 100% stacked bar of NDVImean trend classes
# =====================================================================
s <- trend_mean$slope
p <- trend_mean$p
n <- global(!is.na(s), "sum")[1, 1]
cnt <- function(expr) global(expr, "sum", na.rm = TRUE)[1, 1] / n

sig_g    <- cnt(s > 0 & p <  alpha)
nonsig_g <- cnt(s > 0 & p >= alpha)
none     <- cnt(s == 0)
nonsig_b <- cnt(s < 0 & p >= alpha)
sig_b    <- cnt(s < 0 & p <  alpha)

tot_g <- sig_g + nonsig_g
tot_b <- sig_b + nonsig_b
cat("Pixels with slope = 0:", global(s == 0, "sum", na.rm = TRUE)[1, 1], "\n")
cat("Total greening:", tot_g, " Total browning:", tot_b, "\n")

class_levels <- c("Significant browning", "Non-significant browning",
                  "No change (slope = 0)",
                  "Non-significant greening", "Significant greening")  # top -> bottom

class_cols <- c("Significant browning"     = "#b2182b",
                "Non-significant browning" = "#f4a582",
                "No change (slope = 0)"    = "grey70",
                "Non-significant greening" = "#92c5de",
                "Significant greening"     = "#2166ac")

cls <- data.frame(
  variable = "NDVImean",
  class    = factor(class_levels, levels = class_levels),
  prop     = c(sig_b, nonsig_b, none, nonsig_g, sig_g)
)
cls <- cls[cls$prop > 0, ]     # drop empty classes from bar and legend

# Dashed brackets beside the bar (total browning at top, greening at bottom)
bar_w  <- 0.5
x_edge <- 1 + bar_w / 2
x_line <- x_edge + 0.08
x_tick <- x_edge + 0.03
x_text <- x_line + 0.06

br <- data.frame(
  label = c(sprintf("Total browning\n%s", percent(tot_b, accuracy = 0.1)),
            sprintf("Total greening\n%s", percent(tot_g, accuracy = 0.1))),
  ymin  = c(1 - tot_b, 0),
  ymax  = c(1, tot_g)
)
br <- br[c(tot_b, tot_g) > 0, ]
br$ymid <- (br$ymin + br$ymax) / 2

fig_stack <- ggplot(cls, aes(x = variable, y = prop)) +
  geom_col(aes(fill = class), position = position_stack(), width = bar_w) +
  geom_text(aes(label = ifelse(prop >= 0.02, percent(prop, accuracy = 0.1), ""),
                group = class),
            position = position_stack(vjust = 0.5), size = 5) +
  geom_segment(data = br, aes(x = x_line, xend = x_line, y = ymin, yend = ymax),
               linetype = "dashed", colour = "black", linewidth = 0.6, inherit.aes = FALSE) +
  geom_segment(data = br, aes(x = x_tick, xend = x_line, y = ymin, yend = ymin),
               colour = "black", linewidth = 0.6, inherit.aes = FALSE) +
  geom_segment(data = br, aes(x = x_tick, xend = x_line, y = ymax, yend = ymax),
               colour = "black", linewidth = 0.6, inherit.aes = FALSE) +
  geom_text(data = br, aes(x = x_text, y = ymid, label = label),
            hjust = 0, size = 5, inherit.aes = FALSE) +
  scale_fill_manual(values = class_cols, name = "Trend class", drop = TRUE) +
  scale_x_discrete(expand = expansion(add = c(0.5, 1.1))) +
  scale_y_continuous(labels = function(x) x * 100, breaks = seq(0, 1, 0.1),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Percent of pixels",
       title = "NDVImean trend classes\n(2000-2025)") +
  theme_classic(base_size = 16) +
  theme(legend.position = "right",
        legend.justification = c(0, 1),
        legend.title = element_text(face = "bold"),
        plot.title = element_text(face = "bold", size = 12, hjust = 0.5))

print(fig_stack)
ggsave(file.path(out_dir, "Fig_NDVImean_trend_classes_stacked.png"),
       fig_stack, width = 6.5, height = 8, dpi = 300)

# =====================================================================
# Elevation-band analysis
#   1. split the alpine zone into elevation bins
#   2. per bin: annual mean NDVI -> Sen's slope (+95% CI) and Mann-Kendall
#   3. early vs late decade change in mean NDVI
#   4. relate elevation to the bin trends (Theil-Sen, block-bootstrap 95% range)
# =====================================================================

# ---- 7. Elevation bins on the NDVI grid -------------------------------
elev_g <- project(elev_rst, ndvimean_veg[[1]], method = "bilinear")
bin_r  <- floor(elev_g / bin_width) * bin_width     # lower edge of each bin
names(bin_r) <- "bin"

n_pix <- zonal(ifel(!is.na(trend_mean$slope), 1, 0), bin_r, fun = "sum")
names(n_pix) <- c("bin", "n_trend_pix")

# ---- 8. Annual per-bin series -> Sen's slope, 95% CI, Mann-Kendall ----
z_ndvi <- zonal(ndvimean_veg, bin_r, fun = "mean", na.rm = TRUE)   # bin x year
mat    <- as.matrix(z_ndvi[, -1])

tr <- t(apply(mat, 1, trend_fun))                   # slope, tau, p, nYears

slope_ci <- function(y) {
  y <- y[!is.na(y)]
  if (length(y) < min_years || length(unique(y)) < 3) return(c(NA_real_, NA_real_))
  tryCatch(as.numeric(sens.slope(y)$conf.int),
           error = function(e) c(NA_real_, NA_real_))
}
ci <- t(apply(mat, 1, slope_ci))

bin_df <- data.frame(bin = z_ndvi[[1]],
                     ndvi_slope = tr[, 1], ndvi_p = tr[, 3],
                     slope_lo = ci[, 1], slope_hi = ci[, 2]) |>
  left_join(n_pix, by = "bin") |>
  filter(n_trend_pix >= min_pix, !is.na(ndvi_slope)) |>
  mutate(elev = bin + bin_width / 2,
         ndvi_sig = ndvi_p < alpha)

cat("Bins analysed:", nrow(bin_df), "\n")
if (nrow(bin_df) < min_bins) warning("Fewer than ", min_bins, " bins: reduce bin_width")

# ---- 9. Early vs late decade, pixel level -----------------------------
# Pixels kept only if valid in BOTH decades and vegetated in both
# (decade-mean NDVImax > veg_thresh), so change is not driven by
# bare <-> vegetated switches.
ie <- which(years %in% early_p)
il <- which(years %in% late_p)

valid <- (sum(!is.na(ndvimax[[ie]])) >= min_yrs_period) &
  (sum(!is.na(ndvimax[[il]])) >= min_yrs_period)
sus_e <- mean(ndvimax[[ie]], na.rm = TRUE) > veg_thresh
sus_l <- mean(ndvimax[[il]], na.rm = TRUE) > veg_thresh
nd_e  <- mean(ndvimean[[ie]], na.rm = TRUE)
nd_l  <- mean(ndvimean[[il]], na.rm = TRUE)

pix <- as.data.frame(c(bin_r, valid, sus_e, sus_l, nd_e, nd_l), na.rm = FALSE)
names(pix) <- c("bin", "valid", "sus_e", "sus_l", "nd_e", "nd_l")
pix <- pix[!is.na(pix$bin) & pix$valid %in% c(1, TRUE), ]
pix <- pix[pix$sus_e %in% c(1, TRUE) & pix$sus_l %in% c(1, TRUE) &
             !is.na(pix$nd_e) & !is.na(pix$nd_l), ]

ci_t <- function(d, i) tryCatch(t.test(d)$conf.int[i], error = function(e) NA_real_)
wil  <- function(a, b) tryCatch(wilcox.test(a, b, paired = TRUE, exact = FALSE)$p.value,
                                error = function(e) NA_real_)

change_bin <- pix |>
  group_by(bin) |>
  summarise(n_both = n(),
            early_ndvi = mean(nd_e), late_ndvi = mean(nd_l),
            ndvi_change = mean(nd_l - nd_e),
            change_lo = ci_t(nd_l - nd_e, 1), change_hi = ci_t(nd_l - nd_e, 2),
            wilcox_p = wil(nd_l, nd_e),
            .groups = "drop") |>
  filter(n_both >= min_pix) |>
  mutate(wilcox_p_adj = p.adjust(wilcox_p, "BH"))

bin_df <- left_join(bin_df, change_bin, by = "bin")
write.csv(bin_df, file.path(out_dir, "NDVImean_elevation_bin_table.csv"), row.names = FALSE)

# ---- 10. Does the rate change with elevation? (across bins) -----------
theil_sen <- function(x, y) {
  dx <- outer(x, x, "-")
  dy <- outer(y, y, "-")
  keep <- upper.tri(dx) & dx != 0
  median(dy[keep] / dx[keep])
}

block_boot <- function(x, y, L = block_len, B = n_boot) {
  n <- length(x)
  if (n <= L) return(c(NA, NA))
  nb <- ceiling(n / L)
  b <- replicate(B, {
    st  <- sample(seq_len(n - L + 1), nb, replace = TRUE)
    idx <- unlist(lapply(st, function(s) s:(s + L - 1)))[seq_len(n)]
    theil_sen(x[idx], y[idx])
  })
  quantile(b, c(0.025, 0.975))
}

elev_stats <- function(df, ycol, label) {
  d <- df[!is.na(df[[ycol]]), ]
  x <- d$elev
  y <- d[[ycol]]
  b <- theil_sen(x, y)
  ci <- block_boot(x, y)
  data.frame(metric = label, n_bins = nrow(d),
             slope_per_100m = b * 100,
             ci_low = ci[1] * 100, ci_high = ci[2] * 100,
             intercept = median(y - b * x))
}

stats <- elev_stats(bin_df, "ndvi_slope", "rate")
print(stats)
write.csv(stats, file.path(out_dir, "NDVImean_elevation_bin_stats.csv"), row.names = FALSE)

# ---- 11. FIGURE C: greening rate by elevation -------------------------
st <- stats[stats$metric == "rate", ]
d  <- bin_df[!is.na(bin_df$ndvi_slope), ]
d$sig_f <- factor(d$ndvi_sig, levels = c(TRUE, FALSE),
                  labels = c("Bin trend significant (p < 0.05)", "Not significant"))

trend_line <- data.frame(elev = range(d$elev))
trend_line$y <- st$intercept + st$slope_per_100m / 100 * trend_line$elev

pA <- ggplot(d, aes(elev, ndvi_slope)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_ribbon(aes(ymin = slope_lo, ymax = slope_hi), fill = "#a8d5a2", alpha = 0.6) +
  geom_line(colour = "darkgreen", linewidth = 1) +
  geom_point(aes(fill = sig_f), shape = 21, colour = "darkgreen", size = 3.2) +
  scale_fill_manual(values = c("darkgreen", "white"), guide = "none") +
  geom_line(data = trend_line, aes(elev, y), colour = "black",
            linetype = "dashed", linewidth = 0.8) +
  labs(x = "Elevation (m)", y = "Greening rate (NDVI per yr)",
       title = "Greening rate by elevation") +
  theme_classic(base_size = 15) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold"))

print(pA)
ggsave(file.path(out_dir, "Fig_A_NDVImean_greening_rate_by_elevation.png"),
       pA, width = 8, height = 6.5, dpi = 300)

# ---- 12. Significance check of NDVI trends by elevation band ----------
bin_check <- bin_df |>
  mutate(
    mk_significant   = !is.na(ndvi_p) & ndvi_p < alpha,
    ci_excludes_zero = !is.na(slope_lo) & !is.na(slope_hi) &
      (slope_lo > 0 | slope_hi < 0),
    positive_trend   = !is.na(ndvi_slope) & ndvi_slope > 0,
    significant_positive_greening = mk_significant & ci_excludes_zero & positive_trend,
    ndvi_p_adj          = p.adjust(ndvi_p, method = "BH"),
    mk_significant_adj  = !is.na(ndvi_p_adj) & ndvi_p_adj < alpha
  ) |>
  select(bin, elev, n_trend_pix, ndvi_slope, ndvi_p, ndvi_p_adj,
         slope_lo, slope_hi, mk_significant, mk_significant_adj,
         ci_excludes_zero, positive_trend, significant_positive_greening) |>
  arrange(elev)

options(na.print = "NA", digits = 8)

cat("\n--- ALL ELEVATION BAND RESULTS ---\n")
print(as.data.frame(bin_check), row.names = FALSE)

cat("\n--- NON-SIGNIFICANT MANN-KENDALL TRENDS ---\n")
print(bin_check[!bin_check$mk_significant, ], row.names = FALSE)

cat("\n--- SEN'S SLOPE CI INCLUDES ZERO ---\n")
print(bin_check[!bin_check$ci_excludes_zero, ], row.names = FALSE)

cat("\n--- SIGNIFICANT POSITIVE GREENING ---\n")
print(bin_check[bin_check$significant_positive_greening, ], row.names = FALSE)

cat("\n--- OVERALL SUMMARY ---\n")
cat("Total elevation bands:", nrow(bin_check), "\n")
cat("Positive NDVI trends:", sum(bin_check$positive_trend, na.rm = TRUE), "\n")
cat("Significant Mann-Kendall trends (p < 0.05):",
    sum(bin_check$mk_significant, na.rm = TRUE), "\n")
cat("Significant Mann-Kendall trends after BH correction:",
    sum(bin_check$mk_significant_adj, na.rm = TRUE), "\n")
cat("Sen's slope CIs excluding zero:",
    sum(bin_check$ci_excludes_zero, na.rm = TRUE), "\n")
cat("Significant positive greening (both tests):",
    sum(bin_check$significant_positive_greening, na.rm = TRUE), "\n")

write.csv(bin_check,
          file.path(out_dir, "NDVI_elevation_band_significance_check.csv"),
          row.names = FALSE)

# ---- 13. FIGURE D: overall early vs late difference in mean NDVI ------
# `pix` holds pixels valid and vegetated in BOTH decades
d_all <- pix$nd_l - pix$nd_e

# Significance test on annual means of the same pixels
keep_r <- ifel(valid & sus_e & sus_l, 1, NA)
ann    <- as.numeric(global(mask(ndvimean, keep_r), "mean", na.rm = TRUE)[, 1])
ann_e  <- ann[years %in% early_p]
ann_l  <- ann[years %in% late_p]

overall <- data.frame(
  n_pixels          = nrow(pix),
  early_mean        = mean(pix$nd_e),
  late_mean         = mean(pix$nd_l),
  diff              = mean(d_all),
  diff_ci_low       = ci_t(d_all, 1),
  diff_ci_high      = ci_t(d_all, 2),
  pct_change        = 100 * mean(d_all) / mean(pix$nd_e),
  prop_pixels_up    = mean(d_all > 0),
  paired_wilcox_p   = wil(pix$nd_l, pix$nd_e),
  annual_early_mean = mean(ann_e, na.rm = TRUE),
  annual_late_mean  = mean(ann_l, na.rm = TRUE),
  annual_diff       = mean(ann_l, na.rm = TRUE) - mean(ann_e, na.rm = TRUE),
  annual_wilcox_p   = tryCatch(wilcox.test(ann_l, ann_e)$p.value,
                               error = function(e) NA_real_),
  annual_welch_p    = tryCatch(t.test(ann_l, ann_e)$p.value,
                               error = function(e) NA_real_)
)

print(overall)
write.csv(overall, file.path(out_dir, "NDVImean_overall_early_late.csv"), row.names = FALSE)

# Random sample of pixels for plotting
n_plot <- min(50000, nrow(pix))
smp    <- pix[sample(nrow(pix), n_plot), ]

lev <- c(sprintf("Early\n%d-%d", min(early_p), max(early_p)),
         sprintf("Late\n%d-%d",  min(late_p),  max(late_p)))

plot_df <- data.frame(
  period = factor(rep(lev, each = n_plot), levels = lev),
  ndvi   = c(smp$nd_e, smp$nd_l)
)
means_df <- data.frame(
  period = factor(lev, levels = lev),
  m      = c(overall$early_mean, overall$late_mean)
)

pB <- ggplot(plot_df, aes(period, ndvi)) +
  geom_violin(aes(fill = period, colour = period), alpha = 0.6, width = 0.9) +
  geom_boxplot(width = 0.14, outlier.shape = NA, fill = "white", colour = "grey20") +
  geom_point(data = means_df, aes(period, m), shape = 23, size = 4,
             fill = "black", colour = "white", inherit.aes = FALSE) +
  scale_fill_manual(values = setNames(c("grey75", "#a8d5a2"), lev)) +
  scale_colour_manual(values = setNames(c("grey40", "darkgreen"), lev)) +
  labs(x = NULL, y = "Mean NDVI (per pixel)", title = "Overall change in mean NDVI") +
  theme_classic(base_size = 15) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold"))

print(pB)
ggsave(file.path(out_dir, "Fig_B_NDVImean_overall_early_vs_late.png"),
       pB, width = 6.5, height = 6.5, dpi = 300)

# =====================================================================
# Combined figure: panels A-D
# =====================================================================
common_theme <- theme(
  text         = element_text(size = 18),
  plot.title   = element_text(size = 19, face = "bold"),
  axis.title   = element_text(size = 17),
  axis.text    = element_text(size = 15),
  legend.title = element_text(size = 16),
  legend.text  = element_text(size = 15),
  strip.text   = element_text(size = 16, face = "bold"),
  plot.tag     = element_text(size = 22, face = "bold")
)

# Panel letters come from plot_annotation, so drop individual titles
fig_trend_c <- fig_trend + common_theme
fig_stack_c <- fig_stack + common_theme + labs(title = NULL)
pA_c        <- pA        + common_theme + labs(title = NULL)
pB_c        <- pB        + common_theme + labs(title = NULL)

fig_combined <- (fig_trend_c | fig_stack_c) / (pA_c | pB_c) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(plot.tag = element_text(size = 17, face = "bold"))
  )

print(fig_combined)

ggsave(file.path(out_dir, "Combined_NDVI_Figures_A-D.png"),
       fig_combined, width = 14, height = 11, units = "in", dpi = 600, bg = "white")
ggsave(file.path(out_dir, "Combined_NDVI_Figures_A-D.pdf"),
       fig_combined, width = 14, height = 11, units = "in", bg = "white")
