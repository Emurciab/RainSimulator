## ============================================================================
## Superimposing psyllid counts with weather (rainfall + temperature)
## FRCAS Field Trials 1 and 2: PFR-97 +/- Ampersand vs UTC
##
## PROBLEM: psyllid counts exist only at DAT 0, 7, 14, 21, while the weather
## sheet ("SAS weather analysis & chart") holds DAILY values for DAT 0..21.
## SOLUTION (two complementary views):
##   (1) Daily-resolution overlay -- psyllid treatment means (points +/- SE)
##       drawn over daily precipitation bars (secondary axis) and daily
##       temperature/humidity, so rain EVENTS are visible and the four
##       sampling days are marked.
##   (2) Interval-aggregated view -- daily weather is summed/averaged into the
##       three inter-sampling "exposure windows" (DAT 1-7, 8-14, 15-21).
##       Cumulative rainfall is the biologically meaningful rain dose for
##       wash-off (rainfastness), and the psyllid response is plotted as the
##       mean change within each window.
## ============================================================================

suppressPackageStartupMessages({
  library(readxl)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

outdir <- "/mnt/TOSHIBA_EXT1/PhD/PascoManuscriptColab/psyllid_analysis"

f1 <- "/mnt/TOSHIBA_EXT1/PhD/PascoManuscriptColab/FRCAS Field Trial 1 PFR-97 + Ampersand Dec 6 - Dec 28 2022 rev Avery 23 Jun 2026.xlsx"
f2 <- "/mnt/TOSHIBA_EXT1/PhD/PascoManuscriptColab/FRCAS Field Trial 2 PFR-97 + Ampersand July 12 - Aug 4 2023 rev Avery 23 Jun 2026.xlsx"

trt_levels <- c("UTC", "Ampersand", "PFR-97", "P+A")
trt_colors <- c("UTC" = "#E69F00", "Ampersand" = "#56B4E9",
                "PFR-97" = "#009E73", "P+A" = "red")
trt_shapes <- c("UTC" = 16, "Ampersand" = 17, "PFR-97" = 15, "P+A" = 18)

## --------------------------------------------------------------------------
## Psyllid counts (same importer as psyllid_raincloud_plots.R)
## --------------------------------------------------------------------------
read_trial <- function(path, sheet, trial_label) {
  raw <- read_excel(path, sheet = sheet, col_names = FALSE)
  raw <- as.data.frame(raw)

  hdr <- which(tolower(trimws(as.character(raw[[1]]))) == "trt")[1]
  starts <- which(tolower(trimws(as.character(raw[hdr, ]))) == "trt")
  dats <- c(0, 7, 14, 21)

  out <- data.frame()
  for (i in seq_along(starts)) {
    c0 <- starts[i]
    blk <- raw[(hdr + 1):(hdr + 64), c0:(c0 + 9)]
    names(blk) <- c("trt", "rep", "N", "E", "S", "W",
                    "flushE", "flushW", "tap_total", "flush_total")
    blk$DAT <- dats[i]
    out <- rbind(out, blk)
  }

  num <- function(x) suppressWarnings(as.numeric(as.character(x)))
  out$trt      <- trimws(as.character(out$trt))
  out$rep      <- num(out$rep)
  out$psyllids <- num(out$N) + num(out$E) + num(out$S) + num(out$W)
  out$flush    <- num(out$flushE) + num(out$flushW)
  out$trial    <- trial_label
  out$trt      <- factor(out$trt, levels = trt_levels)
  out$DATf     <- factor(out$DAT)
  out <- out[!is.na(out$trt) & !is.na(out$psyllids), ]
  rownames(out) <- NULL
  out
}

## --------------------------------------------------------------------------
## Daily weather: header on row 1, data rows 2..23 (DAT 0..21), row 24 = AVE
## Columns: DAT | trt | rep | (blank) | Temperature | RH | Wind | Precipitation
## --------------------------------------------------------------------------
read_weather <- function(path, sheet = "SAS weather analysis & chart",
                         trial_label) {
  raw <- as.data.frame(read_excel(path, sheet = sheet, col_names = FALSE))
  w <- raw[-1, c(1, 5, 6, 7, 8)]
  names(w) <- c("DAT", "temp", "rh", "wind", "precip")

  num <- function(x) suppressWarnings(as.numeric(as.character(x)))
  for (v in names(w)) w[[v]] <- num(w[[v]])
  w <- w[!is.na(w$DAT) & !is.na(w$precip), ]   # drops the "AVE" row
  w$trial <- trial_label
  rownames(w) <- NULL
  w
}

## --------------------------------------------------------------------------
## Aggregate daily weather into the three inter-sampling exposure windows
##   W1 = DAT 1-7 (rain falling after the spray day and before the 7 DAT count)
##   W2 = DAT 8-14
##   W3 = DAT 15-21
## --------------------------------------------------------------------------
aggregate_windows <- function(w) {
  w$window <- dplyr::case_when(
    w$DAT >= 1  & w$DAT <= 7  ~ "1-7",
    w$DAT >= 8  & w$DAT <= 14 ~ "8-14",
    w$DAT >= 15 & w$DAT <= 21 ~ "15-21",
    TRUE ~ NA_character_
  )
  w$window <- factor(w$window, levels = c("1-7", "8-14", "15-21"))

  w %>%
    dplyr::filter(!is.na(window)) %>%
    dplyr::group_by(window) %>%
    dplyr::summarise(
      cum_precip   = sum(precip),
      mean_temp    = mean(temp),
      mean_rh      = mean(rh),
      mean_wind    = mean(wind),
      n_days       = dplyr::n(),
      max_daily    = max(precip),
      rain_days    = sum(precip > 0),
      .groups = "drop"
    )
}

## Mean +/- SE of psyllid counts by treatment and DAT
summarise_counts <- function(d) {
  d %>%
    dplyr::group_by(trt, DAT) %>%
    dplyr::summarise(mean_p = mean(psyllids), se = sd(psyllids) / sqrt(dplyr::n()),
                     .groups = "drop")
}

## --------------------------------------------------------------------------
## Affine scaler for secondary-axis overlays.
## Maps values in [a1, a2] onto the plotting band [b1, b2] so that a variable
## measured on a different scale can share a panel; `inv` recovers the
## original units for the secondary axis labels.
## --------------------------------------------------------------------------
scaler <- function(a1, a2, b1, b2) {
  span <- if (a2 - a1 == 0) 1 else a2 - a1
  f   <- function(x) b1 + (x - a1) / span * (b2 - b1)
  inv <- function(y) a1 + (y - b1) / (b2 - b1) * span
  list(f = f, inv = inv)
}

## --------------------------------------------------------------------------
## FIGURE 1 -- daily-resolution overlay
##   top   : psyllid treatment means (+/- SE) over daily precipitation bars
##   bottom: daily temperature + relative humidity, sampling days marked
##
## show_lines = FALSE (default): points + error bars only, dodged horizontally
##   so the four treatments stay readable. Set TRUE for faint connecting
##   lines (alpha 0.25) if a trajectory impression is wanted.
## --------------------------------------------------------------------------
trt_offsets <- c("UTC" = -0.48, "Ampersand" = -0.16,
                 "PFR-97" = 0.16, "P+A" = 0.48)

weather_overlay <- function(pd, wd, title, show_lines = FALSE,
                            ylab_ps = "Psyllids per 4 tap samples") {

  ps <- summarise_counts(pd)
  ps$xd <- ps$DAT + trt_offsets[as.character(ps$trt)]

  ## rain bars occupy at most 55% of panel height, mapped affinely
  ymax <- max(ps$mean_p + ps$se) * 1.30
  kmax <- max(wd$precip)
  sc_p <- scaler(0, kmax, 0, ymax * 0.55)

  ## window boundaries used to annotate cumulative rain
  wind <- aggregate_windows(wd)
  lab_y <- ymax * 0.95
  win_lab <- data.frame(
    x = c(4, 11, 18),
    lab = paste0("Σ ", formatC(wind$cum_precip, format = "f", digits = 1), " mm")
  )

  pA <- ggplot() +
    ## daily rainfall on the secondary (right) axis
    geom_col(data = wd, aes(x = DAT, y = sc_p$f(precip)), width = 0.85,
             fill = "steelblue", alpha = 0.28) +
    geom_vline(xintercept = c(7, 14), linetype = "dotted", colour = "grey55") +
    geom_text(data = win_lab, aes(x = x, y = lab_y, label = lab),
              size = 3.2, colour = "grey25")

  if (isTRUE(show_lines)) {
    pA <- pA +
      geom_line(data = ps, aes(x = DAT, y = mean_p, colour = trt, group = trt),
                linewidth = 0.7, alpha = 0.25)
  }

  pA <- pA +
    geom_errorbar(data = ps, aes(x = xd, ymin = mean_p - se, ymax = mean_p + se,
                                 colour = trt), width = 0, linewidth = 0.7) +
    geom_point(data = ps, aes(x = xd, y = mean_p, colour = trt, shape = trt),
               size = 3.1) +
    scale_colour_manual(values = trt_colors, name = "Treatment") +
    scale_shape_manual(values = trt_shapes, name = "Treatment") +
    scale_x_continuous(name = NULL, breaks = c(0, 7, 14, 21),
                       limits = c(-0.9, 21.9)) +
    scale_y_continuous(
      name = ylab_ps,
      limits = c(0, ymax),
      sec.axis = sec_axis(~ sc_p$inv(.), name = "Daily precipitation (mm)")
    ) +
    labs(title = title) +
    theme_bw() +
    theme(plot.title = element_text(size = 14, hjust = 0.5, face = "bold"),
          axis.title = element_text(size = 12),
          axis.text = element_text(size = 11),
          legend.position = "top",
          legend.title = element_text(size = 11),
          legend.text = element_text(size = 10),
          panel.grid.minor = element_blank())

  ## bottom panel: temperature on the natural (primary) scale, relative
  ## humidity mapped onto the same plotting band with the affine scaler
  tmin <- min(wd$temp); tmax <- max(wd$temp)
  rmin <- min(wd$rh);   rmax <- max(wd$rh)
  tspan <- if (tmax - tmin == 0) 1 else tmax - tmin
  sc_rh <- scaler(rmin, rmax, tmin, tmax)

  pB <- ggplot(wd, aes(x = DAT)) +
    geom_vline(xintercept = c(0, 7, 14, 21), linetype = "dashed",
               colour = "grey45") +
    geom_line(aes(y = temp), colour = "#D55E00", linewidth = 0.8) +
    geom_point(aes(y = temp), colour = "#D55E00", size = 1.8) +
    geom_line(aes(y = sc_rh$f(rh)), colour = "#0072B2", linewidth = 0.6,
              linetype = "solid", alpha = 0.8) +
    scale_x_continuous(name = "Days after treatment (DAT)",
                       breaks = c(0, 7, 14, 21),
                       limits = c(-0.9, 21.9)) +
    scale_y_continuous(
      name = "Temperature (°C)",
      limits = c(tmin - 0.06 * tspan, tmax + 0.06 * tspan),
      sec.axis = sec_axis(~ sc_rh$inv(.), name = "Relative humidity (%)")
    ) +
    theme_bw() +
    theme(axis.title.y.left = element_text(colour = "#D55E00", size = 11),
          axis.title.y.right = element_text(colour = "#0072B2", size = 11),
          axis.title.x = element_text(size = 11),
          axis.text = element_text(size = 10),
          panel.grid.minor = element_blank())

  list(pA = pA, pB = pB)
}


## --------------------------------------------------------------------------
## FIGURE 2 -- interval-aggregated (exposure-window) view
##   top   : cumulative rainfall per window (bars) + mean temperature (line)
##   bottom: mean within-window change in psyllid counts per treatment
## --------------------------------------------------------------------------
window_change <- function(d) {
  w <- d %>%
    dplyr::select(trt, rep, DAT, psyllids) %>%
    tidyr::pivot_wider(names_from = DAT, values_from = psyllids,
                       names_prefix = "DAT_")
  w$`1-7`   <- w$DAT_7  - w$DAT_0
  w$`8-14`  <- w$DAT_14 - w$DAT_7
  w$`15-21` <- w$DAT_21 - w$DAT_14

  w %>%
    dplyr::select(trt, rep, `1-7`, `8-14`, `15-21`) %>%
    tidyr::pivot_longer(cols = c(`1-7`, `8-14`, `15-21`),
                        names_to = "window", values_to = "delta") %>%
    dplyr::mutate(window = factor(window, levels = c("1-7", "8-14", "15-21")))
}

window_plot <- function(pd, wd, title, show_lines = FALSE) {
  wind <- aggregate_windows(wd)
  ch <- window_change(pd)

  ch_s <- ch %>%
    dplyr::group_by(trt, window) %>%
    dplyr::summarise(mean_d = mean(delta), se_d = sd(delta) / sqrt(dplyr::n()),
                     .groups = "drop")

  ## temperature mapped into a band ABOVE the tallest precipitation bar
  tmin <- min(wind$mean_temp); tmax <- max(wind$mean_temp)
  cmax <- max(wind$cum_precip)
  ylim <- cmax * 1.75
  sc_t <- scaler(tmin, tmax, cmax * 1.24, ylim * 0.97)

  pA <- ggplot(wind, aes(x = window)) +
    geom_col(aes(y = cum_precip), width = 0.55, fill = "steelblue",
             alpha = 0.45) +
    geom_text(aes(y = cum_precip, label = paste0(formatC(cum_precip,
                                                         format = "f", digits = 1),
                                                 " mm")),
              vjust = -0.5, size = 3.2, colour = "grey20") +
    geom_line(aes(y = sc_t$f(mean_temp), group = 1), colour = "#D55E00",
              linewidth = 0.8) +
    geom_point(aes(y = sc_t$f(mean_temp)), colour = "#D55E00", size = 2.4) +
    scale_y_continuous(
      name = "Cumulative precipitation (mm)",
      limits = c(0, ylim),
      sec.axis = sec_axis(~ sc_t$inv(.), name = "Mean temperature (°C)")
    ) +
    scale_x_discrete(name = NULL, labels = paste0("DAT ", levels(wind$window))) +
    labs(title = title) +
    theme_bw() +
    theme(plot.title = element_text(size = 13, hjust = 0.5, face = "bold"),
          axis.title = element_text(size = 11),
          axis.title.y.right = element_text(colour = "#D55E00"),
          axis.text = element_text(size = 10),
          panel.grid.minor = element_blank())

  pB <- ggplot(ch_s, aes(x = window, y = mean_d, colour = trt,
                         shape = trt, group = trt)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50")

  if (isTRUE(show_lines)) {
    pB <- pB + geom_line(position = position_dodge(width = 0.55),
                         linewidth = 0.7, alpha = 0.25)
  }

  pB <- pB +
    geom_errorbar(aes(ymin = mean_d - se_d, ymax = mean_d + se_d),
                  width = 0, linewidth = 0.7,
                  position = position_dodge(width = 0.55)) +
    geom_point(size = 3.1, position = position_dodge(width = 0.55)) +
    scale_colour_manual(values = trt_colors, name = "Treatment") +
    scale_shape_manual(values = trt_shapes, name = "Treatment") +
    scale_x_discrete(name = "Exposure window (DAT)",
                     labels = paste0("DAT ", levels(ch_s$window))) +
    scale_y_continuous(name = "Mean change in psyllids\n(within window)") +
    theme_bw() +
    theme(axis.title = element_text(size = 11),
          axis.text = element_text(size = 10),
          legend.position = "top",
          legend.title = element_text(size = 10),
          legend.text = element_text(size = 9),
          panel.grid.minor = element_blank())

  list(pA = pA, pB = pB)
}

## --------------------------------------------------------------------------
## Assemble data
## --------------------------------------------------------------------------
d1 <- read_trial(f1, "Psyllid and flush counts", "Trial 1")
d2 <- read_trial(f2, "Psyllid and flush Counts", "Trial 2")

w1 <- read_weather(f1, trial_label = "Trial 1")
w2 <- read_weather(f2, trial_label = "Trial 2")

## --------------------------------------------------------------------------
## Console summary: daily rainfall totals and window aggregates
## --------------------------------------------------------------------------
for (nm in c("Trial 1", "Trial 2")) {
  wd <- if (nm == "Trial 1") w1 else w2
  cat("\n====================================================\n")
  cat(nm, "— weather summary\n")
  cat("====================================================\n")
  cat(sprintf("Days: %d (DAT %d-%d)\n", nrow(wd), min(wd$DAT), max(wd$DAT)))
  cat(sprintf("Total precipitation: %.1f mm over %d rain days\n",
              sum(wd$precip), sum(wd$precip > 0)))
  cat(sprintf("Mean temp: %.1f C (range %.1f-%.1f) | Mean RH: %.1f%%\n",
              mean(wd$temp), min(wd$temp), max(wd$temp), mean(wd$rh)))
  cat(sprintf("Heaviest single day: %.1f mm at DAT %d\n",
              max(wd$precip), wd$DAT[which.max(wd$precip)]))
  cat("\nExposure-window aggregates (daily weather -> sampling intervals):\n")
  print(as.data.frame(aggregate_windows(wd)))
}

## --------------------------------------------------------------------------
## Save interval summary table
## --------------------------------------------------------------------------
wind_all <- dplyr::bind_rows(
  aggregate_windows(w1) %>% dplyr::mutate(trial = "Trial 1"),
  aggregate_windows(w2) %>% dplyr::mutate(trial = "Trial 2")
) %>%
  dplyr::select(trial, window, cum_precip, mean_temp, mean_rh, mean_wind,
                rain_days, max_daily, n_days)

write.csv(wind_all, file.path(outdir, "weather_exposure_windows.csv"),
          row.names = FALSE)

## --------------------------------------------------------------------------
## Exploratory: does within-window rainfall relate to within-window change?
## (Spearman rho per treatment; 16 trees x 3 windows = 48 obs per treatment,
##  windows within a tree are not independent -> descriptive only)
## --------------------------------------------------------------------------
ch_all <- dplyr::bind_rows(
  window_change(d1) %>% dplyr::mutate(trial = "Trial 1"),
  window_change(d2) %>% dplyr::mutate(trial = "Trial 2")
) %>%
  dplyr::left_join(wind_all %>% dplyr::select(trial, window, cum_precip, mean_temp),
                   by = c("trial", "window"))

cat("\n\n====================================================\n")
cat("EXPLORATORY: Spearman rho, within-window cumulative rain vs change\n")
cat("====================================================\n")
for (nm in c("Trial 1", "Trial 2")) {
  cat("\n", nm, "\n", sep = "")
  sub <- ch_all %>% dplyr::filter(trial == nm)
  for (t in trt_levels) {
    s <- sub %>% dplyr::filter(trt == t)
    if (nrow(s) > 3 && length(unique(s$cum_precip)) > 1) {
      ct <- suppressWarnings(cor.test(s$cum_precip, s$delta,
                                      method = "spearman"))
      cat(sprintf("  %-10s rho = %6.3f  p = %.3f  (n = %d)\n",
                  t, ct$estimate, ct$p.value, nrow(s)))
    }
  }
}

## --------------------------------------------------------------------------
## Figures -- saved PER TRIAL so each panel gets full vertical space,
## plus a combined version for the supplementary material.
## show_lines = FALSE -> points + error bars only (cleaner);
## set TRUE for faint connecting lines (alpha 0.25).
## --------------------------------------------------------------------------
SHOW_LINES <- FALSE

## --- Figure 1: daily weather overlay ---
g1 <- weather_overlay(d1, w1, "Trial 1 (Dec 2022) — weather and psyllid counts",
                      show_lines = SHOW_LINES)
g2 <- weather_overlay(d2, w2, "Trial 2 (Jul-Aug 2023) — weather and psyllid counts",
                      show_lines = SHOW_LINES)

fig1_t1 <- patchwork::wrap_plots(g1$pA, g1$pB, ncol = 1, heights = c(2.2, 1)) +
  plot_annotation(tag_levels = "A")
ggsave(file.path(outdir, "psyllid_weather_overlay_Trial1.png"), fig1_t1,
       width = 9, height = 7.5, dpi = 300)

fig1_t2 <- patchwork::wrap_plots(g2$pA, g2$pB, ncol = 1, heights = c(2.2, 1)) +
  plot_annotation(tag_levels = "A")
ggsave(file.path(outdir, "psyllid_weather_overlay_Trial2.png"), fig1_t2,
       width = 9, height = 7.5, dpi = 300)

fig1_all <- patchwork::wrap_plots(g1$pA, g1$pB, g2$pA, g2$pB, ncol = 1,
                                  heights = c(2.1, 1, 2.1, 1)) +
  plot_annotation(tag_levels = "A")
ggsave(file.path(outdir, "psyllid_weather_overlay_combined.png"), fig1_all,
       width = 9, height = 13, dpi = 300)

## --- Figure 2: exposure-window aggregation ---
w1p <- window_plot(d1, w1, "Trial 1 (Dec 2022) — exposure windows",
                   show_lines = SHOW_LINES)
w2p <- window_plot(d2, w2, "Trial 2 (Jul-Aug 2023) — exposure windows",
                   show_lines = SHOW_LINES)

fig2_t1 <- patchwork::wrap_plots(w1p$pA, w1p$pB, ncol = 1, heights = c(1, 1.35)) +
  plot_annotation(tag_levels = "A")
ggsave(file.path(outdir, "psyllid_weather_windows_Trial1.png"), fig2_t1,
       width = 8, height = 7.5, dpi = 300)

fig2_t2 <- patchwork::wrap_plots(w2p$pA, w2p$pB, ncol = 1, heights = c(1, 1.35)) +
  plot_annotation(tag_levels = "A")
ggsave(file.path(outdir, "psyllid_weather_windows_Trial2.png"), fig2_t2,
       width = 8, height = 7.5, dpi = 300)

fig2_all <- patchwork::wrap_plots(w1p$pA, w1p$pB, w2p$pA, w2p$pB, ncol = 1,
                                  heights = c(1, 1.35, 1, 1.35)) +
  plot_annotation(tag_levels = "A")
ggsave(file.path(outdir, "psyllid_weather_windows_combined.png"), fig2_all,
       width = 8, height = 13, dpi = 300)

cat("\nOutputs written to:", outdir, "\n")
cat("- psyllid_weather_overlay_Trial1.png / _Trial2.png  (per-trial, tall)\n")
cat("- psyllid_weather_overlay_combined.png             (supplementary)\n")
cat("- psyllid_weather_windows_Trial1.png / _Trial2.png  (per-trial, tall)\n")
cat("- psyllid_weather_windows_combined.png             (supplementary)\n")
cat("- weather_exposure_windows.csv                     (interval weather)\n")



