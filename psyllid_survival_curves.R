## ============================================================================
## Kaplan-Meier survival curves — psyllid bioassay
##
## Figure 1 (main):          survival_curves_pooled.png      4 panels = MAT
## Figure 2 (supplementary): survival_curves_by_trial.png    8 panels = trial x MAT
##
## Survival here is of the TEST INSECT (Asian citrus psyllid), so a LOWER curve
## means faster kill, i.e. GREATER treatment efficacy.
##
## Pooled panels use curves pooled across trials, with P from a stratified
## log-rank test (trial as stratum). Per-trial panels use the unstratified
## log-rank test within that trial.
## ============================================================================

suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(survival)
})

outdir <- "/mnt/TOSHIBA_EXT1/PhD/PascoManuscriptColab/psyllid_analysis"
xl <- "/mnt/TOSHIBA_EXT1/PhD/PascoManuscriptColab/Rainfast simulation project rev 8 Aug 2025.xlsx"
trt_levels <- c("Water Control", "Ampersand", "PFR", "Ampersand + PFR")
mat_levels <- c("BT", "0", "5", "10")

## colour-blind-safe palette (Okabe-Ito) plus distinct line types for greyscale
COL <- c("Water Control" = "#000000", "Ampersand" = "#E69F00",
         "PFR" = "#0072B2", "Ampersand + PFR" = "#009E73")
LTY <- c("Water Control" = 1, "Ampersand" = 2, "PFR" = 4, "Ampersand + PFR" = 3)

read_surv_sheet <- function(sheet, trial) {
  raw <- as.data.frame(read_excel(xl, sheet = sheet, col_names = FALSE))
  labs <- as.character(unlist(raw[1, ]))
  starts <- which(!is.na(labs) & trimws(labs) != "")
  num <- function(x) suppressWarnings(as.numeric(as.character(x)))
  out <- data.frame()
  for (s in starts) {
    if (s + 3 > ncol(raw)) next
    b <- raw[3:nrow(raw), s:(s + 3)]
    names(b) <- c("Treatment", "Rep", "DAS", "Censor")
    b$Treatment <- trimws(as.character(b$Treatment))
    b <- b[!is.na(b$Treatment) & b$Treatment != "", ]
    b$Rep <- num(b$Rep); b$DAS <- num(b$DAS); b$Censor <- num(b$Censor)
    b$MAT <- gsub(" MAT", "", trimws(labs[s])); b$trial <- trial
    out <- rbind(out, b)
  }
  out <- out[!is.na(out$DAS) & !is.na(out$Censor), ]
  out$Treatment <- factor(out$Treatment, levels = trt_levels)
  out$MAT <- factor(out$MAT, levels = mat_levels)
  out$trial <- factor(out$trial, levels = c("Trial 1", "Trial 2"))
  out
}

d <- rbind(read_surv_sheet("Psyllid survival analysis (1)", "Trial 1"),
           read_surv_sheet("Psyllid survival analysis (2)", "Trial 2"))

## log-rank test: returns chi-square, df and P.
## strat2 = TRUE additionally stratifies on MAT (matches the reported overall test)
lr_test <- function(sub, strat = TRUE, strat2 = FALSE) {
  if (length(unique(sub$Treatment)) < 2 || sum(sub$Censor) == 0)
    return(list(chisq = NA_real_, df = NA_integer_, p = NA_real_))
  sd <- if (strat2) {
    survdiff(Surv(DAS, Censor) ~ Treatment + strata(trial, MAT), data = sub)
  } else if (strat && length(unique(sub$trial)) > 1) {
    survdiff(Surv(DAS, Censor) ~ Treatment + strata(trial), data = sub)
  } else {
    survdiff(Surv(DAS, Censor) ~ Treatment, data = sub)
  }
  df <- length(sd$n) - 1
  list(chisq = sd$chisq, df = df, p = 1 - pchisq(sd$chisq, df))
}

## compact letters for a MAT, read from the pooled letters table so that the
## figure and the table can never disagree
letters_for <- function(m) {
  f <- file.path(outdir, "survival_letters_pooled.csv")
  if (!file.exists(f)) return(NULL)
  l <- read.csv(f)
  l <- l[l$MAT == m, ]
  if (!nrow(l)) return(NULL)
  setNames(as.character(l$letter), l$Treatment)
}

## one KM panel. `test` = list(chisq, df, p). `letters` = named vector or NULL.
km_panel <- function(sub, main, test = NULL, letters = NULL, ylab = NULL) {
  xmax <- if (is.null(letters)) 8 else 8.8   # extra space for letters
  plot(NA, xlim = c(0, xmax), ylim = c(0, 1), las = 1, bty = "l", xaxt = "n",
       xlab = "Days after spray", ylab = if (is.null(ylab)) "" else ylab,
       main = main, cex.main = 1.05)
  axis(1, at = seq(0, 8, 2))
  grid(col = "grey90", lty = 1)
  s8 <- c()
  for (tr in trt_levels) {
    s <- sub[sub$Treatment == tr, ]
    if (nrow(s) == 0) next
    km <- survfit(Surv(DAS, Censor) ~ 1, data = s)
    lines(km, col = COL[tr], lty = LTY[tr], lwd = 2, mark.time = TRUE,
          conf.int = FALSE)
    s8[tr] <- summary(km, times = 8, extend = TRUE)$surv
  }
  nd <- sapply(trt_levels, function(tr) sum(sub$Censor[sub$Treatment == tr]))
  lab <- paste0("deaths ", paste(nd, collapse = "/"), " of ",
                nrow(sub) / length(trt_levels), " each")
  mtext(lab, side = 3, line = 0.2, adj = 0, cex = 0.68)
  if (!is.null(test) && !is.na(test$p)) {
    mtext(sprintf("log-rank chi-sq = %.2f, df = %d, P = %.3f",
                  test$chisq, test$df, test$p),
          side = 1, line = 1.6, adj = 0, cex = 0.70)
  }
  if (!is.null(letters)) {
    for (tr in trt_levels) {
      if (is.na(letters[tr]) || is.na(s8[tr])) next
      text(8.3, s8[tr], letters[tr], col = COL[tr], font = 2, cex = 1.15, xpd = NA)
    }
  }
  invisible(nd)
}

km_legend <- function() {
  legend("bottomleft", legend = trt_levels, col = COL[trt_levels],
         lty = LTY[trt_levels], lwd = 2, bty = "n", cex = 0.82,
         inset = c(0.01, 0.02))
}


## --------------------------------------------------------------------------
## Draw each figure to PNG and PDF (a device opened but not drawn to writes
## nothing, so each figure is drawn twice via a small helper)
## --------------------------------------------------------------------------
save_fig <- function(base, w_png, h_png, w_pdf, h_pdf, draw) {
  png(paste0(base, ".png"), width = w_png, height = h_png, res = 300)
  draw(); dev.off()
  pdf(paste0(base, ".pdf"), width = w_pdf, height = h_pdf)
  draw(); dev.off()
  cat("written:", basename(base), ".png / .pdf\n")
}

## Figure 1 (main): trials pooled, one panel per MAT
fig_pooled <- function() {
  par(mfrow = c(2, 2), mar = c(4.2, 4.2, 3.4, 1.2), oma = c(0, 0, 2.4, 0),
      mgp = c(2.4, 0.7, 0))
  for (i in seq_along(mat_levels)) {
    m <- mat_levels[i]
    sub <- d[d$MAT == m, ]
    ## letters only where the omnibus test is significant (MAT 0)
    tst <- lr_test(sub, strat = TRUE)
    lt <- if (!is.na(tst$p) && tst$p < 0.05) letters_for(m) else NULL
    main <- if (m == "BT") {
      "(A) BT - baseline, before any product or rain"
    } else {
      sprintf("(%s) MSR = %s min", LETTERS[i], m)
    }
    km_panel(sub, main = main, test = tst, letters = lt,
             ylab = if (i %in% c(1, 3)) "Proportion of psyllids alive" else "")
    if (i == 1) km_legend()
  }
  mtext("Survival of Asian citrus psyllids on treated leaves, trials pooled (n = 18 per treatment)",
        side = 3, outer = TRUE, line = 1.6, cex = 0.95, font = 2)
  mtext("Lower curves = faster kill = greater treatment efficacy; letters (Tukey-type, Holm-adjusted) shown where P < 0.05",
        side = 3, outer = TRUE, line = 0.45, cex = 0.74, col = "grey30")
}
save_fig(file.path(outdir, "survival_curves_pooled"), 2400, 2000, 7.6, 6.6, fig_pooled)

## Figure 2 (supplementary): per trial x MAT
fig_by_trial <- function() {
  par(mfrow = c(2, 4), mar = c(3.8, 3.8, 3.2, 1.0), oma = c(0, 0, 2.2, 0),
      mgp = c(2.3, 0.7, 0))
  for (tt in c("Trial 1", "Trial 2")) {
    for (j in seq_along(mat_levels)) {
      m <- mat_levels[j]
      sub <- d[d$MAT == m & d$trial == tt, ]
      km_panel(sub, main = sprintf("%s | MSR = %s", tt, m),
               test = lr_test(sub, strat = FALSE),
               ylab = if (j == 1) "Proportion of psyllids alive" else "")
      if (tt == "Trial 1" && j == 1) km_legend()
    }
  }
  mtext("Survival of Asian citrus psyllids by trial and minutes of simulated rain (n = 9 per treatment)",
        side = 3, outer = TRUE, line = 0.6, cex = 0.95, font = 2)
}
save_fig(file.path(outdir, "survival_curves_by_trial"), 3600, 1800, 11.5, 5.8, fig_by_trial)

## Figure 3: pooled across MAT (single panel) for the overall treatment contrast
fig_overall <- function() {
  par(mar = c(4.2, 4.2, 3.4, 1.2), mgp = c(2.4, 0.7, 0))
  sub <- d[d$MAT != "BT", ]
  km_panel(sub, main = "MSR 0/5/10 pooled, both trials",
           test = lr_test(sub, strat2 = TRUE), ylab = "Proportion of psyllids alive")
  km_legend()
}
save_fig(file.path(outdir, "survival_curves_pooled_overall"), 1800, 1500, 6, 5, fig_overall)
