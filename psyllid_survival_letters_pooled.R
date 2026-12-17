## ============================================================================
## Survival letters — BOTH TRIALS COMBINED (pooled analysis)
##
## Trial is handled as a STRATUM in the log-rank test
##   survdiff(Surv(DAS, Censor) ~ Treatment + strata(trial))
## which adjusts for the trial-to-trial difference in baseline mortality without
## assuming the two trials share a common baseline hazard. This is the standard
## way to pool survival data from separate trials.
##
## Steps
##   1. Justify pooling: test the Treatment x Trial interaction (Cox model).
##   2. Primary test: overall treatment effect, stratified by trial AND MAT.
##   3. Per-MAT: pooled descriptives (n = 18 per treatment), stratified log-rank
##      pairwise comparisons, Holm adjustment, compact letter display.
##   4. "a" marks the HIGHEST survival (fewest deaths), as agreed.
##
## Letters come from ALL SIX pairwise comparisons (Holm over 6); the vs-control
## table reports Holm over 3, matching survival_logrank_pairwise_holm. Both
## families are written out with a `family` column so they cannot be confused.
## ============================================================================

suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(survival); library(multcompView)
  library(writexl)
})

outdir <- "/mnt/TOSHIBA_EXT1/PhD/PascoManuscriptColab/psyllid_analysis"
xl <- "/mnt/TOSHIBA_EXT1/PhD/PascoManuscriptColab/Rainfast simulation project rev 8 Aug 2025.xlsx"
trt_levels <- c("Water Control", "Ampersand", "PFR", "Ampersand + PFR")
mat_levels <- c("BT", "0", "5", "10")
ALPHA <- 0.05

## --------------------------------------------------------------------------
## Read both trial sheets and pool them
## --------------------------------------------------------------------------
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
  rownames(out) <- NULL
  out
}

d <- rbind(read_surv_sheet("Psyllid survival analysis (1)", "Trial 1"),
           read_surv_sheet("Psyllid survival analysis (2)", "Trial 2"))

cat("POOLED DATASET\n")
## --------------------------------------------------------------------------
## 1. Is pooling justified?  Treatment x Trial interaction
## --------------------------------------------------------------------------
cat("=========== 1. POOLING CHECK: Treatment x Trial interaction ===========\n")
cat("BT excluded (it is the Baseline Treatment assessment, taken before any\n")
cat("product was sprayed or any simulated rain applied).\n\n")

sub_all <- d %>% filter(MAT != "BT") %>% mutate(MAT = droplevels(MAT))

fit_int <- coxph(Surv(DAS, Censor) ~ Treatment * trial + strata(MAT), data = sub_all)
cat("Overall Cox model: Surv(DAS, Censor) ~ Treatment * trial + strata(MAT)\n")
print(anova(fit_int))

cat("\nPer-MAT interaction tests (Surv ~ Treatment * trial within each MAT):\n")
int_tab <- data.frame()
for (m in levels(sub_all$MAT)) {
  s <- sub_all %>% filter(MAT == m)
  f <- tryCatch(coxph(Surv(DAS, Censor) ~ Treatment * trial, data = s), error = function(e) NULL)
  if (is.null(f)) { cat(sprintf("  MAT %-3s : model did not converge\n", m)); next }
  a <- anova(f)
  rn <- grep(":", rownames(a), value = TRUE)
  p <- if (length(rn)) a[rn[1], "Pr(>|Chi|)"] else NA_real_
  cat(sprintf("  MAT %-3s : events = %2d | Treatment x Trial P = %.3f\n", m, sum(s$Censor), p))
  int_tab <- rbind(int_tab, data.frame(MAT = m, events = sum(s$Censor),
                                       P_interaction = round(p, 4)))
}

## --------------------------------------------------------------------------
## 2. Primary pooled test: overall treatment effect, stratified by trial and MAT
## --------------------------------------------------------------------------
cat("\n=========== 2. OVERALL POOLED TREATMENT EFFECT ===========\n")
sd_overall <- survdiff(Surv(DAS, Censor) ~ Treatment + strata(trial, MAT), data = sub_all)
cat("Stratified log-rank (strata = trial x MAT), MAT 0/5/10 pooled:\n")
cat(sprintf("  chi-sq = %.3f, df = %d, P = %.4f\n", sd_overall$chisq,
            length(sd_overall$n) - 1,
            1 - pchisq(sd_overall$chisq, length(sd_overall$n) - 1)))
obs_v <- sd_overall$obs; exp_v <- sd_overall$exp
if (is.matrix(obs_v)) { obs_v <- rowSums(obs_v); exp_v <- rowSums(exp_v) }
oe <- data.frame(
  Treatment = gsub("Treatment=", "", names(sd_overall$n)),
  n = as.numeric(sd_overall$n),
  observed = as.numeric(obs_v),
  expected = round(as.numeric(exp_v), 1))
oe$pct_dead <- round(100 * oe$observed / oe$n, 1)
oe$O_minus_E <- round(oe$observed - oe$expected, 1)
print(oe, row.names = FALSE)

## pooled hazard ratios vs Water Control (strata = trial x MAT)
fit_pool <- coxph(Surv(DAS, Censor) ~ Treatment + strata(trial, MAT), data = sub_all)
co <- summary(fit_pool)$coefficients
ci <- summary(fit_pool)$conf.int
i <- grep("^Treatment", rownames(co))
cat("\nPooled Cox PH (strata = trial x MAT), hazard ratio vs Water Control\n")
cat("(HR > 1 = more psyllid deaths than control = greater efficacy):\n")
print(data.frame(contrast = gsub("Treatment", "", rownames(co)[i]),
                 HR = round(ci[i, "exp(coef)"], 2),
                 LCL = round(ci[i, "lower .95"], 2),
                 UCL = round(ci[i, "upper .95"], 2),
                 P = round(co[i, "Pr(>|z|)"], 4)),
      row.names = FALSE)

sd_bt <- survdiff(Surv(DAS, Censor) ~ Treatment + strata(trial),
                  data = d %>% filter(MAT == "BT"))
cat(sprintf("\nDesign check, BT (baseline) pooled: chi-sq = %.3f, df = %d, P = %.3f\n",
            sd_bt$chisq, length(sd_bt$n) - 1,
            1 - pchisq(sd_bt$chisq, length(sd_bt$n) - 1)))


## --------------------------------------------------------------------------
## 3. Per-MAT pooled analysis: descriptives, pairwise log-rank, letters
## --------------------------------------------------------------------------
## pairwise stratified log-rank p-values; trial is the stratum
pairwise_lr_matrix_strat <- function(sub, trts) {
  k <- length(trts)
  P <- matrix(1, k, k, dimnames = list(trts, trts))
  for (i in seq_len(k - 1)) for (j in (i + 1):k) {
    s2 <- sub[sub$Treatment %in% trts[c(i, j)], ]
    s2$Treatment <- droplevels(s2$Treatment)
    p <- if (sum(s2$Censor) == 0) 1 else {
      sd <- tryCatch(survdiff(Surv(DAS, Censor) ~ Treatment + strata(trial), data = s2),
                     error = function(e) NULL)
      if (is.null(sd)) 1 else 1 - pchisq(sd$chisq, length(sd$n) - 1)
    }
    P[i, j] <- P[j, i] <- p
  }
  P
}

letter_tab <- data.frame()
pairwise_all <- data.frame()
vs_ctrl <- data.frame()

for (m in levels(d$MAT)) {
  sub <- d %>% filter(MAT == m)

  ## rows ordered by INCREASING % dead so "a" = highest survival
  ord <- sub %>% group_by(Treatment) %>%
    summarise(pct = mean(Censor), .groups = "drop") %>% arrange(pct)
  trts <- as.character(ord$Treatment)

  P <- pairwise_lr_matrix_strat(sub, trts)

  ## Holm over ALL 6 pairwise comparisons -> letters
  ut <- P[upper.tri(P)]
  Pa <- matrix(1, nrow(P), ncol(P), dimnames = dimnames(P))
  Pa[upper.tri(Pa)] <- p.adjust(ut, method = "holm")
  Pa[lower.tri(Pa)] <- t(Pa)[lower.tri(Pa)]
  cl <- multcompView::multcompLetters(Pa, threshold = ALPHA)

  ## pooled descriptives
  km <- survfit(Surv(DAS, Censor) ~ Treatment, data = sub)
  tb <- summary(km)$table
  desc <- data.frame(
    Treatment = gsub("Treatment=", "", rownames(tb)),
    n = tb[, "records"], events = tb[, "events"],
    pct_dead = round(100 * tb[, "events"] / tb[, "records"], 1),
    RMST = round(tb[, "rmean"], 2))
  desc$letter <- cl$Letters[as.character(desc$Treatment)]
  desc <- desc[match(trt_levels, desc$Treatment), ]
  desc$MAT <- m
  letter_tab <- rbind(letter_tab, desc)

  ## all-pairs record (Holm over 6)
  pw <- as.data.frame(as.table(P)); names(pw) <- c("trt1", "trt2", "P_raw")
  pw <- pw[pw$trt1 != pw$trt2, ]
  pw <- pw[!duplicated(t(apply(pw[, 1:2], 1, sort))), ]
  pw$P_Holm_allpairs <- round(p.adjust(pw$P_raw, method = "holm"), 4)
  pw$family <- "all-pairs (6)"; pw$MAT <- m
  pairwise_all <- rbind(pairwise_all, pw)

  ## vs-control table (Holm over 3), matching the per-trial file
  vc <- data.frame()
  for (tr in trt_levels[-1]) {
    s2 <- sub %>% filter(Treatment %in% c("Water Control", tr)) %>%
      mutate(Treatment = droplevels(Treatment))
    sd <- tryCatch(survdiff(Surv(DAS, Censor) ~ Treatment + strata(trial), data = s2),
                   error = function(e) NULL)
    vc <- rbind(vc, data.frame(
      contrast = paste(tr, "vs Water Control"),
      chisq = if (is.null(sd)) NA_real_ else round(sd$chisq, 3),
      P_raw = if (is.null(sd)) NA_real_ else 1 - pchisq(sd$chisq, length(sd$n) - 1)))
  }
  vc$P_Holm <- round(p.adjust(vc$P_raw, method = "holm"), 4)
  vc$family <- "vs-control (3)"; vc$MAT <- m
  vs_ctrl <- rbind(vs_ctrl, vc)
}

cat("  rows:", nrow(d), "| trials:", paste(levels(d$trial), collapse = ", "),
    "| MAT:", paste(levels(d$MAT), collapse = ", "), "\n")
print(table(d$trial, d$MAT))
cat("\n")


cat("\n=========== 3. POOLED LETTERS BY MAT ===========\n")
cat("Letters: stratified log-rank (strata = trial), Holm-adjusted over all 6 pairs.\n")
cat("'a' marks the highest survival (fewest deaths / longest RMST).\n")
cat("Treatments sharing a letter did not differ significantly.\n\n")
for (m in levels(d$MAT)) {
  s <- letter_tab %>% filter(MAT == m)
  cat(sprintf("--- MAT = %s ---\n", m))
  print(s[, c("Treatment", "n", "events", "pct_dead", "RMST", "letter")], row.names = FALSE)
  v <- vs_ctrl %>% filter(MAT == m)
  cat("   vs-control (Holm over 3):",
      paste(sprintf("%s raw=%.3f adj=%.3f", v$contrast, v$P_raw, v$P_Holm), collapse = " | "), "\n\n")
}

write.csv(letter_tab, file.path(outdir, "survival_letters_pooled.csv"), row.names = FALSE)
write.csv(vs_ctrl, file.path(outdir, "survival_logrank_pairwise_holm_pooled.csv"), row.names = FALSE)
write.csv(pairwise_all, file.path(outdir, "survival_pairwise_logrank_all_pooled.csv"), row.names = FALSE)
write.csv(int_tab, file.path(outdir, "survival_pooling_check_interaction.csv"), row.names = FALSE)
writexl::write_xlsx(list(survival_letters = letter_tab,
                         logrank_vs_control = vs_ctrl,
                         all_pairwise = pairwise_all,
                         pooling_check = int_tab),
                    file.path(outdir, "survival_letters_pooled.xlsx"))

cat("written: survival_letters_pooled.csv/.xlsx, survival_logrank_pairwise_holm_pooled.csv,\n")
cat("         survival_pairwise_logrank_all_pooled.csv, survival_pooling_check_interaction.csv\n")
