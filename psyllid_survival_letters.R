## ============================================================================
## Survival contrasts: (1) letters for the treatment means
##                    (2) BT treated as a baseline, not a rain duration
##
## LETTERS FOR SURVIVAL CONTRASTS — the options, and the choice made here
##
## A compact letter display (CLD) is just a summarised set of pairwise
## comparisons: two treatments share a letter when they are NOT significantly
## different. It can be built from any set of pairwise tests, so the question
## is which tests feed it.
##
##   (a) pairwise LOG-RANK tests  <- used here. Matches the primary analysis,
##       works in cells where the control has zero deaths, and uses the
##       multcompView package already cited for the count analysis.
##   (b) Cox PH hazard-ratio contrasts via emmeans() + cld(). Gives letters on
##       the HAZARD scale, which inverts the intuitive ordering (high hazard =
##       short survival) and fails outright where a group has zero events.
##   (c) binomial GLM on "dead by day 8" via emmeans() + cld(). Letters on a
##       proportion scale, directly interpretable, but also degenerates in
##       zero-event cells (odds ratio ~1e7, P ~ 1.0).
##
## Because (b) and (c) both break on this dataset, letters are built from (a).
## P-values are Holm-adjusted before thresholding, so the letters describe
## multiplicity-adjusted comparisons. Set ADJUST <- "none" to use raw
## pairwise P-values instead.
## ============================================================================

suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(survival); library(multcompView)
  library(writexl)
})

outdir <- "/mnt/TOSHIBA_EXT1/PhD/PascoManuscriptColab/psyllid_analysis"
xl <- "/mnt/TOSHIBA_EXT1/PhD/PascoManuscriptColab/Rainfast simulation project rev 8 Aug 2025.xlsx"
trt_levels <- c("Water Control", "Ampersand", "PFR", "Ampersand + PFR")
mat_levels <- c("BT", "0", "5", "10")
ADJUST <- "holm"     # "holm" or "none"
ALPHA  <- 0.05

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

## --------------------------------------------------------------------------
## Helper: full pairwise log-rank p-value matrix for one trial x MAT.
## Rows are ordered by INCREASING % dead (= best survival first), so that "a"
## marks the treatment with the HIGHEST survival. multcompLetters() assigns
## letters in matrix-row order, so sorting the rows is what makes the letters
## interpretable. Treatments tied on % dead share a letter whenever they are
## not significantly different, so the tie order does not matter.
## --------------------------------------------------------------------------
pairwise_lr_matrix <- function(sub) {
  ord <- sub %>% group_by(Treatment) %>%
    summarise(pct = mean(Censor), .groups = "drop") %>%
    arrange(pct)
  trts <- as.character(ord$Treatment)
  k <- length(trts)
  P <- matrix(1, k, k, dimnames = list(trts, trts))
  for (i in seq_len(k - 1)) for (j in (i + 1):k) {
    s2 <- sub %>% filter(Treatment %in% trts[c(i, j)]) %>%
      mutate(Treatment = droplevels(Treatment))
    p <- if (length(unique(s2$Censor)) < 2) NA_real_ else {
      sd <- survdiff(Surv(DAS, Censor) ~ Treatment, data = s2)
      1 - pchisq(sd$chisq, 1)
    }
    P[i, j] <- P[j, i] <- p
  }
  P
}

## --------------------------------------------------------------------------
## Build the letter table: % dead by day 8, RMST, and grouping letters
## --------------------------------------------------------------------------
letter_tab <- data.frame()
pairwise_all <- data.frame()

for (tt in levels(d$trial)) {
  for (m in levels(d$MAT)) {
    sub <- d %>% filter(trial == tt, MAT == m)
    P <- pairwise_lr_matrix(sub)

    ## adjust the upper triangle, then rebuild a symmetric matrix
    ut <- P[upper.tri(P)]
    if (ADJUST == "holm") ut <- p.adjust(ut, method = "holm")
    Pa <- matrix(1, nrow(P), ncol(P), dimnames = dimnames(P))
    Pa[upper.tri(Pa)] <- ut
    Pa[lower.tri(Pa)] <- t(Pa)[lower.tri(Pa)]

    ## letters
    cl <- multcompView::multcompLetters(Pa, threshold = ALPHA)

    ## descriptive statistics per treatment
    km <- survfit(Surv(DAS, Censor) ~ Treatment, data = sub)
    tb <- summary(km)$table
    desc <- data.frame(
      Treatment = gsub("Treatment=", "", rownames(tb)),
      n = tb[, "records"], events = tb[, "events"],
      pct_dead = round(100 * tb[, "events"] / tb[, "records"], 1),
      RMST = round(tb[, "rmean"], 2))

    ## letters ordered by the grouping factor; letters are alphabetical with
    ## "a" assigned to the group with the HIGHEST survival (fewest deaths)
    lg <- cl$Letters
    desc$letter <- lg[as.character(desc$Treatment)]
    ## present in a fixed order for the table
    desc <- desc[match(trt_levels, desc$Treatment), ]
    desc$trial <- tt; desc$MAT <- m
    letter_tab <- rbind(letter_tab, desc)

    ## keep the pairwise matrix for the record
    pw <- as.data.frame(as.table(P))
    names(pw) <- c("trt1", "trt2", "P_raw")
    pw <- pw[pw$trt1 != pw$trt2, ]
    pw <- pw[!duplicated(t(apply(pw[, 1:2], 1, sort))), ]
    pw$trial <- tt; pw$MAT <- m
    pairwise_all <- rbind(pairwise_all, pw)
  }
}

cat("\n=========== LETTERS FOR SURVIVAL CONTRASTS ===========\n")
cat("(letters built from pairwise log-rank tests,",
    if (ADJUST == "holm") "Holm-adjusted" else "unadjusted",
    ", alpha =", ALPHA, ")\n")
cat("Within a trial and MAT, treatments sharing a letter did not differ.\n")
cat("'a' marks the highest survival (fewest deaths / longest RMST).\n\n")
for (tt in levels(d$trial)) {
  for (m in levels(d$MAT)) {
    sub <- letter_tab %>% filter(trial == tt, MAT == m)
    cat(sprintf("--- %s | MAT = %s ---\n", tt, m))
    print(sub[, c("Treatment", "n", "events", "pct_dead", "RMST", "letter")],
          row.names = FALSE)
    ## show the underlying pairwise P-values so the letters are verifiable
    pm <- pairwise_all %>% filter(trial == tt, MAT == m)
    cat("  pairwise log-rank P (raw):",
        paste(sprintf("%s/%s=%.3f", pm$trt1, pm$trt2, pm$P_raw), collapse = "  "), "\n\n")
  }
}

write.csv(letter_tab, file.path(outdir, "survival_letters.csv"), row.names = FALSE)
write.csv(pairwise_all, file.path(outdir, "survival_pairwise_logrank_all.csv"), row.names = FALSE)
## keep the Excel copy in step with the CSV (same sheet name as before)
writexl::write_xlsx(list(survival_letters = letter_tab),
                    file.path(outdir, "survival_letters.xlsx"))
cat("written: survival_letters.csv, survival_letters.xlsx, survival_pairwise_logrank_all.csv\n")

## --------------------------------------------------------------------------
## BT (Baseline Treatment) as a BASELINE, not a rain duration.
## BT is the assessment taken before any product was sprayed or any simulated
## rain applied, so the four groups should not differ at that point.
##   (i)  validate the design: were the four groups equal before treatment?
##   (ii) re-test the treatment x MAT interaction using only 0/5/10
## --------------------------------------------------------------------------
cat("\n\n=========== BT AS A BASELINE CHECK ===========\n")
cat("BT is the Baseline Treatment assessment (before any product or rain).\n")
cat("If it really is pre-treatment, the four groups should not differ.\n\n")
for (tt in levels(d$trial)) {
  sub <- d %>% filter(trial == tt, MAT == "BT")
  sd <- survdiff(Surv(DAS, Censor) ~ Treatment, data = sub)
  p  <- 1 - pchisq(sd$chisq, length(sd$n) - 1)
  cat(sprintf("%s: deaths per group = %s | log-rank chi-sq = %.3f, df = %d, P = %.3f\n",
              tt, paste(sd$n - sd$obs + sd$exp * 0 + (sd$obs), collapse = "/"),
              sd$chisq, length(sd$n) - 1, p))
  cat(sprintf("   events by group: %s\n",
              paste(names(sd$n), "=", sd$obs, collapse = ", ")))
}

cat("\n\n=========== TREATMENT x MAT INTERACTION, EXCLUDING BT ===========\n")
for (tt in levels(d$trial)) {
  sub <- d %>% filter(trial == tt, MAT != "BT") %>% mutate(MAT = droplevels(MAT))
  fit <- suppressWarnings(coxph(Surv(DAS, Censor) ~ Treatment * MAT, data = sub))
  cat("\n---", tt, "| events =", sum(sub$Censor), "| MAT levels:",
      paste(levels(sub$MAT), collapse = ", "), "---\n")
  print(anova(fit))
}

