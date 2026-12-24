# Albuminuria and antibody response to SARS-CoV-2 mRNA vaccination in type 2 diabetes
# Secondary analysis of the CoVaxT1D study (NCT04905823), type 2 diabetes cohort.
#
# Usage: Rscript analysis_covax_albuminuria.R <database.xlsx> <flags.csv> <output_dir>
# The database and flags.csv hold individual participant data: they are NOT in this repository.
# See README.md for the data dictionary. The output holds aggregate results only.

invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "C.UTF-8")))
suppressPackageStartupMessages({library(readxl); library(dplyr); library(survival)
  library(mice); library(ggplot2); library(openxlsx); library(sandwich)})
args <- commandArgs(TRUE); stopifnot(length(args) == 3)
dir.create(args[3], showWarnings = FALSE, recursive = TRUE)
out <- function(f) file.path(args[3], f)
sink(out("results.txt"), split = TRUE); options(width = 170, digits = 5)
section <- function(...) cat("\n\n==== ", ..., " ====\n", sep = "")

# ---- 1. Read data and derive variables from raw values ----
raw <- suppressWarnings(suppressMessages(read_excel(args[1], "T2D", skip = 1, guess_max = 500)))
names(raw)[1] <- "id"
col <- function(p) { i <- grep(p, names(raw)); stopifnot(length(i) == 1); raw[[i]] }
flags <- read.csv(args[2], colClasses = "character")          # columns: id, flag
has <- function(f) raw$id %in% flags$id[flags$flag == f]

d <- data.frame(id = raw$id, sex = factor(col("^Sesso$"), c("M", "F")),
  vaccine = factor(col("^Vaccino$"), c("BNT162b2", "mRNA-1273")),
  birth = as.Date(col("^Data di nascita")), dose1 = as.Date(col("^Data 1a dose")),
  base_pos = col("^Ab basale") == 1, dose2_estimated = col("^Data 2a dose stimata"),
  T1 = col("^T1"), T2 = col("^T2 dopo"), age = col("^Et. \\(anni"), duration = col("^Durata diabete"),
  BMI = col("^BMI"), smoking = col("^Fumo"), hypertension = col("^Ipertensione"), heart = col("^Cardiopatia"),
  cerebro = col("^Cerebrovascolare"), pad = col("^Vasculopatia"), retinopathy = col("^Retinopatia"),
  neuropathy = col("^Neuropatia"), cancer = col("^Neoplasia"), insulin = col("^Insulina"), GLP1 = col("^GLP-1"),
  SGLT2i = col("^SGLT2i"), metformin = col("^Metformina"), ACEi = col("^ACEi"), ARB = col("^ARB"),
  crea = col("^Creatinina \\(mg/dL"), d_crea = as.Date(col("^Data creatinina")),
  ualb = col("^Albumina urinaria"), ucrea = col("^Creatinina urinaria"), acr_lab = col("^ACR riportato"),
  sg = suppressWarnings(as.numeric(col("^Peso specifico"))), d_urine = as.Date(col("^Data urine")),
  HbA1c = col("^HbA1c \\(mmol"), d_hba1c = as.Date(col("^Data HbA1c")),
  no_data = has("duplicate_no_data"), prior_covid = has("prior_covid"), immunosupp = has("immunosuppression"),
  categorical = has("categorical_measure"), borderline = has("borderline_concentration"), hba1c_out = has("hba1c_outlier"))

d <- d %>% mutate(
  age_crea = ifelse(is.na(d_crea), age, as.numeric(d_crea - birth) / 365.25),
  # CKD-EPI 2021 (creatinine, race-free)
  k = ifelse(sex == "F", .7, .9), a = ifelse(sex == "F", -.241, -.302),
  eGFR = 142 * pmin(crea / k, 1)^a * pmax(crea / k, 1)^-1.2 * .9938^age_crea * ifelse(sex == "F", 1.012, 1),
  ACR = ifelse(!is.na(acr_lab), acr_lab, ualb / ucrea * 100),                 # mg/g
  ualb_c = ifelse(is.na(sg), ualb, ualb * .020 / (sg - 1)),                   # corrected to specific gravity 1.020
  measure = case_when(is.na(ACR) & is.na(ualb_c) ~ NA_character_, is.na(ACR) ~ "concentration", categorical ~ "categorical", TRUE ~ "ACR"),
  cat3 = factor(case_when(
    measure == "concentration" ~ as.character(cut(ualb_c, c(-Inf, 20, 200, Inf), c("A1", "A2", "A3"), right = FALSE)),
    !is.na(ACR) ~ as.character(cut(ACR, c(-Inf, 30, 300, Inf), c("A1", "A2", "A3"), right = FALSE))), c("A1", "A2", "A3")),
  albuminuria = factor(ifelse(cat3 == "A1", "A1", "A2-A3"), c("A1", "A2-A3")),
  eGFR10 = eGFR / 10, eGFR_lt60 = as.integer(eGFR < 60), cat_num = as.integer(cat3) - 1,
  log2ACR = ifelse(measure == "ACR", log2(pmax(ACR, 1)), NA),
  RASi = as.integer(ACEi == 1 | ARB == 1), female = sex == "F", mrna1273 = vaccine == "mRNA-1273",
  HbA1c_pct = .0915 * HbA1c + 2.15, lT1 = log10(T1), lT2 = log10(T2))

# ---- 2. Flow ----
section("1. PARTICIPANT FLOW")
x1 <- d$base_pos; x2 <- !x1 & d$no_data; x3 <- !x1 & !x2 & is.na(d$T2); s1 <- !(x1 | x2 | x3)
x4 <- s1 & d$prior_covid; x5 <- s1 & d$immunosupp; s2 <- s1 & !x4 & !x5
x6 <- s2 & is.na(d$crea); x7 <- s2 & !x6 & is.na(d$cat3); keep <- s2 & !x6 & !x7
stopifnot(all(is.na(d$cat3[x6])))
flow <- data.frame(key = c("cohort", "x_baseline", "x_nodata", "x_noT2", "evaluable", "x_covid", "x_immuno", "eligible", "x_nocrea", "x_noalb", "analyzed", "kdigo"),
  step = c("Type 2 diabetes cohort", "Excluded: baseline anti-S >=0.8 U/mL", "Excluded: duplicate record without data", "Excluded: no titer after second dose", "Evaluable",
    "Excluded: documented SARS-CoV-2 infection before first dose", "Excluded: immunosuppressive therapy", "Eligible", "No creatinine (none had albuminuria)", "Creatinine but no albuminuria", "Analyzed", "Of whom: KDIGO-recognized measures"),
  n = c(nrow(d), sum(x1), sum(x2), sum(x3), sum(s1), sum(x4), sum(x5), sum(s2), sum(x6), sum(x7), sum(keep), sum(keep & d$measure != "concentration")))
print(flow[, -1], row.names = FALSE, right = FALSE)
A <- d[keep, ]; K <- A[A$measure != "concentration", ]
stopifnot(nrow(A) == 138, table(A$vaccine) == c(63, 75), table(A$albuminuria) == c(103, 35), nrow(K) == 105, table(K$albuminuria) == c(80, 25))
cat("\nAlbuminuria by vaccine:\n"); print(addmargins(table(A$cat3, A$vaccine))); cat("\nAlbuminuria by type of measure:\n"); print(table(A$measure, A$cat3))

section("2. TIMING OF BASELINE MEASURES (days from first dose)")
six <- function(x, s) { y <- as.POSIXlt(x); y$mon <- y$mon + s; as.Date(y) }
timing <- do.call(rbind, lapply(list(Creatinine = A$d_crea, Albuminuria = A$d_urine, HbA1c = A$d_hba1c), function(z) { g <- as.numeric(z - A$dose1)
  data.frame(n = sum(!is.na(g)), median = median(g, na.rm = TRUE), Q1 = quantile(g, .25, na.rm = TRUE), Q3 = quantile(g, .75, na.rm = TRUE), min = min(g, na.rm = TRUE), max = max(g, na.rm = TRUE),
    after_dose1 = sum(g > 0, na.rm = TRUE), outside_6mo = sum(z < six(A$dose1, -6) | z > six(A$dose1, 6), na.rm = TRUE)) }))
print(timing)
misc <- list(dose1_from = min(A$dose1), dose1_to = max(A$dose1), dose2_estimated = sum(A$dose2_estimated), T2_censored = sum(A$T2 >= 25000), T1_floor = sum(A$T1 <= .4),
  miss_BMI = sum(is.na(A$BMI)), miss_HbA1c = sum(is.na(A$HbA1c)), albA1_after = sum(A$d_urine > A$dose1 & A$albuminuria == "A1"), albA23_after = sum(A$d_urine > A$dose1 & A$albuminuria != "A1"))
print(sapply(misc, as.character))

# ---- 3. Descriptive tables ----
iqr <- function(x, dg) { x <- x[!is.na(x)]; if (!length(x)) return("-"); z <- formatC(quantile(x, c(.5, .25, .75)), format = "f", digits = dg); sprintf("%s [%s\u2013%s]", z[1], z[2], z[3]) }
pct <- function(x) { x <- x[!is.na(x)]; if (!length(x)) return("-"); sprintf("%d (%.0f)", sum(x), 100 * mean(x)) }
describe <- function(D, g, vars) do.call(rbind, lapply(names(vars), function(v) { gr <- D[[g]]; lv <- levels(gr); dg <- vars[[v]][[2]]; cont <- dg >= 0; y <- as.numeric(D[[v]])
  f <- if (cont) function(z) iqr(z, dg) else pct
  p <- if (any(tapply(y, gr, function(z) all(is.na(z))))) NA else if (cont) wilcox.test(y ~ gr, exact = FALSE)$p.value else fisher.test(table(y, gr))$p.value
  setNames(data.frame(vars[[v]][[1]], sum(!is.na(y)), f(y), f(y[gr == lv[1]]), f(y[gr == lv[2]]), ifelse(is.na(p), "", ifelse(p < .001, "<0.001", sprintf(ifelse(p < .01, "%.3f", "%.2f"), p)))), c("Characteristic", "N", "All", lv, "P")) }))
V <- list(age = list("Age, years", 0), female = list("Women", -1), mrna1273 = list("mRNA-1273 vaccine", -1), duration = list("Diabetes duration, years", 0), BMI = list("BMI, kg/m\u00b2", 1), HbA1c_pct = list("HbA1c, %", 1), HbA1c = list("HbA1c, mmol/mol", 0),
  eGFR = list("eGFR, mL/min/1.73 m\u00b2", 0), eGFR_lt60 = list("eGFR <60 mL/min/1.73 m\u00b2", -1), ACRq = list("ACR, mg/g (quantitative ACR only)", 1), smoking = list("Current smoking", -1), hypertension = list("Hypertension", -1), heart = list("Heart disease", -1),
  cerebro = list("Cerebrovascular disease", -1), pad = list("Peripheral vascular disease", -1), retinopathy = list("Retinopathy", -1), neuropathy = list("Neuropathy", -1), cancer = list("Cancer", -1), insulin = list("Insulin", -1), GLP1 = list("GLP-1 receptor agonist", -1),
  SGLT2i = list("SGLT2 inhibitor", -1), metformin = list("Metformin", -1), RASi = list("ACE inhibitor or ARB", -1), T1 = list("Anti-S after first dose, U/mL", 1), T2 = list("Anti-S after second dose, U/mL", 0))
A$ACRq <- ifelse(A$measure == "ACR", A$ACR, NA)
section("3. TABLE S1: characteristics by albuminuria (median [IQR] or n (%))"); tS1 <- describe(A, "albuminuria", V); print(tS1, row.names = FALSE, right = FALSE)
section("4. TABLE S2: analyzed vs eligible but not analyzed"); S <- d[s2, ]; S$group <- factor(ifelse(S$id %in% A$id, "Analyzed", "Not analyzed"))
tS2 <- describe(S, "group", V[c("age", "female", "mrna1273", "duration", "eGFR", "T2")]); print(tS2, row.names = FALSE, right = FALSE)

# ---- 4. Models: outcome log10 anti-S; difference (%) = (10^beta - 1) x 100 ----
M1 <- "vaccine + age + sex"; M2 <- paste(M1, "+ eGFR"); M3 <- paste(M2, "+ HbA1c + BMI + duration + insulin"); MM <- list(M1 = M1, M2 = M2, M3 = M3); RES <- NULL
add <- function(set, label, mod, n, b, lo, hi, p, type = "pct") { tr <- if (type == "OR") exp else function(x) (10^x - 1) * 100
  RES <<- rbind(RES, data.frame(set = set, analysis = label, model = mod, n = n, beta = b, beta_lo = lo, beta_hi = hi, scale = ifelse(type == "OR", "OR", "% difference"), est = tr(b), lo = tr(lo), hi = tr(hi), p = p, row.names = NULL)) }
ols <- function(set, label, expo, cov, dat, term, y = "lT2", mod = "M2") { f <- lm(as.formula(paste(y, "~", expo, "+", cov)), dat); ci <- confint(f)[term, ]; s <- summary(f)$coef[term, ]; add(set, label, mod, nobs(f), s[1], ci[1], ci[2], s[4]); invisible(f) }
al <- "albuminuriaA2-A3"
fit <- lapply(names(MM), function(m) ols("Primary", "A2-A3 vs A1", "albuminuria", MM[[m]], A, al, mod = m)); names(fit) <- names(MM)
section("5. PRIMARY ANALYSIS: full models"); for (m in names(fit)) { cat("\n--", m, "\n"); print(summary(fit[[m]])) }

for (m in names(MM)) ols("Secondary 1", "log2 ACR, per doubling", "log2ACR", MM[[m]], A, "log2ACR", mod = m)
for (m in names(MM)) ols("Secondary 2", "Trend across A1, A2, A3", "cat_num", MM[[m]], A, "cat_num", mod = m)
for (x in c("A2", "A3")) ols("Secondary 2", paste(x, "vs A1"), "cat3", M2, A, paste0("cat3", x))
for (z in list(c("eGFR10", "eGFR, per +10 mL/min/1.73 m\u00b2"), c("eGFR_lt60", "eGFR <60 vs \u226560"))) { ols("Secondary 3", z[2], z[1], M1, A, z[1], mod = "M1")
  ols("Secondary 3", z[2], z[1], paste(M1, "+ albuminuria"), A, z[1], mod = "M1 + albuminuria"); ols("Secondary 3", z[2], z[1], sub("eGFR \\+ ", "", M3), A, z[1], mod = "M3 without albuminuria") }
fi <- lm(lT2 ~ albuminuria * vaccine + age + sex + eGFR, A); it <- "albuminuriaA2-A3:vaccinemRNA-1273"
add("Secondary 4", "Albuminuria x vaccine interaction", "M2", nobs(fi), coef(fi)[it], confint(fi)[it, 1], confint(fi)[it, 2], summary(fi)$coef[it, 4])
for (v in levels(A$vaccine)) { B <- A; B$vaccine <- relevel(B$vaccine, v); g <- lm(formula(fi), B); add("Secondary 4", paste0("A2-A3 vs A1, ", v), "M2 + interaction", nobs(g), coef(g)[al], confint(g)[al, 1], confint(g)[al, 2], summary(g)$coef[al, 4]) }
for (m in names(MM)) ols("Secondary 5", "After first dose, A2-A3 vs A1", "albuminuria", MM[[m]], A, al, y = "lT1", mod = m)
A$low <- as.integer(A$T2 <= quantile(A$T2, .25))
for (m in names(MM)) { g <- glm(as.formula(paste("low ~ albuminuria +", MM[[m]])), binomial, A); s <- summary(g)$coef[al, ]; ci <- suppressMessages(confint(g, al)); add("Secondary 6", "Lowest quartile of titer, A2-A3 vs A1", m, nobs(g), s[1], ci[1], ci[2], s[4], "OR") }

for (m in names(MM)) ols("Sensitivity 1", "KDIGO-recognized measures only", "albuminuria", MM[[m]], K, al, mod = m)
for (m in names(MM)) { g <- survreg(as.formula(paste("Surv(lT2, T2 < 25000, type = 'right') ~ albuminuria +", MM[[m]])), A, dist = "gaussian"); s <- summary(g)$table[al, ]
  add("Sensitivity 2", "Tobit regression", m, length(g$linear.predictors), s[1], s[1] - 1.96 * s[2], s[1] + 1.96 * s[2], s[4]) }
ols("Sensitivity 3", "Excluding borderline concentrations", "albuminuria", M2, A[!A$borderline, ], al)
ols("Sensitivity 4", "Excluding HbA1c outlier", "albuminuria", M3, A[!A$hba1c_out, ], al, mod = "M3")   # identical to M3: BMI missing in this participant
impute <- function(D, set, label) { D <- D[, c("lT2", "lT1", "albuminuria", "vaccine", "age", "sex", "eGFR", "HbA1c", "BMI", "duration", "insulin")]
  i <- mice(D, m = 50, maxit = 20, seed = 20261223, printFlag = FALSE); s <- summary(pool(with(i, lm(as.formula(paste("lT2 ~ albuminuria +", M3))))), conf.int = TRUE); r <- s[s$term == al, ]
  add(set, label, "M3", nrow(D), r$estimate, r[["2.5 %"]], r[["97.5 %"]], r$p.value) }
impute(A, "Sensitivity 5", "Multiple imputation of BMI and HbA1c")
ols("Sensitivity 6", "Adding ACEi/ARB and SGLT2i", "albuminuria", paste(M2, "+ RASi + SGLT2i"), A, al)

# For estimates taken from a model in all participants, n = participants in the groups being compared
for (x in c("A2", "A3")) RES$n[RES$analysis == paste(x, "vs A1")] <- sum(A$cat3 %in% c("A1", x))
for (v in levels(A$vaccine)) RES$n[RES$analysis == paste0("A2-A3 vs A1, ", v)] <- sum(A$vaccine == v)

# ---- 5. Additional analyses, not in the plan ----
f <- fit$M2; se <- sqrt(vcovHC(f, "HC3")[al, al]); b <- coef(f)[al]; tq <- qt(.975, df.residual(f))
add("Additional", "Robust (HC3) standard errors", "M2", nobs(f), b, b - tq * se, b + tq * se, 2 * pt(-abs(b / se), df.residual(f)))
infl <- cooks.distance(f) > 4 / nrow(A); ols("Additional", "Excluding influential observations", "albuminuria", M2, A[!infl, ], al)
ols("Additional", "Concentration-only measures", "albuminuria", M2, A[A$measure == "concentration", ], al)
impute(A[!A$hba1c_out, ], "Additional", "Multiple imputation, excluding HbA1c outlier")
# First 90 participants = those in the interim analysis, reconstructed from the order of data entry (= order of study code)
A$batch <- factor(ifelse(rank(as.numeric(sub("\\D+", "", A$id))) <= 90, "first90", "later48"))
ols("Additional", "First 90 participants (interim analysis)", "albuminuria", M2, A[A$batch == "first90", ], al)
ols("Additional", "Subsequent 48 participants", "albuminuria", M2, A[A$batch == "later48", ], al)
g <- lm(as.formula(paste("lT2 ~ albuminuria * batch +", M2)), A); misc$p_batch <- summary(g)$coef["albuminuriaA2-A3:batchlater48", 4]
loo <- sapply(seq_len(nrow(A)), function(i) summary(lm(formula(f), A[-i, ]))$coef[al, 4]); misc$loo_pmin <- min(loo); misc$loo_pmax <- max(loo)
misc$batch90_alb <- sum(A$batch == "first90" & A$albuminuria != "A1"); misc$batch48_alb <- sum(A$batch == "later48" & A$albuminuria != "A1"); misc$q1 <- quantile(A$T2, .25)[[1]]
section("6. ALL RESULTS"); P <- RES; P[, 5:7] <- round(P[, 5:7], 3); P[, 9:11] <- round(P[, 9:11], ifelse(P$scale == "OR", 2, 1)); P$p <- sprintf("%.4f", P$p); print(P, row.names = FALSE, right = FALSE)
cat("\nInteraction albuminuria x batch: P =", misc$p_batch, "| leave-one-out P range:", misc$loo_pmin, "-", misc$loo_pmax, "| residuals, Shapiro-Wilk P =", shapiro.test(resid(f))$p.value, "| lowest-quartile threshold:", misc$q1, "U/mL\n")

# ---- 6. Figure 1 ----
pick <- function(set, an, mod, lab, gr) { r <- RES[RES$set == set & RES$analysis == an & RES$model == mod, ]; stopifnot(nrow(r) == 1); cbind(r, lab = lab, gr = gr) }
g1 <- "Main models"; g2 <- "Secondary"; g3 <- "Sensitivity"
F <- rbind(pick("Primary", "A2-A3 vs A1", "M1", "Model 1: vaccine, age, sex", g1), pick("Primary", "A2-A3 vs A1", "M2", "Model 2 (primary): + eGFR", g1), pick("Primary", "A2-A3 vs A1", "M3", "Model 3: + HbA1c, BMI, duration, insulin", g1),
  pick("Secondary 2", "A2 vs A1", "M2", "A2 vs. A1", g2), pick("Secondary 2", "A3 vs A1", "M2", "A3 vs. A1", g2), pick("Secondary 4", "A2-A3 vs A1, BNT162b2", "M2 + interaction", "BNT162b2", g2), pick("Secondary 4", "A2-A3 vs A1, mRNA-1273", "M2 + interaction", "mRNA-1273", g2), pick("Secondary 5", "After first dose, A2-A3 vs A1", "M2", "After first dose", g2),
  pick("Sensitivity 1", "KDIGO-recognized measures only", "M2", "KDIGO-recognized measures only", g3), pick("Sensitivity 2", "Tobit regression", "M2", "Tobit regression", g3), pick("Sensitivity 3", "Excluding borderline concentrations", "M2", "Excluding borderline concentrations", g3), pick("Sensitivity 5", "Multiple imputation of BMI and HbA1c", "M3", "Model 3, multiple imputation", g3), pick("Sensitivity 6", "Adding ACEi/ARB and SGLT2i", "M2", "+ ACEi/ARB and SGLT2i", g3))
F$gr <- factor(F$gr, c(g1, g2, g3)); F$lab <- factor(F$lab, rev(F$lab)); num <- function(x) sub("-", "\u2212", sprintf("%.0f", x)); F$txt <- sprintf("%s%% (%s to %s)", num(F$est), num(F$lo), num(F$hi)); F$prim <- F$set == "Primary" & F$model == "M2"
tk <- c(25, 50, 100, 200); xm <- max(F$beta_hi) + .06; hd <- data.frame(gr = factor(g1, levels(F$gr)), x = c(xm, xm + .86), l = c("Difference (95% CI)", "n"), h = c(0, 1))
p <- ggplot(F, aes(beta, lab)) + geom_vline(xintercept = 0, colour = "#8a8984", linewidth = .4) + geom_segment(aes(x = beta_lo, xend = beta_hi, yend = lab), colour = "#2a78d6", linewidth = .7) +
  geom_point(aes(shape = prim), size = 2.8, colour = "#2a78d6", fill = "#2a78d6") + scale_shape_manual(values = c(21, 23), guide = "none") +
  geom_text(aes(x = xm, label = txt), hjust = 0, size = 3, colour = "#0b0b0b") + geom_text(aes(x = xm + .86, label = n), hjust = 1, size = 3, colour = "#0b0b0b") + geom_text(data = hd, aes(x, 3.8, label = l, hjust = h), size = 3, inherit.aes = FALSE) +
  facet_grid(gr ~ ., scales = "free_y", space = "free_y", switch = "y") + scale_x_continuous(breaks = log10(tk / 100), labels = tk) + coord_cartesian(xlim = c(min(F$beta_lo), xm + .86), clip = "off") + labs(x = "Anti-spike titer as % of A1 (log scale)", y = NULL) + theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = "#e8e7e3", linewidth = .3), strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 0, size = 9), axis.text = element_text(colour = "#0b0b0b", size = 9), axis.title.x = element_text(hjust = 0, size = 9), plot.margin = margin(18, 10, 6, 6))
ggsave(out("figure1.png"), p, width = 7.5, height = 5, dpi = 300, bg = "white"); ggsave(out("figure1.pdf"), p, width = 7.5, height = 5, device = cairo_pdf); ggsave(out("figure1.tiff"), p, width = 7.5, height = 5, dpi = 300, bg = "white", compression = "lzw")
write.xlsx(list(flow = flow, timing = cbind(measure = rownames(timing), timing), table_S1 = tS1, table_S2 = tS2, results = RES, other = data.frame(key = names(misc), value = sapply(misc, as.character))), out("results.xlsx"))
section("7. SESSION"); print(sessionInfo()); sink()
