## dose_response.R ---------------------------------------------------------
## How much does the landscape move per percent of edges changed?
##
## Reads the output of analyze_perturbations.R (perturbation_network_level.csv)
## and the generator's manifest.csv, and for every perturbed network computes
##
##   edge change as a percentage of
##     (a) the original network's total edge count
##     (b) N^2, N = number of nodes (the full possible number of directed edges
##         including self-loops)
##     (c) the original network's BETWEEN-module edge count. Every edit lands in
##         an inter-module block, so this is the denominator that says how large
##         the edit is relative to the part of the network that is being edited.
##   both as a NET signed change (added - removed) and as the number of edits
##   (added + removed).
##
##   outcome change  = value - value of the original network, in absolute terms;
##                     also as a percentage of the original where that is
##                     meaningful (not for the signed state-based scores)
##
## and then
##   * per kind: mean +/- sd of the change, and the change per 1 % of edges
##     (kinds with a net change) and per 1 % of edits
##   * regressions over all 30 networks:
##        A  d_outcome ~ net % change               (one slope per 1 %)
##        B  d_outcome ~ % removed + % added        (a slope for each kind of edit)
##   * an ADDITIVITY check using the paired design: network r of "dmatch" has
##     the removals of "lower" r and the additions of "higher" r, so
##       dmatch_r - lower_r - higher_r + original
##     should be 0 if the two edit types act independently.
##
## DOSES. generate_networks.R now makes several edit sizes (K_LEVELS) with
## replicates at each, so within a kind there is a real dose-response. The script
## fits, per kind, outcome change against the PERCENT OF THE ORIGINAL EDGES
## EDITED (slope per 1 %, correlation, and a curvature test: does a quadratic
## term improve on a straight line?), and the paired additivity check is made at
## every dose. With a single dose per kind (the first 10-edit run, RUN_TAG = "")
## the same code runs but the slope is only a contrast between three levels and
## linearity cannot be judged; the figure captions say which case applies.
##
## Run from the repo root, after generate_networks.R and analyze_perturbations.R:
##   Rscript Perturbation/dose_response.R
## Outputs in Perturbation/analysis_<modules>_<RUN_TAG>/dose_response/ :
##   dose_response_by_kind.csv (kind x dose)  dose_response_models.csv
##   dose_response_kind_slopes.csv (slope, r, p and curvature p per kind)
##   dose_response_correlations.csv  dose_response_tests.csv  additivity.csv
##   dose_response.png (change against NET edge change, r and p per panel)
##   dose_response_vs_edits.png (change against the number of edits, per kind)
##   additivity.png (paired residual at every dose)
## -------------------------------------------------------------------------
suppressMessages({library(ggplot2)})

args <- commandArgs(trailingOnly = TRUE)
tag <- "AS_C_E_M_RS"
RUN_TAG <- "dose"        # must match generate_networks.R / analyze_perturbations.R; "" = plain folders
sfx    <- if (nzchar(RUN_TAG)) paste0("_", RUN_TAG) else ""
adir   <- if (length(args) >= 1) args[1] else file.path("Perturbation", paste0("analysis_", tag, sfx))
ddir   <- if (length(args) >= 2) args[2] else file.path("Perturbation", paste0("design_", tag, sfx))
tdir   <- if (length(args) >= 3) args[3] else file.path("Perturbation", paste0("topo_", tag, sfx))
outdir <- file.path(adir, "dose_response"); dir.create(outdir, FALSE, TRUE)

NET <- read.csv(file.path(adir, "perturbation_network_level.csv"), stringsAsFactors = FALSE)
man <- read.csv(file.path(ddir, "manifest.csv"), stringsAsFactors = FALSE)
orig_topo <- read.delim(file.path(tdir, "Pert_orig.topo"), sep = "", stringsAsFactors = FALSE)
N <- length(unique(c(orig_topo$Source, orig_topo$Target)))
D <- merge(NET[, setdiff(names(NET), c("n_removed", "n_added"))],
           man[, c("network", "n_removed", "n_added", "edges_total", "edges_between")], by = "network")
D <- D[order(match(D$network, man$network)), ]
o <- D[D$kind == "orig", ]
E0 <- o$edges_total; B0 <- o$edges_between; N2 <- N^2
cat(sprintf("original: %d nodes (N^2 = %d), %d edges, of which %d between modules\n", N, N2, E0, B0))

D$net_edges  <- D$n_added - D$n_removed
D$edit_edges <- D$n_added + D$n_removed
pct <- function(x, den) 100 * x / den
D$pct_net_E   <- pct(D$net_edges,  E0);  D$pct_edit_E  <- pct(D$edit_edges, E0)
D$pct_net_N2  <- pct(D$net_edges,  N2);  D$pct_edit_N2 <- pct(D$edit_edges, N2)
D$pct_net_B   <- pct(D$net_edges,  B0);  D$pct_edit_B  <- pct(D$edit_edges, B0)
D$pct_rem_E   <- pct(D$n_removed,  E0);  D$pct_add_E   <- pct(D$n_added,    E0)

cat("\nedit sizes by kind (percent):\n")
sz <- unique(D[D$kind != "orig", c("kind", "n_removed", "n_added", "pct_net_E", "pct_edit_E", "pct_net_N2", "pct_edit_N2", "pct_net_B", "pct_edit_B")])
print(transform(sz, pct_net_E = round(pct_net_E, 2), pct_edit_E = round(pct_edit_E, 2), pct_net_N2 = round(pct_net_N2, 3),
                pct_edit_N2 = round(pct_edit_N2, 3), pct_net_B = round(pct_net_B, 1), pct_edit_B = round(pct_edit_B, 1)), row.names = FALSE)
if (length(unique(D$edit_edges[D$kind != "orig"])) == 1)
  cat("\nNOTE: all perturbed networks have the same number of edits, so each kind has a single dose.\n",
      "      The slopes below are contrasts between three dose levels; linearity cannot be checked.\n", sep = "")

## ---- outcomes ----------------------------------------------------------------------------------
PHENO <- c(ps_net_infl_top30 = "P_s network, influence-weighted", ps_net_state_top30 = "P_s network, state-based",
           ps_mod_infl_top30 = "P_s module mean, influence-weighted", ps_mod_state_abs_top30 = "|P_s| module mean, state-based",
           PC1_var = "PC1 variance", NumPC_90 = "PCs to 90%", PCA_entropy_norm = "PCA entropy (norm)")
STRUCT <- c(T_network = "network team strength", T_inter_blocks_mean = "inter-module strength (team-resolved)",
            T_inter_mean = "inter-module strength (|block mean|)", T_intra_mean = "intra-module strength",
            density = "density", impurity = "impurity")
keep <- function(v) v[vapply(names(v), function(c) c %in% names(D) && any(is.finite(D[[c]])), logical(1))]
PHENO <- keep(PHENO); STRUCT <- keep(STRUCT)
ALL <- c(PHENO, STRUCT)
for (y in names(ALL)) D[[paste0("d_", y)]] <- D[[y]] - o[[y]]
for (y in names(ALL)) D[[paste0("p_", y)]] <- if (is.finite(o[[y]]) && abs(o[[y]]) > 1e-9 && !grepl("state", y)) 100 * D[[paste0("d_", y)]] / abs(o[[y]]) else NA_real_
NEW <- D[D$kind != "orig", ]

## ---- per kind: change and change per percent -----------------------------------------------------
tci <- function(x) { x <- x[is.finite(x)]; n <- length(x); if (n < 2) return(c(NA, NA)); m <- mean(x); h <- qt(0.975, n - 1) * sd(x) / sqrt(n); c(m - h, m + h) }
combos <- unique(NEW[, c("kind", "k")]); combos <- combos[order(match(combos$kind, c("lower", "higher", "dmatch")), combos$k), ]
bk <- do.call(rbind, lapply(names(ALL), function(y) do.call(rbind, lapply(seq_len(nrow(combos)), function(ci) {
  k <- combos$kind[ci]; kk <- combos$k[ci]
  d <- NEW[NEW$kind == k & NEW$k == kk, ]; dy <- d[[paste0("d_", y)]]
  perE <- if (all(d$pct_net_E == 0)) NA_real_ else dy / d$pct_net_E        # change per +1 % of the original edge count
  perB <- if (all(d$pct_net_B == 0)) NA_real_ else dy / d$pct_net_B
  perEd <- dy / d$pct_edit_E                                               # change per 1 % of edits (always defined)
  ci_ <- tci(dy)
  data.frame(outcome = y, kind = k, k = kk, n = sum(is.finite(dy)), mean_change = mean(dy, na.rm = TRUE), sd_change = sd(dy, na.rm = TRUE),
             ci_lo = ci_[1], ci_hi = ci_[2],
             mean_pct_change = mean(d[[paste0("p_", y)]], na.rm = TRUE),
             per_1pct_net_edges = mean(perE, na.rm = TRUE), per_1pct_net_between = mean(perB, na.rm = TRUE),
             per_1pct_edits = mean(perEd, na.rm = TRUE))
}))))
write.csv(bk, file.path(outdir, "dose_response_by_kind.csv"), row.names = FALSE)

## ---- regressions over the 30 networks -----------------------------------------------------------------------
mod <- do.call(rbind, lapply(names(ALL), function(y) {
  d <- NEW; d$dy <- d[[paste0("d_", y)]]; d <- d[is.finite(d$dy), ]
  if (nrow(d) < 6) return(NULL)
  a <- suppressWarnings(summary(lm(dy ~ pct_net_E, d))$coefficients); ca <- confint(lm(dy ~ pct_net_E, d))
  b <- tryCatch({ m <- lm(dy ~ pct_rem_E + pct_add_E, d); suppressWarnings(list(s = summary(m)$coefficients, ci = confint(m))) }, error = function(e) NULL)
  r <- data.frame(outcome = y, model = "A: net % of edges", term = "net % change", estimate = a[2, 1], ci_lo = ca[2, 1], ci_hi = ca[2, 2], p = a[2, 4], n = nrow(d))
  if (!is.null(b)) for (t in c("pct_rem_E", "pct_add_E")) if (t %in% rownames(b$s))
    r <- rbind(r, data.frame(outcome = y, model = "B: % removed + % added", term = c(pct_rem_E = "% of edges removed", pct_add_E = "% of edges added")[[t]],
                             estimate = b$s[t, 1], ci_lo = b$ci[t, 1], ci_hi = b$ci[t, 2], p = b$s[t, 4], n = nrow(d)))
  r
}))
write.csv(mod, file.path(outdir, "dose_response_models.csv"), row.names = FALSE)

## per kind: outcome change against the percent of the original edges EDITED (always >= 0), over all doses and replicates
## slope = change per 1 % of edges edited; r, p = correlation; p_curv = F-test of a quadratic term against the straight line
KS <- do.call(rbind, lapply(names(ALL), function(y) do.call(rbind, lapply(c("lower", "higher", "dmatch"), function(k) {
  d <- NEW[NEW$kind == k, ]; d$dy <- d[[paste0("d_", y)]]; d <- d[is.finite(d$dy), ]
  if (length(unique(d$k)) < 3 || nrow(d) < 6 || sd(d$dy) < 1e-12) return(NULL)
  m1 <- lm(dy ~ pct_edit_E, d); co <- suppressWarnings(summary(m1)$coefficients); ci <- confint(m1)
  m2 <- lm(dy ~ pct_edit_E + I(pct_edit_E^2), d)
  data.frame(outcome = y, kind = k, n = nrow(d), n_doses = length(unique(d$k)),
             slope_per_1pct_edited = co[2, 1], ci_lo = ci[2, 1], ci_hi = ci[2, 2], p = co[2, 4],
             r = cor(d$pct_edit_E, d$dy), p_curvature = suppressWarnings(anova(m1, m2)[2, "Pr(>F)"]))
}))))
if (!is.null(KS)) { KS$p_holm <- p.adjust(KS$p, "holm"); write.csv(KS, file.path(outdir, "dose_response_kind_slopes.csv"), row.names = FALSE) }

## ---- additivity (paired) ------------------------------------------------------------------------------------------
## residual for every (dose k, replicate r) where all three kinds exist
resid_tab <- do.call(rbind, lapply(names(ALL), function(y) do.call(rbind, lapply(sort(unique(NEW$k)), function(kk) do.call(rbind, lapply(sort(unique(NEW$rep)), function(i) {
  g <- function(kind) NEW[NEW$kind == kind & NEW$k == kk & NEW$rep == i, y]
  if (any(sapply(c("lower", "higher", "dmatch"), function(kd) length(g(kd)) != 1))) return(NULL)
  data.frame(outcome = y, k = kk, rep = i, resid = g("dmatch") - g("lower") - g("higher") + o[[y]])
}))))))
summ_res <- function(r, lab_k, y) {
  r <- r[is.finite(r)]; if (length(r) < 3) return(NULL)
  ci <- tci(r); pv <- if (sd(r) > 1e-12) t.test(r)$p.value else NA_real_
  data.frame(outcome = y, k = lab_k, n_pairs = length(r), mean_residual = mean(r), ci_lo = ci[1], ci_hi = ci[2], p = pv)
}
add <- do.call(rbind, lapply(names(ALL), function(y) {
  d <- resid_tab[resid_tab$outcome == y, ]
  per_k <- do.call(rbind, lapply(sort(unique(d$k)), function(kk) summ_res(d$resid[d$k == kk], as.character(kk), y)))
  rbind(per_k, summ_res(d$resid, "all", y))
}))
write.csv(add, file.path(outdir, "additivity.csv"), row.names = FALSE)

## ---- console summary ------------------------------------------------------------------------------------------------
fmt <- function(x, d = 3) ifelse(is.finite(x), formatC(x, format = "f", digits = d), "")
cat("\nCHANGE vs the original (mean over the replicates of a kind and dose), phenotypic outcomes:\n")
s <- bk[bk$outcome %in% names(PHENO), ]
print(data.frame(outcome = PHENO[s$outcome], kind = s$kind, k = s$k, mean_change = fmt(s$mean_change, 4), ci = sprintf("[%s, %s]", fmt(s$ci_lo, 4), fmt(s$ci_hi, 4)),
                 pct_change = fmt(s$mean_pct_change, 1), per_1pct_net_edges = fmt(s$per_1pct_net_edges, 4), per_1pct_edits = fmt(s$per_1pct_edits, 4)), row.names = FALSE)
cat("\nADDITIVITY of removing and adding, pooled over doses (0 = independent effects; per-dose rows are in additivity.csv):\n")
a <- add[add$outcome %in% names(PHENO) & add$k == "all", ]
print(data.frame(outcome = PHENO[a$outcome], n_pairs = a$n_pairs, residual = fmt(a$mean_residual, 4), ci = sprintf("[%s, %s]", fmt(a$ci_lo, 4), fmt(a$ci_hi, 4)), p = fmt(a$p, 3)), row.names = FALSE)

## ---- significance: does each kind move the outcome away from the original? ---------------------------------------------
## One-sample t-test of the change (network - original) against 0 over the networks of a kind, Holm-adjusted across all
## outcome x kind x dose tests (written to the CSV only). CAUTION: the original is ONE run, so its own simulation noise is treated as
## zero here; the stars are therefore optimistic. The slope p-value (model A) tests the net-edge-change trend over all networks.
TT <- do.call(rbind, lapply(names(PHENO), function(y) do.call(rbind, lapply(seq_len(nrow(combos)), function(ci) {
  k <- combos$kind[ci]; kk <- combos$k[ci]
  dy <- NEW[NEW$kind == k & NEW$k == kk, paste0("d_", y)]; dy <- dy[is.finite(dy)]
  data.frame(outcome = y, kind = k, k = kk, n = length(dy), mean_change = mean(dy),
             p = if (length(dy) > 2 && sd(dy) > 1e-12) t.test(dy, mu = 0)$p.value else NA_real_)
}))))
TT$p_holm <- p.adjust(TT$p, method = "holm")
stars <- function(p) ifelse(!is.finite(p), "", ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns"))))
TT$stars <- stars(TT$p_holm)
write.csv(TT, file.path(outdir, "dose_response_tests.csv"), row.names = FALSE)
cat("\nSIGNIFICANCE of the change from the original (Holm-adjusted over", sum(is.finite(TT$p)), "tests):\n")
print(data.frame(outcome = PHENO[TT$outcome], kind = TT$kind, k = TT$k, mean_change = fmt(TT$mean_change, 4),
                 p = fmt(TT$p, 4), p_holm = fmt(TT$p_holm, 4), sig = TT$stars), row.names = FALSE)
## CORRELATION of the outcome change with the net edge change, over all networks (the line drawn in each panel).
CORMETHOD <- "pearson"                       # or "spearman"; both are written to the CSV
CT <- do.call(rbind, lapply(names(PHENO), function(y) {
  d <- NEW[is.finite(NEW[[paste0("d_", y)]]), ]; x <- d$pct_net_E; v <- d[[paste0("d_", y)]]
  if (length(v) < 4 || sd(x) == 0 || sd(v) == 0) return(data.frame(outcome = y, n = length(v), r = NA, p = NA, rho = NA, p_rho = NA))
  pr <- cor.test(x, v, method = "pearson"); sp <- suppressWarnings(cor.test(x, v, method = "spearman"))
  data.frame(outcome = y, n = length(v), r = unname(pr$estimate), p = pr$p.value, rho = unname(sp$estimate), p_rho = sp$p.value)
}))
CT$p_holm <- p.adjust(CT$p, "holm"); CT$p_rho_holm <- p.adjust(CT$p_rho, "holm")
write.csv(CT, file.path(outdir, "dose_response_correlations.csv"), row.names = FALSE)
cat("\nCORRELATION of the outcome change with the net edge change (n =", nrow(NEW), "networks):\n")
print(data.frame(outcome = PHENO[CT$outcome], r = fmt(CT$r, 3), p = fmt(CT$p, 4), p_holm = fmt(CT$p_holm, 4),
                 spearman_rho = fmt(CT$rho, 3), p_rho = fmt(CT$p_rho, 4)), row.names = FALSE)
if (!is.null(KS)) {
  cat("\nPER KIND: change per 1 % of the original edges edited, correlation, and curvature test (phenotypic outcomes):\n")
  q <- KS[KS$outcome %in% names(PHENO), ]
  print(data.frame(outcome = PHENO[q$outcome], kind = q$kind, doses = q$n_doses, slope = fmt(q$slope_per_1pct_edited, 4),
                   ci = sprintf("[%s, %s]", fmt(q$ci_lo, 4), fmt(q$ci_hi, 4)), r = fmt(q$r, 2), p = fmt(q$p, 4), p_curv = fmt(q$p_curvature, 3)), row.names = FALSE)
}
sl <- mod[mod$model == "A: net % of edges", c("outcome", "p")]

## ---- figures -------------------------------------------------------------------------------------------------------------
KC <- c(lower = "#2a78d6", higher = "#e34948", dmatch = "#1baf7a")
KL <- c(lower = "remove edges", higher = "add edges", dmatch = "density-matched")
theme_d <- function() theme_minimal(base_size = 10) + theme(plot.title = element_text(face = "bold"),
  plot.subtitle = element_text(colour = "#52514e", size = 8.5), plot.caption = element_text(colour = "#52514e", size = 7, hjust = 0),
  legend.position = "top", panel.grid.minor = element_blank(), strip.text = element_text(size = 8.5),
  plot.background = element_rect(fill = "white", colour = NA))
L <- do.call(rbind, lapply(names(PHENO), function(y) data.frame(network = NEW$network, kind = factor(KL[NEW$kind], levels = unname(KL)),
      k = NEW$k, x = NEW$pct_net_E, ex = NEW$pct_edit_E, dy = NEW[[paste0("d_", y)]], outcome = factor(PHENO[[y]], levels = unname(PHENO)))))
M2 <- aggregate(cbind(x, ex, dy) ~ kind + outcome + k, L, mean); S2 <- aggregate(dy ~ kind + outcome + k, L, sd); M2$sd <- S2$dy
use_r <- if (CORMETHOD == "spearman") CT$rho else CT$r; use_p <- if (CORMETHOD == "spearman") CT$p_rho else CT$p
CL <- data.frame(outcome = factor(PHENO[CT$outcome], levels = unname(PHENO)),
                 lab = ifelse(is.finite(use_r), sprintf("%s = %+.2f,  p %s %s", if (CORMETHOD == "spearman") "rho" else "r", use_r,
                              ifelse(use_p < 0.001, "< 0.001", sprintf("= %.3f", use_p)),
                              ifelse(use_p < 0.001, "***", ifelse(use_p < 0.01, "**", ifelse(use_p < 0.05, "*", "")))), "r = n/a"))
single_dose <- length(unique(NEW$k)) <= 1
P1 <- ggplot(L, aes(x, dy)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.4) +
  geom_smooth(method = "lm", se = FALSE, colour = "grey30", linewidth = 0.6, formula = y ~ x) +
  geom_point(aes(colour = kind), size = 1.8, alpha = 0.7) +
  geom_line(data = M2[M2$kind != KL[["dmatch"]], ], aes(y = dy, colour = kind, group = kind), linewidth = 0.7) +
  geom_pointrange(data = M2, aes(y = dy, ymin = dy - sd, ymax = dy + sd, colour = kind), size = 0.55, linewidth = 0.6, shape = 18) +
  geom_text(data = CL, aes(x = -Inf, y = Inf, label = lab), hjust = -0.06, vjust = 1.5, size = 3.0, fontface = "bold", colour = "grey15", inherit.aes = FALSE) +
  facet_wrap(~outcome, scales = "free_y", nrow = 2, labeller = label_wrap_gen(26)) +
  scale_x_continuous(sec.axis = sec_axis(~ . * E0 / N2, name = "net edge change, % of N^2")) +
  scale_colour_manual(values = setNames(unname(KC), unname(KL)), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0.08, 0.16))) +
  labs(title = "Change in the landscape against the net change in edge count",
       subtitle = sprintf("one point per network; diamonds = mean +/- sd per kind and dose (the density-matched ones all sit at 0 net change); line = least-squares fit; label = %s correlation over all %d networks (two-sided p; * p<0.05, ** p<0.01, *** p<0.001)", CORMETHOD, nrow(NEW)),
       x = "net edge change, % of the original network's edges", y = "change relative to the original network",
       caption = paste(strwrap(sprintf("Original: %d edges, %d between modules, N = %d nodes. %s", E0, B0, N,
         if (single_dose) "Each kind has a single dose (all networks have the same number of edits), so the line connects three dose levels and cannot show whether the response is linear. With three dose levels the correlation mostly reflects the three kind means. p-values are unadjusted (Holm-adjusted values are in dose_response_correlations.csv)." else
         "Several edit sizes are present: the removal and addition curves show the dose-response (density-matched networks have zero net change, so their dose is shown in the second figure). p-values are unadjusted (Holm-adjusted values are in dose_response_correlations.csv)."), 150), collapse = "\n")) + theme_d()
ncolP <- ceiling(length(PHENO) / 2)
ggsave(file.path(outdir, "dose_response.png"), P1, width = 3.5 * ncolP + 1, height = 7.4, dpi = 250, bg = "white")

## ---- figure 2: change against the NUMBER of edits, per kind ----------------------------------------------------------------
if (!single_dose) {
  Ln <- L; Ln$kind <- factor(Ln$kind, levels = unname(KL))
  KSl <- if (is.null(KS)) NULL else KS[KS$outcome %in% names(PHENO), ]
  if (!is.null(KSl)) {
    KSl$outcome <- factor(PHENO[KSl$outcome], levels = unname(PHENO)); KSl$kind <- factor(KL[KSl$kind], levels = unname(KL))
    KSl$vj <- 1.4 + 1.5 * (as.integer(KSl$kind) - 1)
    KSl$lab <- sprintf("%s: r = %+.2f, p %s%s", c(lower = "remove", higher = "add", dmatch = "dmatch")[as.character(names(KL)[as.integer(KSl$kind)])], KSl$r,
                       ifelse(KSl$p < 0.001, "< 0.001", sprintf("= %.3f", KSl$p)),
                       ifelse(KSl$p_curvature < 0.05 & is.finite(KSl$p_curvature), "  (curved)", ""))
  }
  Mk <- M2; Mk$kind <- factor(Mk$kind, levels = unname(KL))
  P3 <- ggplot(Ln, aes(k, dy, colour = kind)) +
    geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.4) +
    geom_point(alpha = 0.3, size = 1.1, position = position_jitter(width = 0.15, height = 0, seed = 1)) +
    geom_errorbar(data = Mk, aes(y = dy, ymin = dy - sd, ymax = dy + sd), width = 0.35, linewidth = 0.45) +
    geom_line(data = Mk, aes(y = dy), linewidth = 0.8) + geom_point(data = Mk, aes(y = dy), size = 2) +
    facet_wrap(~outcome, scales = "free_y", nrow = 2, labeller = label_wrap_gen(26)) +
    scale_x_continuous(breaks = sort(unique(NEW$k)), sec.axis = sec_axis(~ . * 100 / E0, name = "edits, % of the original network's edges")) +
    scale_y_continuous(expand = expansion(mult = c(0.08, 0.40))) +
    scale_colour_manual(values = setNames(unname(KC), unname(KL)), name = NULL) +
    labs(title = "Change in the landscape against the number of edits",
         subtitle = sprintf("lines = mean +/- sd over the replicates at each dose; faint points = single networks; labels = correlation of the change with the %% of edges edited, over all doses and replicates of a kind; '(curved)' = a quadratic term improves the fit (p < 0.05)"),
         x = "number of edges edited", y = "change relative to the original network",
         caption = paste(strwrap(sprintf("Original: %d edges, %d between modules, N = %d nodes. Density-matched networks remove and add k edges each, so they edit 2k edges in total at net change 0. Correlation p-values are unadjusted (Holm-adjusted values in dose_response_kind_slopes.csv).", E0, B0, N), 150), collapse = "\n")) + theme_d()
  if (!is.null(KSl)) P3 <- P3 + geom_text(data = KSl, aes(x = -Inf, y = Inf, label = lab, colour = kind, vjust = vj), hjust = -0.04, size = 2.5, fontface = "bold", inherit.aes = FALSE, show.legend = FALSE)
  ggsave(file.path(outdir, "dose_response_vs_edits.png"), P3, width = 3.8 * ncolP + 1, height = 7.8, dpi = 250, bg = "white")
}

## ---- figure 3: additivity at every dose -------------------------------------------------------------------------------------
if (nrow(add)) {
  AD <- add[add$outcome %in% names(PHENO), ]
  AD$lab <- factor(PHENO[AD$outcome], levels = unname(PHENO))
  AD$kf <- factor(AD$k, levels = rev(c(as.character(sort(unique(NEW$k))), "all")), labels = rev(c(paste0("k = ", sort(unique(NEW$k))), "all doses")))
  AD$z <- ifelse(is.finite(AD$p) & AD$p < 0.05, "p < 0.05", "p >= 0.05 / n.a.")
  P2 <- ggplot(AD, aes(mean_residual, kf, colour = z)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45") +
    geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi), size = 0.4, linewidth = 0.5) +
    facet_wrap(~lab, scales = "free_x", ncol = 2, labeller = label_wrap_gen(30)) +
    scale_colour_manual(values = c("p < 0.05" = "#e34948", "p >= 0.05 / n.a." = "grey35"), name = NULL) +
    labs(title = "Are removing and adding edges additive?", subtitle = "paired residual dmatch - lower - higher + original, per dose; 0 means the two edit types act independently",
         x = "residual (95% CI)", y = NULL, caption = "Each outcome has its own x scale. Pairs are replicate r at dose k of the three kinds, which share their edits. 'all doses' pools every pair, but the doses of one replicate are nested (they share edits), so those pairs are not independent and the pooled interval is optimistic.") +
    theme_d() + theme(strip.text = element_text(size = 8))
  ggsave(file.path(outdir, "additivity.png"), P2, width = 9.5, height = 1.6 + 1.3 * ceiling(length(PHENO) / 2), dpi = 250, bg = "white")
}
cat(sprintf("\nfiles written to %s\n", outdir))