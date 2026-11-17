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
## LIMIT OF THE CURRENT DESIGN: every network has the same number of edits
## (K_EDITS), so within a kind there is ONE dose and the "slope" is a contrast
## between three dose levels (negative net change, zero, positive net change).
## It cannot tell you whether the response is LINEAR in the percentage. To test
## that, generate networks with several different numbers of edits; this script
## then picks them up automatically because it works from the manifest's
## n_removed / n_added columns, and it draws the dose-response curve.
##
## Run from the repo root, after generate_networks.R and analyze_perturbations.R:
##   Rscript Perturbation/dose_response.R
## Outputs in Perturbation/analysis_<modules>/dose_response/ :
##   dose_response_by_kind.csv  dose_response_models.csv  additivity.csv
##   dose_response.png  additivity.png
## -------------------------------------------------------------------------
suppressMessages({library(ggplot2)})

args <- commandArgs(trailingOnly = TRUE)
tag <- "AS_C_E_M_RS"
adir   <- if (length(args) >= 1) args[1] else file.path("Perturbation", paste0("analysis_", tag))
ddir   <- if (length(args) >= 2) args[2] else file.path("Perturbation", paste0("design_", tag))
tdir   <- if (length(args) >= 3) args[3] else file.path("Perturbation", paste0("topo_", tag))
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
bk <- do.call(rbind, lapply(names(ALL), function(y) do.call(rbind, lapply(c("lower", "higher", "dmatch"), function(k) {
  d <- NEW[NEW$kind == k, ]; dy <- d[[paste0("d_", y)]]
  perE <- if (all(d$pct_net_E == 0)) NA_real_ else dy / d$pct_net_E        # change per +1 % of the original edge count
  perB <- if (all(d$pct_net_B == 0)) NA_real_ else dy / d$pct_net_B
  perEd <- dy / d$pct_edit_E                                               # change per 1 % of edits (always defined)
  ci <- tci(dy)
  data.frame(outcome = y, kind = k, n = sum(is.finite(dy)), mean_change = mean(dy, na.rm = TRUE), sd_change = sd(dy, na.rm = TRUE),
             ci_lo = ci[1], ci_hi = ci[2],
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

## ---- additivity (paired) ------------------------------------------------------------------------------------------
reps <- sort(unique(NEW$rep))
add <- do.call(rbind, lapply(names(ALL), function(y) {
  r <- sapply(reps, function(i) { g <- function(k) NEW[NEW$kind == k & NEW$rep == i, y]
    if (any(sapply(c("lower", "higher", "dmatch"), function(k) length(g(k)) != 1))) return(NA_real_)
    g("dmatch") - g("lower") - g("higher") + o[[y]] })
  r <- r[is.finite(r)]; if (length(r) < 3) return(NULL)
  ci <- tci(r); pv <- if (sd(r) > 1e-12) t.test(r)$p.value else NA_real_
  data.frame(outcome = y, n_pairs = length(r), mean_residual = mean(r), ci_lo = ci[1], ci_hi = ci[2], p = pv,
             effect_lower = mean(NEW[NEW$kind == "lower", paste0("d_", y)]), effect_higher = mean(NEW[NEW$kind == "higher", paste0("d_", y)]),
             effect_dmatch = mean(NEW[NEW$kind == "dmatch", paste0("d_", y)]))
}))
write.csv(add, file.path(outdir, "additivity.csv"), row.names = FALSE)

## ---- console summary ------------------------------------------------------------------------------------------------
fmt <- function(x, d = 3) ifelse(is.finite(x), formatC(x, format = "f", digits = d), "")
cat("\nCHANGE vs the original (mean over the networks of a kind), phenotypic outcomes:\n")
s <- bk[bk$outcome %in% names(PHENO), ]
print(data.frame(outcome = PHENO[s$outcome], kind = s$kind, mean_change = fmt(s$mean_change, 4), ci = sprintf("[%s, %s]", fmt(s$ci_lo, 4), fmt(s$ci_hi, 4)),
                 pct_change = fmt(s$mean_pct_change, 1), per_1pct_net_edges = fmt(s$per_1pct_net_edges, 4), per_1pct_edits = fmt(s$per_1pct_edits, 4)), row.names = FALSE)
cat("\nADDITIVITY of removing and adding (0 = independent effects):\n")
a <- add[add$outcome %in% names(PHENO), ]
print(data.frame(outcome = PHENO[a$outcome], residual = fmt(a$mean_residual, 4), ci = sprintf("[%s, %s]", fmt(a$ci_lo, 4), fmt(a$ci_hi, 4)), p = fmt(a$p, 3)), row.names = FALSE)

## ---- significance: does each kind move the outcome away from the original? ---------------------------------------------
## One-sample t-test of the change (network - original) against 0 over the networks of a kind, Holm-adjusted across all
## outcome x kind tests drawn in the figure. CAUTION: the original is ONE run, so its own simulation noise is treated as
## zero here; the stars are therefore optimistic. The slope p-value (model A) tests the net-edge-change trend over all networks.
TT <- do.call(rbind, lapply(names(PHENO), function(y) do.call(rbind, lapply(c("lower", "higher", "dmatch"), function(k) {
  dy <- NEW[NEW$kind == k, paste0("d_", y)]; dy <- dy[is.finite(dy)]
  data.frame(outcome = y, kind = k, n = length(dy), mean_change = mean(dy),
             p = if (length(dy) > 2 && sd(dy) > 1e-12) t.test(dy, mu = 0)$p.value else NA_real_)
}))))
TT$p_holm <- p.adjust(TT$p, method = "holm")
stars <- function(p) ifelse(!is.finite(p), "", ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns"))))
TT$stars <- stars(TT$p_holm)
write.csv(TT, file.path(outdir, "dose_response_tests.csv"), row.names = FALSE)
cat("\nSIGNIFICANCE of the change from the original (Holm-adjusted over", sum(is.finite(TT$p)), "tests):\n")
print(data.frame(outcome = PHENO[TT$outcome], kind = TT$kind, mean_change = fmt(TT$mean_change, 4),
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
sl <- mod[mod$model == "A: net % of edges", c("outcome", "p")]

## ---- figures -------------------------------------------------------------------------------------------------------------
KC <- c(lower = "#2a78d6", higher = "#e34948", dmatch = "#1baf7a")
KL <- c(lower = "remove edges", higher = "add edges", dmatch = "density-matched")
theme_d <- function() theme_minimal(base_size = 10) + theme(plot.title = element_text(face = "bold"),
  plot.subtitle = element_text(colour = "#52514e", size = 8.5), plot.caption = element_text(colour = "#52514e", size = 7, hjust = 0),
  legend.position = "top", panel.grid.minor = element_blank(), strip.text = element_text(size = 8.5),
  plot.background = element_rect(fill = "white", colour = NA))
L <- do.call(rbind, lapply(names(PHENO), function(y) data.frame(network = NEW$network, kind = factor(KL[NEW$kind], levels = unname(KL)),
      x = NEW$pct_net_E, dy = NEW[[paste0("d_", y)]], outcome = factor(PHENO[[y]], levels = unname(PHENO)))))
M2 <- aggregate(cbind(x, dy) ~ kind + outcome, L, mean); S2 <- aggregate(dy ~ kind + outcome, L, sd); M2$sd <- S2$dy
kcode <- setNames(names(KL), unname(KL)); ocode <- setNames(names(PHENO), unname(PHENO))
M2$star <- TT$stars[match(paste(ocode[as.character(M2$outcome)], kcode[as.character(M2$kind)]), paste(TT$outcome, TT$kind))]
use_r <- if (CORMETHOD == "spearman") CT$rho else CT$r; use_p <- if (CORMETHOD == "spearman") CT$p_rho else CT$p
CL <- data.frame(outcome = factor(PHENO[CT$outcome], levels = unname(PHENO)),
                 lab = ifelse(is.finite(use_r), sprintf("%s = %+.2f,  p %s %s", if (CORMETHOD == "spearman") "rho" else "r", use_r,
                              ifelse(use_p < 0.001, "< 0.001", sprintf("= %.3f", use_p)),
                              ifelse(use_p < 0.001, "***", ifelse(use_p < 0.01, "**", ifelse(use_p < 0.05, "*", "")))), "r = n/a"))
single_dose <- length(unique(L$x)) <= 3
P1 <- ggplot(L, aes(x, dy)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.4) +
  geom_smooth(method = "lm", se = FALSE, colour = "grey30", linewidth = 0.6, formula = y ~ x) +
  geom_point(aes(colour = kind), size = 1.8, alpha = 0.7) +
  geom_pointrange(data = M2, aes(y = dy, ymin = dy - sd, ymax = dy + sd, colour = kind), size = 0.7, linewidth = 0.9, shape = 18) +
  geom_text(data = CL, aes(x = -Inf, y = Inf, label = lab), hjust = -0.06, vjust = 1.5, size = 3.0, fontface = "bold", colour = "grey15", inherit.aes = FALSE) +
  facet_wrap(~outcome, scales = "free_y", nrow = 2, labeller = label_wrap_gen(26)) +
  scale_x_continuous(sec.axis = sec_axis(~ . * E0 / N2, name = "net edge change, % of N^2")) +
  scale_colour_manual(values = setNames(unname(KC), unname(KL)), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0.08, 0.16))) +
  labs(title = "Change in the landscape against the net change in edge count",
       subtitle = sprintf("one point per network; diamonds = kind mean +/- sd; line = least-squares fit; label = %s correlation over all %d networks (two-sided p; * p<0.05, ** p<0.01, *** p<0.001)", CORMETHOD, nrow(NEW)),
       x = "net edge change, % of the original network's edges", y = "change relative to the original network",
       caption = paste(strwrap(sprintf("Original: %d edges, %d between modules, N = %d nodes. %s", E0, B0, N,
         if (single_dose) "Each kind has a single dose (all networks have the same number of edits), so the line connects three dose levels and cannot show whether the response is linear. With three dose levels the correlation mostly reflects the three kind means. p-values are unadjusted (Holm-adjusted values are in dose_response_correlations.csv)." else
         "Several edit sizes are present, so the line shows the dose-response."), 150), collapse = "\n")) + theme_d()
ncolP <- ceiling(length(PHENO) / 2)
ggsave(file.path(outdir, "dose_response.png"), P1, width = 3.5 * ncolP + 1, height = 7.4, dpi = 250, bg = "white")

if (nrow(add)) {
  AD <- add[add$outcome %in% names(PHENO), ]; AD$lab <- factor(PHENO[AD$outcome], levels = unname(PHENO))
  AD$z <- ifelse(is.finite(AD$p) & AD$p < 0.05, "p < 0.05", "p >= 0.05 / n.a.")
  P2 <- ggplot(AD, aes(mean_residual, lab, colour = z)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45") +
    geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi), size = 0.6) +
    facet_wrap(~lab, scales = "free", ncol = 1, strip.position = "left") +
    scale_colour_manual(values = c("p < 0.05" = "#e34948", "p >= 0.05 / n.a." = "grey35"), name = NULL) +
    labs(title = "Are removing and adding edges additive?", subtitle = "paired residual dmatch - lower - higher + original; 0 means the two edit types act independently",
         x = "residual (95% CI)", y = NULL, caption = "Each outcome has its own x scale. Pairs are replicate r of the three kinds, which share their edits.") +
    theme_d() + theme(axis.text.y = element_blank(), strip.text.y.left = element_text(angle = 0, hjust = 1, size = 8))
  ggsave(file.path(outdir, "additivity.png"), P2, width = 8, height = 1.2 + 0.85 * nrow(AD), dpi = 250, bg = "white")
}
cat(sprintf("\nfiles written to %s\n", outdir))