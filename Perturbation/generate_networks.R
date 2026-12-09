## generate_networks.R ----------------------------------------------------
## Step 2 of the perturbation study on Comb_AS_C_E_M_RS.
##
## Builds variants of the original network by editing ONLY the inter-module
## blocks (every module's internal wiring stays identical):
##
##   lower    remove k edges from the strongly-coupled inter-module blocks
##   higher   add k team-consistent edges to the weakly-coupled / empty blocks
##   dmatch   remove k from the strong blocks AND add k to the weak ones,
##            so the total edge count (density) equals the original
##
## for several edit sizes: K_LEVELS = c(2, 4, 6, 8, 10, 12) edges, with N_NETS = 5
## independent replicates at each size and kind, plus a copy of the original.
## Replicate r is a NESTED series: it draws one random order of removals and one
## random order of additions, and the network with k edits takes the first k of
## each, so within a replicate the dose-response is clean (k = 4 contains the
## edits of k = 2). Different replicates are independent random draws. Network
## (k, r) of "dmatch" is the removals of "lower" (k, r) together with the
## additions of "higher" (k, r), so the three kinds are paired.
## For each network the script recomputes the influence matrix (l_max = 10) and
## reports the realised strengths, so you can see whether the intended direction
## was actually reached BEFORE any simulation is run.
##
## Rules
##  * Removing: only edges inside REMOVE_BLOCKS; an edge is skipped if either
##    endpoint would then have no edges at all (the node set of every network
##    must stay identical, otherwise the Boolean state strings no longer match).
##  * Adding: only into ADD_BLOCKS, only between nodes the .teams file labels,
##    never a duplicate of an existing source->target pair, never a self-loop.
##    Sign follows the network's two teams: same team -> activating (Type 1),
##    different team -> inhibiting (Type 2). The script prints how many of the
##    EXISTING inter-module edges already obey this rule.
##  * Replicates are all distinct: no two networks of a kind have the same edit
##    set at the same k. If the pool of removable edges only allows k up to some
##    value, "lower" and "dmatch" stop there (the script says so) while "higher"
##    continues up to the largest k that the candidate additions allow.
##  * Blocks are [source module, target module]: REMOVE_BLOCKS = c("M","C")
##    means edges FROM a node of M TO a node of C.
##
## Strengths reported per network (all from the influence matrix at l_max):
##   T_net         network team strength on the original network's two teams
##   inter_blocks  mean over the between-module blocks of the team-RESOLVED T
##                 (does not cancel when the coupling is team-coherent)
##   inter_abs     mean over the between-module blocks of |mean I| (the pair
##                 table's T_A->B; cancels when the coupling is team-coherent)
##   intra_blocks  same as inter_blocks but for the within-module blocks: it
##                 should stay roughly constant, but not exactly, because
##                 paths through other modules reach back into a module
##
## Self-contained: ggplot2 and cowplot only. Run from the repo root:
##   Rscript Perturbation/generate_networks.R
## or with explicit paths:
##   Rscript Perturbation/generate_networks.R path/to/Comb_X.topo path/to/allNodes.nodes
##
## Outputs (the folder names carry RUN_TAG, so earlier runs are never overwritten)
##   Perturbation/topo_<modules>_<RUN_TAG>/    only .topo files: the original (an
##       exact copy, Pert_orig.topo) and Pert_<kind>_k<KK>_<rr>.topo, all with the
##       same columns as the original; the folder to point Julia / RACIPE at
##   Perturbation/design_<modules>_<RUN_TAG>/  manifest.csv (every network, its
##       edits and strengths) and design_overview.png (each strength against the
##       number of edits, mean +/- sd over the replicates)
## NOTE: the original network does not change, so its Boolean/RACIPE results can
## be copied across instead of re-run: copy Pert_orig* from the old topo folder.
## -------------------------------------------------------------------------
suppressMessages({library(ggplot2); library(cowplot)})

## ---- settings (edit here) -------------------------------------------------------
LMAX <- 10
K_LEVELS <- c(2, 4, 6, 8, 10, 12)   # number of edits (removed / added / both) at each dose
N_NETS   <- 5                       # independent replicates per kind and dose
SEED     <- 1
RUN_TAG  <- "dose"                  # appended to the folder names; "" writes to the plain folders
## total networks simulated = 1 + 3 * length(K_LEVELS) * N_NETS  (91 with the defaults)
## blocks are c(source_module, target_module). Defaults follow the block summary:
## the only blocks with real direct coupling are C->M and M->C.
REMOVE_BLOCKS <- list(c("M", "C"), c("C", "M"))
## "auto" = every between-module block that has no direct edge in the original
ADD_BLOCKS <- "auto"

args    <- commandArgs(trailingOnly = TRUE)
topo_f  <- if (length(args) >= 1) args[1] else file.path("Five_EMT_MechSens", "Comb_AS_C_E_M_RS.topo")
nodes_f <- if (length(args) >= 2) args[2] else "allNodes.nodes"
net     <- sub("\\.topo$", "", basename(topo_f))
mods    <- strsplit(sub("^Comb_", "", net), "_")[[1]]
tag     <- paste(mods, collapse = "_")
sfx     <- if (nzchar(RUN_TAG)) paste0("_", RUN_TAG) else ""
topodir <- file.path("Perturbation", paste0("topo_", tag, sfx))      # the original + every new .topo
outdir  <- file.path("Perturbation", paste0("design_", tag, sfx))    # manifest.csv + design_overview.png
dir.create(topodir, FALSE, TRUE); dir.create(outdir, FALSE, TRUE)

PROG2MOD <- c(Apoptotic_Switch = "AS", CIP = "C", EMT = "E", Migration = "M",
              Phase_Switch = "PS", Restriction_Switch = "RS")
TEAM1 <- c(Apoptotic_Switch = "Apoptotic_Pro", CIP = "CIP_E", EMT = "EMT_Mes",
           Migration = "Migration_Pro", Phase_Switch = "Phase_Switch",
           Restriction_Switch = "Restriction_Cyclin")

## ---- read inputs ----------------------------------------------------------------------
stopifnot(file.exists(topo_f), file.exists(nodes_f))
first <- readLines(topo_f, n = 1)
SEP <- if (grepl("\t", first)) "\t" else " "
topo <- read.delim(topo_f, sep = "", stringsAsFactors = FALSE)
if (!all(c("Source", "Target", "Type") %in% names(topo)))
  stop("topo needs columns Source, Target, Type; found: ", paste(names(topo), collapse = ", "))
if (ncol(topo) > 3) warning("topo has extra columns beyond Source/Target/Type; new edges get NA there")
nd <- read.csv(nodes_f, stringsAsFactors = FALSE)
teams_f <- sub("\\.topo$", ".teams", topo_f)
if (!file.exists(teams_f)) stop("need ", teams_f, " to give added edges a sign (same team +, other team -)")
tl <- lapply(strsplit(readLines(teams_f), ","), function(x) trimws(x[x != ""]))
net_team <- setNames(rep(seq_along(tl), lengths(tl)), unlist(tl))     # node -> 1 or 2

allnodes <- unique(c(topo$Source, topo$Target))
info <- data.frame(node = allnodes, stringsAsFactors = FALSE)
info$program <- nd$Program[match(info$node, nd$Node)]
info$team    <- nd$NewProgram[match(info$node, nd$Node)]
info$module  <- unname(PROG2MOD[info$program])
if (anyNA(info$module) || any(!info$module %in% mods))
  stop("nodes without a module in ", paste(mods, collapse = "/"), ": ",
       paste(info$node[is.na(info$module) | !info$module %in% mods], collapse = ", "))
t1 <- TEAM1[info$program]; info$trank <- ifelse(!is.na(t1) & info$team == t1, 0L, 1L)
info <- info[order(match(info$module, mods), info$trank, info$team, info$node), ]
nodes <- info$node; n <- length(nodes); rownames(info) <- NULL
mod_of <- setNames(info$module, info$node)
teams <- lapply(mods, function(m) {
  d <- info[info$module == m, ]
  split(d$node, factor(d$team, levels = unique(d$team[order(d$trank, d$team)])))
}); names(teams) <- mods

topo$sign <- ifelse(topo$Type == 2, -1, 1)
adj_from <- function(e) {
  A <- matrix(0, n, n, dimnames = list(nodes, nodes))
  for (k in seq_len(nrow(e))) A[e$Source[k], e$Target[k]] <- e$sign[k]
  A
}
influence <- function(A, lmax) {
  Ab <- abs(A); P <- diag(nrow(A)); Pb <- diag(nrow(A)); res <- 0
  for (l in seq_len(lmax)) {
    P <- P %*% A; Pb <- Pb %*% Ab
    r <- P / Pb; r[is.nan(r)] <- P[is.nan(r)]
    res <- res + r
  }
  res <- res / lmax; dimnames(res) <- dimnames(A); res
}
## team-resolved T of the block (src module -> tgt module); NA if a team is empty
T_res <- function(I, src, tgt) {
  a <- teams[[src]]; b <- teams[[tgt]]
  if (length(a) < 2 || length(b) < 2) return(NA_real_)
  mean(abs(c(mean(I[a[[1]], b[[1]], drop = FALSE]), mean(I[a[[1]], b[[2]], drop = FALSE]),
             mean(I[a[[2]], b[[1]], drop = FALSE]), mean(I[a[[2]], b[[2]], drop = FALSE]))))
}
metrics_of <- function(e) {
  A <- adj_from(e); I <- influence(A, LMAX)
  pairs <- expand.grid(s = mods, t = mods, stringsAsFactors = FALSE)
  pairs$between <- pairs$s != pairs$t
  tb <- mapply(function(s, t) T_res(I, s, t), pairs$s, pairs$t)
  ta <- mapply(function(s, t) abs(mean(I[idx[[s]], idx[[t]], drop = FALSE])), pairs$s, pairs$t)
  Tn <- {g <- lapply(tl, intersect, nodes)
         mean(sapply(g, function(x) sapply(g, function(y) abs(mean(I[x, y, drop = FALSE])))))}
  btw <- pairs$between
  data.frame(T_net = Tn, inter_blocks = mean(tb[btw], na.rm = TRUE), inter_abs = mean(ta[btw]),
             intra_blocks = mean(tb[!btw], na.rm = TRUE),
             edges_total = nrow(e),
             edges_between = sum(mod_of[e$Source] != mod_of[e$Target]))
}
idx <- lapply(mods, function(m) info$node[info$module == m]); names(idx) <- mods

## ---- candidate edits ------------------------------------------------------------------------
blk_edges <- function(e, s, t) which(mod_of[e$Source] == s & mod_of[e$Target] == t)
cat(sprintf("%s: %d nodes, %d edges\n", net, n, nrow(topo)))
ebtw <- topo[mod_of[topo$Source] != mod_of[topo$Target], ]
lab <- ebtw$Source %in% names(net_team) & ebtw$Target %in% names(net_team)
rule <- ifelse(net_team[ebtw$Source] == net_team[ebtw$Target], 1, -1)
cat(sprintf("existing between-module edges: %d; between labelled nodes: %d, of which %d follow the team rule (same team +, other -)\n",
            nrow(ebtw), sum(lab), sum(lab & rule == ebtw$sign, na.rm = TRUE)))

cat("\ndirect edges per between-module block [source -> target]:\n")
cnt <- outer(mods, mods, Vectorize(function(s, t) if (s == t) NA else length(blk_edges(topo, s, t))))
dimnames(cnt) <- list(source = mods, target = mods); print(cnt)

if (identical(ADD_BLOCKS, "auto"))
  ADD_BLOCKS <- Filter(Negate(is.null), unlist(lapply(mods, function(s) lapply(mods, function(t)
    if (s != t && length(blk_edges(topo, s, t)) == 0) c(s, t))), recursive = FALSE))
fmtb <- function(L) paste(vapply(L, function(b) paste0(b[1], "->", b[2]), ""), collapse = ", ")
cat("\nREMOVE from:", fmtb(REMOVE_BLOCKS), "\nADD to:     ", fmtb(ADD_BLOCKS), "\n")

set.seed(SEED)
rm_pool <- sort(unlist(lapply(REMOVE_BLOCKS, function(b) blk_edges(topo, b[1], b[2]))))
cat(sprintf("%d edges in the REMOVE blocks\n", length(rm_pool)))
add_pool <- do.call(rbind, lapply(ADD_BLOCKS, function(b) {
  s <- intersect(idx[[b[1]]], names(net_team)); t <- intersect(idx[[b[2]]], names(net_team))
  g <- expand.grid(Source = s, Target = t, stringsAsFactors = FALSE)
  g[!paste(g$Source, g$Target) %in% paste(topo$Source, topo$Target), , drop = FALSE]
}))
add_pool$sign <- ifelse(net_team[add_pool$Source] == net_team[add_pool$Target], 1, -1)
cat(sprintf("%d candidate node pairs to add (%d activating, %d inhibiting)\n",
            nrow(add_pool), sum(add_pool$sign > 0), sum(add_pool$sign < 0)))

## ---- random edit sequences ------------------------------------------------------------------------------------
topo$.id <- seq_len(nrow(topo))
set_key <- function(x) paste(sort(x), collapse = ",")
## a random removal ORDER over the edges of the REMOVE blocks, skipping any removal that would leave a node
## edgeless; every prefix of the order is therefore a valid set of removals
draw_removal_order <- function() {
  keep <- topo; out <- integer(0)
  for (i in sample(rm_pool)) {
    left <- keep[keep$.id != i, ]
    s <- topo$Source[i]; t <- topo$Target[i]
    if (!(s %in% c(left$Source, left$Target)) || !(t %in% c(left$Source, left$Target))) next
    keep <- left; out <- c(out, i)
  }
  out
}
draw_addition_order <- function() sample.int(nrow(add_pool))
KMAX <- max(K_LEVELS)
if (nrow(add_pool) < KMAX) stop("only ", nrow(add_pool), " candidate additions; the largest dose is ", KMAX)
if (length(rm_pool) < min(K_LEVELS)) stop("only ", length(rm_pool), " edges in the REMOVE blocks; the smallest dose is ", min(K_LEVELS))

## accept a replicate only if, at every dose, its removal set and its addition set are new
used <- setNames(replicate(length(K_LEVELS), character(0), simplify = FALSE), K_LEVELS)
sig <- function(o, k) paste(set_key(head(o$rm, k)), set_key(head(o$add, k)), sep = "/")
REPS <- list(); tries <- 0
while (length(REPS) < N_NETS && tries < 20000) {
  tries <- tries + 1
  o <- list(rm = draw_removal_order(), add = draw_addition_order())
  sg <- sapply(K_LEVELS, function(k) sig(o, k))
  if (any(mapply(function(sgk, k) sgk %in% used[[as.character(k)]], sg, K_LEVELS))) next
  for (j in seq_along(K_LEVELS)) used[[as.character(K_LEVELS[j])]] <- c(used[[as.character(K_LEVELS[j])]], sg[j])
  REPS[[length(REPS) + 1]] <- o
}
NR <- length(REPS)
RM_MAX <- min(sapply(REPS, function(o) length(o$rm)))
K_RM <- K_LEVELS[K_LEVELS <= RM_MAX]        # doses at which every replicate can remove k edges
cat(sprintf("\nreplicates: %d of %d wanted (%d draws)\n", NR, N_NETS, tries))
cat(sprintf("removal doses reachable by every replicate: %s (pool %d edges; the largest removable set is %d)\n",
            if (length(K_RM)) paste(K_RM, collapse = ", ") else "none", length(rm_pool), RM_MAX))
cat(sprintf("addition doses: %s (pool %d candidate pairs)\n", paste(K_LEVELS, collapse = ", "), nrow(add_pool)))
if (length(K_RM) < length(K_LEVELS))
  cat(sprintf("NOTE: 'lower' and 'dmatch' stop at k = %s; 'higher' goes up to %d.\n",
              if (length(K_RM)) max(K_RM) else "-", KMAX))
if (NR < N_NETS) cat(sprintf("NOTE: only %d replicates could be made with distinct edit sets at every dose.\n", NR))
cat(sprintf("networks to simulate: %d (plus the original)\n", NR * (length(K_LEVELS) + 2 * length(K_RM))))

build <- function(rm_idx, add_idx) {
  e <- topo[setdiff(seq_len(nrow(topo)), rm_idx), setdiff(names(topo), ".id"), drop = FALSE]
  if (length(add_idx)) {
    new <- add_pool[add_idx, c("Source", "Target", "sign"), drop = FALSE]
    new$Type <- ifelse(new$sign > 0, 1L, 2L)
    for (cn in setdiff(names(e), names(new))) new[[cn]] <- NA
    e <- rbind(e, new[, names(e)])
  }
  rownames(e) <- NULL; e
}
describe <- function(rm_idx, add_idx) {
  r <- if (length(rm_idx)) paste(sprintf("%s>%s(%s)", topo$Source[rm_idx], topo$Target[rm_idx],
                                         ifelse(topo$sign[rm_idx] > 0, "+", "-")), collapse = ";") else ""
  a <- if (length(add_idx)) paste(sprintf("%s>%s(%s)", add_pool$Source[add_idx], add_pool$Target[add_idx],
                                          ifelse(add_pool$sign[add_idx] > 0, "+", "-")), collapse = ";") else ""
  c(removed = r, added = a)
}
write_topo <- function(e, name) {
  out <- e[, setdiff(names(e), "sign"), drop = FALSE]
  write.table(out, file.path(topodir, paste0(name, ".topo")), sep = SEP, quote = FALSE, row.names = FALSE)
}

## ---- generate ------------------------------------------------------------------------------------------------
rows <- list()
add_row <- function(kind, k, rep, rm_idx, add_idx) {
  nm <- if (kind == "orig") "Pert_orig" else sprintf("Pert_%s_k%02d_%02d", kind, k, rep)
  e <- build(rm_idx, add_idx)
  if (kind == "orig") file.copy(topo_f, file.path(topodir, paste0(nm, ".topo")), overwrite = TRUE)  # exact copy
  else write_topo(e, nm)
  d <- describe(rm_idx, add_idx)
  rows[[length(rows) + 1]] <<- cbind(data.frame(network = nm, kind = kind, k = k, rep = rep,
                                                n_removed = length(rm_idx), n_added = length(add_idx),
                                                stringsAsFactors = FALSE), metrics_of(e),
                                     data.frame(removed = d[["removed"]], added = d[["added"]]))
}
add_row("orig", 0, 0, integer(0), integer(0))
for (r in seq_len(NR)) for (k in K_LEVELS) {
  o <- REPS[[r]]; ra <- head(o$add, k)
  add_row("higher", k, r, integer(0), ra)
  if (k %in% K_RM) {                    # lower / dmatch need k removable edges
    rr <- head(o$rm, k)
    add_row("lower",  k, r, rr, integer(0))
    add_row("dmatch", k, r, rr, ra)     # paired with lower (k, r) and higher (k, r)
  }
}
man <- do.call(rbind, rows)
write.csv(man, file.path(outdir, "manifest.csv"), row.names = FALSE)

cat("\nrealised strengths, mean over the replicates (orig first):\n")
agg <- aggregate(cbind(edges_total, edges_between, T_net, inter_blocks, inter_abs, intra_blocks) ~ kind + k, data = man, FUN = mean)
agg <- agg[order(match(agg$kind, c("orig", "lower", "higher", "dmatch")), agg$k), ]
agg[, 5:8] <- round(agg[, 5:8], 3)
options(width = 200); print(agg, row.names = FALSE)
cat("\nnetworks per kind: "); print(table(man$kind))

## ---- overview plot: each strength against the number of edits ----------------------------------------------------
KC <- c(lower = "#2a78d6", higher = "#e34948", dmatch = "#1baf7a")
KL <- c(lower = "remove edges", higher = "add edges", dmatch = "density-matched")
o <- man[man$kind == "orig", ]
mets <- c(T_net = "network team strength", inter_blocks = "inter-module strength (team-resolved)",
          inter_abs = "inter-module strength (|block mean|)", intra_blocks = "intra-module strength (team-resolved)",
          edges_between = "between-module edges", edges_total = "total edges")
long <- do.call(rbind, lapply(names(mets), function(m) {
  d <- man[man$kind != "orig", c("kind", "k", "rep")]; d$v <- man[man$kind != "orig", m]
  d$metric <- mets[[m]]; d$ref <- o[[m]]; d }))
long$metric <- factor(long$metric, levels = unname(mets)); long$kind <- factor(KL[long$kind], levels = unname(KL))
sm <- do.call(rbind, lapply(split(long, list(long$metric, long$kind, long$k), drop = TRUE), function(d)
  data.frame(metric = d$metric[1], kind = d$kind[1], k = d$k[1], m = mean(d$v), s = if (nrow(d) > 1) sd(d$v) else 0, ref = d$ref[1])))
P <- ggplot(long, aes(k, v, colour = kind)) +
  geom_hline(data = unique(long[, c("metric", "ref")]), aes(yintercept = ref), linetype = "dashed", colour = "grey45", linewidth = 0.4) +
  geom_point(alpha = 0.35, size = 1.2, position = position_jitter(width = 0.18, height = 0, seed = 1)) +
  geom_errorbar(data = sm, aes(y = m, ymin = m - s, ymax = m + s), width = 0.35, linewidth = 0.5) +
  geom_line(data = sm, aes(y = m), linewidth = 0.8) + geom_point(data = sm, aes(y = m), size = 2.1) +
  facet_wrap(~metric, scales = "free_y", nrow = 2, labeller = label_wrap_gen(26)) +
  scale_x_continuous(breaks = K_LEVELS) +
  scale_colour_manual(values = setNames(unname(KC), unname(KL)), name = NULL) +
  labs(title = sprintf("Perturbed networks of %s against the number of edits", net),
       subtitle = sprintf("%d replicates per kind and dose; lines = mean +/- sd, faint points = single networks, dashed = the original network", NR),
       x = "number of edits k", y = NULL,
       caption = paste(strwrap(sprintf("l_max = %d. Strengths are recomputed from each network's influence matrix. Team-resolved strengths keep the four team sub-blocks separate; the |block mean| version lets coherent couplings cancel. No simulation is involved.", LMAX), 130), collapse = "\n")) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "top", plot.title = element_text(face = "bold"), plot.subtitle = element_text(colour = "#52514e", size = 8.5),
        plot.caption = element_text(colour = "#52514e", size = 7, hjust = 0), panel.grid.minor = element_blank(),
        plot.background = element_rect(fill = "white", colour = NA))
ggsave(file.path(outdir, "design_overview.png"), P, width = 13, height = 6.8, dpi = 300, bg = "white")
cat(sprintf("\nwrote %d topo files (original included) to %s\nmanifest.csv and design_overview.png in %s\n",
            nrow(man), topodir, outdir))