# SMOKE-TEST VERSION
# Quick bug check only: 2 simulation replicates, 9 permutations,
# probabilities 0 and 0.5, max 2 cores.
# Do NOT use these results in the manuscript.
#
# ======================================================================
# Main-manuscript PERMANOVA simulations
# Reproduces the HMP2 simulations used for Figures 3 and 4.
#
# Run from the root of the permaBrioche repository:
#   Rscript analysis/main_figures.R
#
# Required inputs:
#   analysis/data/d_hmp.Rda       (object `d`)
#   analysis/data/bugs_hmp.Rda    (object `bugs`)
#
# Outputs:
#   analysis/results/permanova_sim_invariant.Rda
#   analysis/results/permanova_sim_variant.Rda
#   analysis/results/plots/invariant_pval_grid.png
#   analysis/results/plots/variant_pval_grid.png
#   analysis/results/sessionInfo.txt
# ======================================================================

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(permabrioche)
  library(vegan)
  library(permute)
  library(foreach)
  library(doParallel)
  library(dplyr)
  library(tidyr)
  library(reshape2)
  library(ggplot2)
  library(cowplot)
})

# ----------------------------------------------------------------------
# Paths and settings
# ----------------------------------------------------------------------

data_dir    <- file.path("analysis", "data")
results_dir <- file.path("analysis", "results")
plots_dir   <- file.path(results_dir, "plots")

dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)

n_iterations    <- 2L
n_permutations  <- 9L
seed_multiplier <- 1000L
probabilities   <- c(0, 0.5)
n_cores         <- min(2L, max(1L, parallel::detectCores() - 1L))

# ----------------------------------------------------------------------
# Load and align HMP2 data
# ----------------------------------------------------------------------

metadata_file  <- file.path(data_dir, "d_hmp.Rda")
abundance_file <- file.path(data_dir, "bugs_hmp.Rda")

if (!file.exists(metadata_file)) stop("Missing: ", metadata_file)
if (!file.exists(abundance_file)) stop("Missing: ", abundance_file)

load(metadata_file)   # expected object: d
load(abundance_file)  # expected object: bugs

if (!exists("d")) stop(metadata_file, " must contain an object named `d`.")
if (!exists("bugs")) stop(abundance_file, " must contain an object named `bugs`.")
if (!all(c("sample", "subject") %in% colnames(d))) {
  stop("`d` must contain columns named `sample` and `subject`.")
}
if (ncol(bugs) < 2L) {
  stop("`bugs` must contain at least two columns.")
}

# Preserve the preprocessing in the original analysis:
# the first column of `bugs` is a non-feature column.
bugs <- bugs[, -1, drop = FALSE]

# Make sample alignment explicit.
rownames(d) <- d$sample
if (!all(d$sample %in% rownames(bugs))) {
  stop("Sample IDs in d$sample do not match rownames(bugs).")
}
bugs <- bugs[d$sample, , drop = FALSE]

stopifnot(identical(rownames(d), rownames(bugs)))
d$subject <- factor(d$subject)

# ----------------------------------------------------------------------
# Shared helpers
# ----------------------------------------------------------------------

remove_tail <- function(x, sep = "_", del = 1L) {
  vapply(
    strsplit(x, split = sep, fixed = TRUE),
    function(z) paste(head(z, -del), collapse = sep),
    character(1)
  )
}

make_sim_grid <- function() {
  sim <- tidyr::crossing(
    iteration = seq_len(n_iterations),
    prob = probabilities
  )
  sim$seed  <- seq_len(nrow(sim)) * seed_multiplier
  sim$index <- seq_len(nrow(sim))
  sim
}

tidy_sim_results <- function(sim_res, sim) {
  out <- as.data.frame(do.call(rbind, sim_res), stringsAsFactors = FALSE)
  stopifnot("index" %in% colnames(out))

  metric_names <- setdiff(colnames(out), "index")
  out$index <- as.integer(out$index)
  out <- merge(out, sim, by = "index")

  out <- reshape2::melt(out, measure.vars = metric_names)
  out$value <- suppressWarnings(as.numeric(out$value))
  out$val_type <- ifelse(grepl("_effect$", out$variable), "effect", "pval")
  out$perm_type <- remove_tail(as.character(out$variable))
  out
}

my_theme <- ggplot2::theme(
  title            = element_text(family = "Helvetica", face = "bold", size = 12),
  axis.text.x      = element_text(family = "Helvetica", size = 10),
  axis.text.y      = element_text(family = "Helvetica", size = 10),
  legend.text      = element_text(family = "Helvetica", size = 10),
  legend.title     = element_text(family = "Helvetica", size = 12),
  axis.title.x     = element_text(family = "Helvetica", size = 12),
  axis.title.y     = element_text(family = "Helvetica", size = 12),
  strip.text       = element_text(family = "Helvetica", face = "bold", size = 10),
  axis.line        = element_line(colour = "black", linewidth = 0.5),
  axis.ticks       = element_line(colour = "black", linewidth = 0.5),
  legend.position  = "none",
  strip.background = element_rect(fill = "lightgray", colour = "black", linewidth = 1)
)

# ======================================================================
# Figure 3: block-invariant covariate
# ======================================================================

run_invariant_once <- function(seed, prob, d, bugs_mat, dist_bugs,
                               n_permutations) {
  set.seed(seed)

  # Construct a subject-level binary covariate from two microbiome clusters.
  bugs_collapsed <- aggregate(
    bugs_mat,
    by = list(subject = d$subject),
    FUN = mean
  )
  rownames(bugs_collapsed) <- bugs_collapsed$subject
  bugs_collapsed$subject <- NULL

  subjects <- rownames(bugs_collapsed)

  kclust <- kmeans(bugs_collapsed, centers = 2, nstart = 50)
  cluster_assignment <- ifelse(
    kclust$cluster == which.min(table(kclust$cluster)),
    0,
    1
  )

  # Corrupt the covariate by flipping subject labels.
  set.seed(seed + 100L)
  flip_subjects <- which(runif(length(cluster_assignment)) < prob)
  cluster_assignment[flip_subjects] <- 1 - cluster_assignment[flip_subjects]

  subject_covariate <- setNames(
    ifelse(cluster_assignment == 0, "a", "b"),
    subjects
  )

  df_sample <- d[, c("sample", "subject"), drop = FALSE]
  df_sample$nonsense_invariant_f <-
    unname(subject_covariate[as.character(df_sample$subject)])
  rownames(df_sample) <- df_sample$sample

  stopifnot(identical(rownames(df_sample), rownames(bugs_mat)))

  # Match the original RNG sequence for the testing stage.
  set.seed(seed)

  # 1. Unrestricted PERMANOVA.
  perm_unadj <- vegan::adonis2(
    bugs_mat ~ nonsense_invariant_f,
    data = df_sample,
    method = "bray",
    permutations = n_permutations
  )

  # 2. permaBrioche between-subject permutation.
  data_perm <- df_sample[, c("subject", "nonsense_invariant_f"), drop = FALSE]

  perm_adj_B <- permabrioche::PERMANOVA_repeat_measures(
    dist_bugs ~ nonsense_invariant_f,
    data = data_perm,
    blocking_variable = "subject",
    permutations = n_permutations,
    na.rm = FALSE
  )

  # 3. Hájek estimator.
  hajek <- permabrioche::hajek_repeat_measures(
    dist_bugs ~ nonsense_invariant_f,
    data = data_perm,
    bugs = bugs_mat,
    blocking_variable = "subject",
    covariate_name = "nonsense_invariant_f",
    permutations = n_permutations,
    split_ratio = 0.5,
    numerical_metadata = NULL,
    method = "bray"
  )

  # 4. Subject fixed-effect formulation.
  perm_adj_v2 <- vegan::adonis2(
    bugs_mat ~ nonsense_invariant_f + subject,
    data = df_sample,
    method = "bray",
    permutations = n_permutations,
    by = "terms"
  )

  # The original script also calculated G1 and G2. They are retained here
  # so the archived result object contains the same method comparisons.
  h1 <- with(
    df_sample,
    permute::how(nperm = n_permutations, blocks = subject)
  )
  perm_adj_G1 <- vegan::adonis2(
    bugs_mat ~ nonsense_invariant_f,
    data = df_sample,
    method = "bray",
    permutations = h1
  )

  h1 <- with(
    df_sample,
    permute::how(nperm = n_permutations, blocks = subject)
  )
  ord <- vegan::rda(
    bugs_mat ~ nonsense_invariant_f + Condition(subject),
    data = df_sample
  )
  perm_adj_G2 <- anova(ord, permutations = h1)

  list(
    unadj_p       = perm_unadj$`Pr(>F)`[1],
    unadj_effect  = perm_unadj$F[1],
    adj_B_p       = perm_adj_B$`Pr(>F)`[1],
    adj_B_effect  = perm_adj_B$F[1],
    hajek_p       = hajek$pval,
    hajek_effect  = hajek$observed,
    adj_v2_p      = perm_adj_v2$`Pr(>F)`[1],
    adj_v2_effect = perm_adj_v2$F[1],
    adj_G1_p      = perm_adj_G1$`Pr(>F)`[1],
    adj_G1_effect = perm_adj_G1$F[1],
    adj_G2_p      = perm_adj_G2$`Pr(>F)`[1],
    adj_G2_effect = perm_adj_G2$F[1]
  )
}

run_invariant_simulation <- function(d, bugs) {
  message("Running invariant-covariate simulation...")

  dist_bugs <- vegan::vegdist(
    bugs,
    method = "bray",
    binary = FALSE,
    diag = FALSE,
    upper = FALSE
  )

  sim <- make_sim_grid()

  cl <- parallel::makeCluster(n_cores, type = "PSOCK")
  on.exit(parallel::stopCluster(cl), add = TRUE)
  doParallel::registerDoParallel(cl)

  sim_res <- foreach::foreach(
    i = seq_len(nrow(sim)),
    .export = c("run_invariant_once", "n_permutations"),
    .packages = c("permabrioche", "vegan", "permute")
  ) %dopar% {
    ans <- run_invariant_once(
      seed = sim$seed[i],
      prob = sim$prob[i],
      d = d,
      bugs_mat = bugs,
      dist_bugs = dist_bugs,
      n_permutations = n_permutations
    )
    ans$index <- sim$index[i]
    unlist(ans)
  }

  parallel::stopCluster(cl)
  on.exit(NULL, add = FALSE)
  foreach::registerDoSEQ()

  df_rs <- tidy_sim_results(sim_res, sim)

  df_rs$perm_type_lab <- factor(
    df_rs$perm_type,
    levels = c("unadj", "adj_v2", "adj_G1", "adj_G2", "adj_B", "hajek"),
    labels = c("Unadjusted", "~Var+Subj", "G1", "G2", "Between block", "Hajek")
  )

  # Figure 3 displays these four methods.
  df_rs <- df_rs[
    df_rs$perm_type_lab %in%
      c("Unadjusted", "~Var+Subj", "Between block", "Hajek"),
    ,
    drop = FALSE
  ]
  df_rs$perm_type_lab <- droplevels(df_rs$perm_type_lab)

  # The original script referred here to df_rs$prob_lab before creating it.
  # Construct the labels directly from the simulation's numeric `prob`.
  corruption_levels <- sort(unique(df_rs$prob), decreasing = TRUE)
  df_rs$prob_lab <- factor(
    paste0("Corruption Prob. = ", df_rs$prob),
    levels = paste0("Corruption Prob. = ", corruption_levels)
  )

  df_rs$line_height <- ifelse(
    df_rs$val_type == "pval",
    n_iterations * 0.05,
    0
  )

  save(
    df_rs,
    file = file.path(results_dir, "permanova_sim_invariant.Rda")
  )

  df_rs
}

plot_invariant_figure <- function(df_rs) {
  df_pval <- df_rs[df_rs$val_type == "pval", , drop = FALSE]
  df_pval$sign_color <- ifelse(df_pval$value < 0.05, "red", "blue")

  p <- ggplot(
    df_pval,
    aes(x = value, fill = sign_color)
  ) +
    geom_histogram(
      breaks = seq(0, 1, by = 0.05),
      color = "black",
      closed = "left"
    ) +
    facet_grid(
      rows = vars(prob_lab),
      cols = vars(perm_type_lab),
      scales = "free_y"
    ) +
    geom_hline(aes(yintercept = line_height), colour = "black") +
    my_theme +
    scale_fill_manual(values = c("red" = "#3ded97", "blue" = "#F8766D")) +
    labs(
      title = "Invariant Metadata",
      x = "P-value",
      y = "Count"
    )

  cowplot::save_plot(
    file.path(plots_dir, "invariant_pval_grid.png"),
    p,
    dpi = 300,
    base_height = nlevels(df_pval$prob_lab) * 2,
    base_width = nlevels(df_pval$perm_type_lab) * 2
  )

  invisible(p)
}

# ======================================================================
# Figure 4: block-variant covariate
# ======================================================================

run_variant_once <- function(seed, prob, d, bugs_mat, n_permutations) {
  set.seed(seed)

  subject_list <- unique(d$subject)

  df_sample <- d[, c("sample", "subject"), drop = FALSE]
  rownames(df_sample) <- df_sample$sample

  # Subject-specific biased coins induce within-subject correlation.
  type <- rbinom(length(subject_list), 1, 0.5)
  type <- ifelse(type == 0, 0.8, 0.2)

  df_sample$nonsense_variant <- NA_real_

  for (i in seq_along(subject_list)) {
    rows <- which(df_sample$subject == subject_list[i])
    df_sample$nonsense_variant[rows] <- rbinom(length(rows), 1, type[i])
  }

  df_sample$nonsense_variant_f <- ifelse(
    df_sample$nonsense_variant == 0,
    "a",
    "b"
  )

  treatment <- df_sample$nonsense_variant

  # Spike a microbiome effect into 10% of taxa.
  highest_effect <- 50
  effect_size <- highest_effect - (highest_effect * 2) * prob

  bugs_spiked <- bugs_mat
  n_taxa <- ncol(bugs_spiked)
  n_spike_taxa <- max(1L, round(0.1 * n_taxa))
  spike_taxa <- sample(colnames(bugs_spiked), n_spike_taxa)

  for (taxon in spike_taxa) {
    bugs_spiked[treatment == 1, taxon] <-
      bugs_spiked[treatment == 1, taxon] * (1 + effect_size)
  }

  # Add subject-level shifts, then renormalize.
  for (i in seq_along(subject_list)) {
    rows <- which(d$subject == subject_list[i])
    shift <- matrix(
      runif(n_taxa, min = 0, max = 0.1),
      nrow = length(rows),
      ncol = n_taxa,
      byrow = TRUE
    )
    bugs_spiked[rows, ] <- bugs_spiked[rows, ] + shift
  }

  bugs_spiked <- sweep(bugs_spiked, 1, rowSums(bugs_spiked), FUN = "/")
  bugs_spiked[bugs_spiked < 0] <- 0

  dist_bugs_spiked <- vegan::vegdist(
    bugs_spiked,
    method = "bray",
    binary = FALSE,
    diag = FALSE,
    upper = FALSE
  )

  stopifnot(identical(rownames(df_sample), rownames(bugs_spiked)))

  # Reset the seed before each method, matching the original variant branch.
  set.seed(seed)
  perm_unadj <- vegan::adonis2(
    bugs_spiked ~ nonsense_variant_f,
    data = df_sample,
    method = "bray",
    permutations = n_permutations
  )

  data_perm <- df_sample[, c("subject", "nonsense_variant_f"), drop = FALSE]

  set.seed(seed)
  perm_adj_B <- permabrioche::PERMANOVA_repeat_measures(
    dist_bugs_spiked ~ nonsense_variant_f,
    data = data_perm,
    blocking_variable = "subject",
    permutations = n_permutations,
    na.rm = FALSE
  )

  set.seed(seed)
  hajek <- permabrioche::hajek_repeat_measures(
    dist_bugs_spiked ~ nonsense_variant_f,
    data = data_perm,
    bugs = bugs_spiked,
    blocking_variable = "subject",
    covariate_name = "nonsense_variant_f",
    permutations = n_permutations,
    split_ratio = 0.5,
    numerical_metadata = NULL,
    method = "bray"
  )

  set.seed(seed)
  perm_adj_v1 <- vegan::adonis2(
    bugs_spiked ~ subject + nonsense_variant_f,
    data = df_sample,
    method = "bray",
    permutations = n_permutations,
    by = "terms"
  )

  set.seed(seed)
  perm_adj_v2 <- vegan::adonis2(
    bugs_spiked ~ nonsense_variant_f + subject,
    data = df_sample,
    method = "bray",
    permutations = n_permutations,
    by = "terms"
  )

  set.seed(seed)
  h1 <- with(
    df_sample,
    permute::how(nperm = n_permutations, blocks = subject)
  )
  perm_adj_G1 <- vegan::adonis2(
    bugs_spiked ~ nonsense_variant_f,
    data = df_sample,
    method = "bray",
    permutations = h1
  )

  set.seed(seed)
  h1 <- with(
    df_sample,
    permute::how(nperm = n_permutations, blocks = subject)
  )
  ord <- vegan::rda(
    bugs_spiked ~ nonsense_variant_f + Condition(subject),
    data = df_sample
  )
  perm_adj_G2 <- anova(ord, permutations = h1)

  list(
    unadj_p       = perm_unadj$`Pr(>F)`[1],
    unadj_effect  = perm_unadj$F[1],
    adj_B_p       = perm_adj_B$`Pr(>F)`[1],
    adj_B_effect  = perm_adj_B$F[1],
    hajek_p       = hajek$pval,
    hajek_effect  = hajek$observed,
    adj_v1_p      = perm_adj_v1$`Pr(>F)`[2],
    adj_v1_effect = perm_adj_v1$F[2],
    adj_v2_p      = perm_adj_v2$`Pr(>F)`[1],
    adj_v2_effect = perm_adj_v2$F[1],
    adj_G1_p      = perm_adj_G1$`Pr(>F)`[1],
    adj_G1_effect = perm_adj_G1$F[1],
    adj_G2_p      = perm_adj_G2$`Pr(>F)`[1],
    adj_G2_effect = perm_adj_G2$F[1]
  )
}

run_variant_simulation <- function(d, bugs) {
  message("Running variant-covariate simulation...")

  sim <- make_sim_grid()

  cl <- parallel::makeCluster(n_cores, type = "PSOCK")
  on.exit(parallel::stopCluster(cl), add = TRUE)
  doParallel::registerDoParallel(cl)

  sim_res <- foreach::foreach(
    i = seq_len(nrow(sim)),
    .export = c("run_variant_once", "n_permutations"),
    .packages = c("permabrioche", "vegan", "permute")
  ) %dopar% {
    ans <- run_variant_once(
      seed = sim$seed[i],
      prob = sim$prob[i],
      d = d,
      bugs_mat = bugs,
      n_permutations = n_permutations
    )
    ans$index <- sim$index[i]
    unlist(ans)
  }

  parallel::stopCluster(cl)
  on.exit(NULL, add = FALSE)
  foreach::registerDoSEQ()

  df_rs <- tidy_sim_results(sim_res, sim)

  df_rs$perm_type_lab <- factor(
    df_rs$perm_type,
    levels = c("unadj", "adj_v2", "adj_v1", "adj_G1", "adj_G2", "adj_B", "hajek"),
    labels = c(
      "Unadjusted",
      "~Var+Subj",
      "~Subj+Var",
      "G1",
      "G2",
      "Within block",
      "Hajek"
    )
  )

  highest_effect <- 50
  effect_sizes <- highest_effect - (highest_effect * 2) * df_rs$prob
  effect_levels <- sort(unique(effect_sizes), decreasing = FALSE)

  df_rs$prob_lab <- factor(
    paste0("Effect Size = ", effect_sizes),
    levels = paste0("Effect Size = ", effect_levels)
  )

  df_rs$line_height <- ifelse(
    df_rs$val_type == "pval",
    n_iterations * 0.05,
    0
  )

  save(
    df_rs,
    file = file.path(results_dir, "permanova_sim_variant.Rda")
  )

  df_rs
}

plot_variant_figure <- function(df_rs) {
  df_pval <- df_rs[df_rs$val_type == "pval", , drop = FALSE]
  df_pval$sign_color <- ifelse(df_pval$value < 0.05, "red", "blue")

  p <- ggplot(
    df_pval,
    aes(x = value, fill = sign_color)
  ) +
    geom_histogram(
      breaks = seq(0, 1, by = 0.05),
      color = "black",
      closed = "left"
    ) +
    facet_grid(
      rows = vars(prob_lab),
      cols = vars(perm_type_lab),
      scales = "free_y"
    ) +
    geom_hline(aes(yintercept = line_height), colour = "black") +
    my_theme +
    scale_fill_manual(values = c("red" = "#3ded97", "blue" = "#F8766D")) +
    labs(
      title = "Variant Metadata",
      x = "P-value",
      y = "Count"
    )

  cowplot::save_plot(
    file.path(plots_dir, "variant_pval_grid.png"),
    p,
    dpi = 300,
    base_height = nlevels(df_pval$prob_lab) * 2,
    base_width = nlevels(df_pval$perm_type_lab) * 2
  )

  invisible(p)
}

# ======================================================================
# Run both main-paper analyses
# ======================================================================

invariant_results <- run_invariant_simulation(d, bugs)
plot_invariant_figure(invariant_results)

variant_results <- run_variant_simulation(d, bugs)
plot_variant_figure(variant_results)

writeLines(
  capture.output(sessionInfo()),
  file.path(results_dir, "sessionInfo.txt")
)

message("Done. Main-figure results are in: ", results_dir)
