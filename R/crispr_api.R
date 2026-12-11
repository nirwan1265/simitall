#' Simulate a pooled CRISPR screen (guide counts per sample)
#'
#' A pooled screen is a counting experiment: a guide library is delivered into cells (or protoplasts, or plants), a
#' selection runs, and guides are counted by sequencing at each time point. This simulates that count layer: a
#' skewed plasmid library, a bottleneck at delivery (`cells_per_guide`), gene effects that grow with elapsed time,
#' per-guide efficiency, non-targeting controls with no effect, and negative binomial counts at a chosen depth.
#'
#' It does not model the molecular biology: on-target efficiency is a beta draw, not a prediction from the guide
#' sequence; indel outcomes, off-target cutting, PAM/chromatin effects and copy-number cutting toxicity are not
#' simulated (they need the target sequence, which a study design does not carry). The truth file says so
#' (`not_modelled`), so a power number from this simulator is about guides, depth and replicates, not about
#' which guides work.
#'
#' @param n_genes Targeted genes (scaled; genome-wide libraries target ~20,000).
#' @param guides_per_gene Guides per targeted gene.
#' @param n_controls Non-targeting control guides (efficiency fixed at 0).
#' @param conditions Condition labels; the first is the reference.
#' @param design Optional data.frame with `sample`, `condition`, `batch`: one row per screen arm (unit). Without it,
#'   `replicates` arms per condition.
#' @param replicates Arms per condition when `design` is NULL.
#' @param timepoints Sampling times (days); every arm is sampled at each. Effects grow linearly to the last one.
#' @param hit_fraction Share of genes with a fitness effect in every condition (essential / growth genes).
#' @param hit_lfc_mean,hit_lfc_sd Mean and SD of their log2 fold change at the last time point (negative =
#'   dropout).
#' @param condition_hit_fraction Share of genes whose effect differs in each non-reference condition (the
#'   condition-specific hits a treatment screen looks for).
#' @param condition_lfc_mean,condition_lfc_sd Size of those condition-specific log2 changes (sign random).
#' @param efficiency_shape1,efficiency_shape2 Beta distribution of per-guide efficiency (share of the gene effect a
#'   guide achieves).
#' @param library_skew_sdlog Spread of guide abundance in the plasmid library (log scale).
#' @param cells_per_guide Coverage at delivery: guides are sampled Poisson(cells_per_guide x abundance), the
#'   bottleneck every arm goes through.
#' @param library_size_mean Mean reads per sample.
#' @param library_size_sdlog Spread of reads per sample.
#' @param dispersion Negative binomial dispersion of guide counts.
#' @param batch_effect_sd Per-batch log2 noise on guide abundance.
#' @param out_prefix Output prefix; files `<prefix>.guide_counts.tsv`, `.guide_library.tsv`, `.samples.tsv`,
#'   `.gene_truth.tsv`, `.truth.json`.
#' @param seed Random seed.
#' @return A list of the written file paths.
#' @export
simulate_crispr_screen <- function(
    n_genes = 500L,
    guides_per_gene = 4L,
    n_controls = 100L,
    conditions = c("control", "treated"),
    design = NULL,
    replicates = 3L,
    timepoints = c(0, 14),
    hit_fraction = 0.1,
    hit_lfc_mean = -1.5,
    hit_lfc_sd = 0.7,
    condition_hit_fraction = 0.05,
    condition_lfc_mean = 1,
    condition_lfc_sd = 0.4,
    efficiency_shape1 = 4,
    efficiency_shape2 = 1.5,
    library_skew_sdlog = 0.5,
    cells_per_guide = 500,
    library_size_mean = 1e6,
    library_size_sdlog = 0.2,
    dispersion = 0.05,
    batch_effect_sd = 0.1,
    out_prefix = file.path(tempdir(), "crispr"),
    seed = 1L) {
  set.seed(seed)
  n_genes <- as.integer(n_genes); guides_per_gene <- as.integer(guides_per_gene); n_controls <- as.integer(n_controls)
  timepoints <- sort(unique(as.numeric(timepoints)))
  if (n_genes < 1L || guides_per_gene < 1L || n_controls < 0L || !length(timepoints) || max(timepoints) <= 0) {
    stop("need n_genes >= 1, guides_per_gene >= 1, n_controls >= 0 and a time point after 0", call. = FALSE)
  }
  if (is.null(design)) {
    design <- data.frame(sample = paste0(rep(conditions, each = replicates), "_rep", rep(seq_len(replicates), length(conditions))),
                         condition = rep(conditions, each = replicates), batch = paste0("batch_", rep(seq_len(replicates), length(conditions))),
                         stringsAsFactors = FALSE)
  }
  design$batch <- design$batch %||% "batch1"
  conditions <- unique(c(conditions[conditions %in% design$condition], design$condition))
  dir.create(dirname(out_prefix), showWarnings = FALSE, recursive = TRUE)

  # library: guides, their gene, efficiency and plasmid abundance
  genes <- sprintf("gene_%05d", seq_len(n_genes))
  lib <- data.frame(guide_id = c(sprintf("%s_g%d", rep(genes, each = guides_per_gene), rep(seq_len(guides_per_gene), n_genes)),
                                 if (n_controls) sprintf("nontargeting_%04d", seq_len(n_controls))),
                    gene_id = c(rep(genes, each = guides_per_gene), rep("non_targeting", n_controls)),
                    stringsAsFactors = FALSE)
  lib$is_control <- lib$gene_id == "non_targeting"
  lib$efficiency <- ifelse(lib$is_control, 0, stats::rbeta(nrow(lib), efficiency_shape1, efficiency_shape2))
  lib$plasmid_abundance <- stats::rlnorm(nrow(lib), 0, library_skew_sdlog)
  lib$plasmid_abundance <- lib$plasmid_abundance / sum(lib$plasmid_abundance)

  # gene truth: a common fitness effect, and condition-specific changes for every non-reference condition
  common <- stats::setNames(rep(0, n_genes), genes)
  hits <- sample(genes, round(hit_fraction * n_genes))
  if (length(hits)) common[hits] <- stats::rnorm(length(hits), hit_lfc_mean, hit_lfc_sd)
  cond_lfc <- matrix(0, n_genes, length(conditions), dimnames = list(genes, conditions))
  cond_rows <- list()
  for (cond in conditions[-1]) {
    g <- sample(genes, round(condition_hit_fraction * n_genes))
    if (!length(g)) next                                   # condition_hit_fraction = 0: a null screen for this condition
    cond_lfc[g, cond] <- sample(c(-1, 1), length(g), TRUE) * abs(stats::rnorm(length(g), condition_lfc_mean, condition_lfc_sd))
    cond_rows[[cond]] <- data.frame(gene_id = g, condition = cond, effect_log2 = cond_lfc[g, cond], stringsAsFactors = FALSE)
  }
  gene_truth <- data.frame(gene_id = genes, common_lfc = unname(common), is_hit = genes %in% hits, stringsAsFactors = FALSE)
  for (cond in conditions) gene_truth[[paste0("lfc_", cond)]] <- unname(common + cond_lfc[, cond])

  # delivery bottleneck, shared by the arms that come from it (one transduction per arm)
  batches <- unique(design$batch)
  batch_noise <- matrix(stats::rnorm(nrow(lib) * length(batches), 0, batch_effect_sd), nrow(lib), dimnames = list(NULL, batches))
  gi <- match(lib$gene_id, genes)
  gi0 <- ifelse(is.na(gi), 1L, gi)
  samples <- list(); counts <- list()
  for (i in seq_len(nrow(design))) {
    start <- stats::rpois(nrow(lib), cells_per_guide * nrow(lib) * lib$plasmid_abundance)   # cells per guide after delivery
    for (tp in timepoints) {
      frac <- tp / max(timepoints)
      gene_lfc <- unname(common[gi0] + cond_lfc[cbind(gi0, match(design$condition[i], conditions))])
      gene_lfc[lib$is_control] <- 0
      mu_rel <- start * 2^(gene_lfc * lib$efficiency * frac + batch_noise[, design$batch[i]])
      depth <- library_size_mean * exp(stats::rnorm(1, 0, library_size_sdlog))
      mu <- depth * mu_rel / sum(mu_rel)
      sid <- sprintf("%s_t%s", design$sample[i], format(tp))
      counts[[sid]] <- stats::rnbinom(nrow(lib), mu = mu, size = 1 / dispersion)
      samples[[sid]] <- data.frame(sample_id = sid, unit = design$sample[i], condition = design$condition[i], batch = design$batch[i],
                                   timepoint = tp, reads = sum(counts[[sid]]), stringsAsFactors = FALSE)
    }
  }
  cm <- data.frame(guide_id = lib$guide_id, gene_id = lib$gene_id, do.call(cbind, counts), check.names = FALSE)
  sm <- do.call(rbind, samples)

  paths <- list(guide_counts = paste0(out_prefix, ".guide_counts.tsv"), guide_library = paste0(out_prefix, ".guide_library.tsv"),
                samples = paste0(out_prefix, ".samples.tsv"), gene_truth = paste0(out_prefix, ".gene_truth.tsv"),
                condition_truth = paste0(out_prefix, ".condition_truth.tsv"), truth = paste0(out_prefix, ".truth.json"))
  w <- function(x, p) utils::write.table(x, p, sep = "\t", row.names = FALSE, quote = FALSE)
  w(cm, paths$guide_counts); w(lib, paths$guide_library); w(sm, paths$samples); w(gene_truth, paths$gene_truth)
  w(if (length(cond_rows)) do.call(rbind, cond_rows) else data.frame(gene_id = character(), condition = character(), effect_log2 = numeric()),
    paths$condition_truth)
  truth <- list(
    model = "count[guide, sample] ~ NB(mu, 1/dispersion); mu = depth x share; share ~ cells_at_delivery x 2^(gene_lfc[condition] x efficiency x t / t_max + batch)",
    n_genes = n_genes, guides_per_gene = guides_per_gene, n_controls = n_controls, conditions = conditions, reference = conditions[1],
    timepoints = timepoints, n_hits = length(hits),
    n_condition_hits = stats::setNames(as.list(vapply(conditions[-1], function(k) if (is.null(cond_rows[[k]])) 0L else nrow(cond_rows[[k]]), integer(1))), conditions[-1]),
    guide_efficiency = list(distribution = sprintf("beta(%s, %s)", efficiency_shape1, efficiency_shape2),
                            mean = efficiency_shape1 / (efficiency_shape1 + efficiency_shape2),
                            source = "a random draw per guide, not a prediction from the guide sequence (no target sequence in the design)"),
    not_modelled = list(
      on_target_prediction = "sequence-based guide activity (Rule Set 2 / Doench et al. 2016; DeepSpCas9)",
      indel_outcomes = "repair outcomes and in-frame edits (inDelphi, FORECasT)",
      off_target = "off-target cutting (CRISPOR, Cas-OFFinder)",
      chromatin_and_pam = "PAM context, chromatin accessibility",
      copy_number_toxicity = "cutting toxicity in amplified regions (CERES, CRISPRcleanR)",
      moi = "cells with more than one guide (MOI > 1)"),
    files = lapply(paths, basename))
  writeLines(jsonlite::toJSON(truth, auto_unbox = TRUE, pretty = TRUE, null = "null", digits = NA), paths$truth)
  message("simitall: simulated a pooled CRISPR screen: ", nrow(lib), " guides (", n_genes, " genes x ", guides_per_gene,
          " + ", n_controls, " controls), ", nrow(sm), " samples, ", length(hits), " fitness hits")
  invisible(paths)
}
