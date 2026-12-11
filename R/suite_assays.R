# Assay layer of the Biodes bridge: omics data for every experimental unit of
# the layout. Each library is named by the unit's sample_id, so the data line
# up with sample_metadata_template.tsv. Simulators and their parameters come
# from inst/suite/simulators.tsv and inst/suite/simulator_parameters.tsv.

# Condition term for assays: the first treatment term that is not the genotype
# and not numeric; else the genotype term; else none.
.suite_condition_term <- function(p, geno_term = NA_character_) {
  treat <- setdiff(names(p$role)[p$role == "treatment"], p$numeric)
  other <- setdiff(treat, geno_term)
  if (length(other)) other[1] else if (length(treat)) treat[1] else NA_character_
}

# One row per unit: sample (= sample_id), condition, batch; reference level first.
.suite_unit_design <- function(meta, frame, p, cond_term, extra = character()) {
  blk <- names(p$role)[p$role == "block"][1]
  cond <- if (is.na(cond_term)) factor(rep("all", nrow(meta))) else frame[[cond_term]]
  # uncovered factors (e.g. tissue) also shape the data: the assay condition is their combination
  extra <- setdiff(extra, cond_term)
  if (length(extra)) {
    parts <- c(if (!is.na(cond_term)) list(frame[[cond_term]]), lapply(extra, function(v) frame[[v]]))
    cond <- interaction(parts, sep = ".", lex.order = TRUE, drop = TRUE)
  }
  d <- data.frame(sample = meta$sample_id, condition = as.character(cond),
                  batch = if (!is.na(blk)) paste0("batch_", frame[[blk]]) else "batch1",
                  biological_replicates = 1L, technical_replicates = 1L, stringsAsFactors = FALSE)
  d <- d[order(as.integer(cond)), , drop = FALSE]
  attr(d, "levels") <- levels(droplevels(cond))
  attr(d, "batch_term") <- if (is.na(blk)) NULL else blk
  d
}

.suite_de_truth <- function(path) {
  ct <- utils::read.delim(path, stringsAsFactors = FALSE)
  if (!nrow(ct)) return(list())
  lapply(split(ct, ct$condition), function(x) stats::setNames(as.list(x$effect_log2), x$gene_id))
}

# counts.tsv for the assay that owns it, else <assay>/pseudobulk_counts.tsv (ctx$counts_file).
.suite_write_counts <- function(counts, ctx) {
  path <- ctx$counts_file %||% file.path(ctx$outdir, "counts.tsv")
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  utils::write.table(counts, path, sep = "\t", row.names = FALSE, quote = FALSE)
  path
}

.suite_call <- function(fn, fixed, args) {
  args <- args[setdiff(names(args), names(fixed))]
  suppressMessages(do.call(fn, c(fixed, args)))
}

# Bulk RNA-seq: one biological replicate per unit.
.suite_assay_rnaseq <- function(ctx) {
  d <- .suite_unit_design(ctx$meta, ctx$frame, ctx$p, ctx$cond_term, ctx$uncovered)
  if (is.na(ctx$cond_term) && !length(ctx$uncovered)) stop("RNA-seq simulation needs a treatment term in analysis.model.", call. = FALSE)
  a <- .suite_args("simulate_rnaseq_experiment", ctx$spec, ctx$params)
  tmp <- tempfile("simitall_counts_"); on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  res <- .suite_call(simulate_rnaseq_experiment,
                     list(out_prefix = file.path(tmp, "x"), replicate_mode = "biological", design = d, seed = ctx$seed), a$args)
  counts <- utils::read.delim(res$counts, check.names = FALSE)
  sm <- utils::read.delim(res$sample_metadata, stringsAsFactors = FALSE)
  names(counts)[-1] <- sm$sample[match(names(counts)[-1], sm$library_id)]
  counts <- counts[, c("gene_id", ctx$meta$sample_id)]
  path <- .suite_write_counts(counts, ctx)
  # hidden factors (n_latent > 0): scores per unit and loadings per gene, so genes they move can be told from planted ones
  n_lat <- as.integer(a$args$n_latent %||% 2L)
  latent <- list(n_latent = n_lat, latent_effect_sd = a$args$latent_effect_sd %||% 0.2)
  if (n_lat > 0) {
    ldir <- file.path(ctx$outdir, "rnaseq"); dir.create(ldir, showWarnings = FALSE)
    sc <- utils::read.delim(res$latent_scores, check.names = FALSE)
    bio <- names(sc)[-1]
    unit <- sm$sample[match(bio, sm$biological_id)]
    sc <- data.frame(sample_id = unit, t(as.matrix(sc[, -1, drop = FALSE])), check.names = FALSE, row.names = NULL)
    names(sc)[-1] <- utils::read.delim(res$latent_scores)[[1]]
    utils::write.table(sc, file.path(ldir, "latent_scores.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
    file.copy(res$latent_loadings, file.path(ldir, "latent_loadings.tsv"), overwrite = TRUE)
    latent <- c(latent, list(scores = "rnaseq/latent_scores.tsv", loadings = "rnaseq/latent_loadings.tsv",
      note = "log2 expression += loadings %*% scores; genes with large loadings change with the scores, not with the design"))
  }
  list(paths = c(counts = path), args = a,
       counts_truth = list(n_genes = nrow(counts), condition_term = ctx$cond_term, batch_term = attr(d, "batch_term"),
                           reference = attr(d, "levels")[1], de_fraction = a$args$condition_effect_fraction,
                           de_log2fc_sd = a$args$condition_effect_sd, batch_effect_sd = a$args$batch_effect_sd,
                           hidden_factors = latent, de_genes = .suite_de_truth(res$condition_truth)),
       truth = list(depth = .suite_depth("assay_rnaseq", ctx$spec, mean(colSums(as.matrix(counts[, -1, drop = FALSE]))), "reads (counts) per library")))
}

# eQTL: each unit carries its line's genotypes; cis/trans eQTL plus treatment effects.
.suite_assay_eqtl <- function(ctx) {
  if (is.null(ctx$genetics)) stop("eQTL simulation needs the genetics layer (a genotype factor in the design).", call. = FALSE)
  d <- .suite_unit_design(ctx$meta, ctx$frame, ctx$p, ctx$cond_term, ctx$uncovered)
  line_of <- as.character(ctx$frame[[ctx$geno_term]])[match(d$sample, ctx$meta$sample_id)]
  dos <- ctx$genetics$dosage[, line_of, drop = FALSE]
  colnames(dos) <- d$sample
  edir <- file.path(ctx$outdir, "eqtl"); dir.create(edir, showWarnings = FALSE)
  uvcf <- .suite_write_vcf(dos, ctx$genetics$variants, file.path(edir, "unit_genotypes.vcf"), "simitall unit genotypes (each unit = its line)")
  a <- .suite_args("simulate_rnaseq_from_gwas", ctx$spec, ctx$params)
  sm <- d[, c("sample", "condition", "batch")]
  sm$line <- line_of
  res <- .suite_call(simulate_rnaseq_from_gwas,
                     list(genotype_file = uvcf, out_prefix = file.path(edir, "eqtl"), sample_metadata = sm,
                          condition_levels = attr(d, "levels"), batch_levels = unique(d$batch), seed = ctx$seed), a$args)
  counts <- utils::read.delim(res$counts, check.names = FALSE)
  counts <- counts[, c("gene_id", ctx$meta$sample_id)]
  path <- .suite_write_counts(counts, ctx)
  et <- utils::read.delim(res$eqtl_truth, stringsAsFactors = FALSE)
  list(paths = c(counts = path, eqtl_truth = res$eqtl_truth, unit_genotypes = uvcf), args = a,
       counts_truth = list(n_genes = nrow(counts), condition_term = ctx$cond_term, batch_term = attr(d, "batch_term"),
                           reference = attr(d, "levels")[1], de_genes = .suite_de_truth(res$condition_truth)),
       truth = list(n_eqtl = nrow(et), n_cis = sum(et$type == "cis"), n_trans = sum(et$type == "trans"),
                    eqtl_truth = "eqtl/eqtl.eqtl_truth.tsv",
                    depth = .suite_depth("assay_eqtl", ctx$spec, mean(colSums(as.matrix(counts[, -1, drop = FALSE]))), "reads (counts) per library")))
}

# Single-cell RNA-seq: cells per unit; counts.tsv = pseudobulk (sum over cells) per unit.
.suite_assay_single_cell <- function(ctx) {
  d <- .suite_unit_design(ctx$meta, ctx$frame, ctx$p, ctx$cond_term, ctx$uncovered)
  a <- .suite_args("simulate_scrnaseq_experiment", ctx$spec, ctx$params)
  sdir <- file.path(ctx$outdir, "single_cell"); dir.create(sdir, showWarnings = FALSE)
  res <- .suite_call(simulate_scrnaseq_experiment,
                     list(out_prefix = file.path(sdir, "sc"), replicate_mode = "biological", design = d, seed = ctx$seed), a$args)
  pb <- utils::read.delim(res$pseudobulk_counts, check.names = FALSE)
  pm <- utils::read.delim(res$pseudobulk_metadata, stringsAsFactors = FALSE)
  unit <- pm$sample[match(names(pb)[-1], pm$pseudobulk_id)]
  m <- as.matrix(pb[, -1, drop = FALSE])
  summed <- t(rowsum(t(m), unit))
  counts <- data.frame(gene_id = pb$gene_id, summed[, ctx$meta$sample_id, drop = FALSE], check.names = FALSE)
  path <- .suite_write_counts(counts, ctx)
  cells <- utils::read.delim(res$cell_metadata, stringsAsFactors = FALSE)
  list(paths = c(counts = path, cell_metadata = res$cell_metadata, matrix = res$matrix, marker_truth = res$marker_truth), args = a,
       counts_truth = list(n_genes = nrow(counts), condition_term = ctx$cond_term, batch_term = attr(d, "batch_term"),
                           reference = attr(d, "levels")[1], pseudobulk = "sum of cells per unit",
                           hidden_factors = list(n_latent = as.integer(a$args$n_latent %||% 2L), latent_effect_sd = a$args$latent_effect_sd %||% 0.25,
                                                 level = "cell", scores = "single_cell/sc.latent_scores.tsv", loadings = "single_cell/sc.latent_loadings.tsv"),
                           de_genes = .suite_de_truth(res$condition_truth)),
       truth = list(n_cells = nrow(cells), cell_types = as.list(table(cells$cell_type)),
                    marker_truth = "single_cell/sc.marker_truth.tsv", cell_metadata = "single_cell/sc.cell_metadata.tsv",
                    depth = .suite_depth("assay_single_cell", ctx$spec, mean(colSums(as.matrix(counts[, -1, drop = FALSE]))),
                                         "molecules per unit (all its cells summed)")))
}

.suite_peak_genome <- function(ctx, dir) {
  a <- .suite_args("suite_peak_genome", ctx$spec, ctx$params)$args
  .simitall_simulate_peak_genome(file.path(dir, "genome.fa"), file.path(dir, "genome.gff3"),
                                 n_chromosomes = 1L, chromosome_names = "chr1",
                                 chromosome_length = as.integer(a$chromosome_length), n_genes = as.integer(a$n_genes),
                                 seed = ctx$seed)
}

# ChIP-seq: one ChIP library (plus input) per unit.
.suite_assay_chip_seq <- function(ctx) {
  d <- .suite_unit_design(ctx$meta, ctx$frame, ctx$p, ctx$cond_term, ctx$uncovered)
  cdir <- file.path(ctx$outdir, "chipseq"); dir.create(cdir, showWarnings = FALSE)
  g <- .suite_peak_genome(ctx, cdir)
  a <- .suite_goal_log2(.suite_chip_target(.suite_args("simulate_chipseq", ctx$spec, ctx$params), ctx$spec), "differential_effect_log2", ctx)
  a <- .suite_chip_fit_peaks(a, sum(nchar(.simitall_chip_read_fasta(g$fasta))))
  # input depth = input_depth_ratio x ChIP reads (Landt et al. 2012: at least equal to the ChIP depth)
  cargs <- a$args[setdiff(names(a$args), "input_depth_ratio")]
  cargs$input_reads <- as.integer(round(as.numeric(a$args$input_depth_ratio %||% 1) * as.numeric(a$args$n_reads %||% 100000)))
  # an interaction / time-course / trend goal: a share of peaks follows its pattern per unit
  if (!is.null(ctx$goal)) {
    cargs$goal_pattern <- ctx$goal$pattern
    cargs$goal_fraction <- ctx$goal$args$fraction; cargs$goal_log2fc <- ctx$goal$args$log2fc; cargs$goal_log2fc_sd <- ctx$goal$args$log2fc_sd
  }
  res <- .suite_call(simulate_chipseq,
                     list(genome_fa = g$fasta, out_prefix = file.path(cdir, "chip"), annotation_gff3 = g$gff3,
                          conditions = attr(d, "levels"), design = d, seed = ctx$seed), cargs)
  pk <- utils::read.delim(res$peaks, stringsAsFactors = FALSE)
  dt <- utils::read.delim(res$differential_truth, stringsAsFactors = FALSE)
  # library -> unit table with the inputs as their own rows (a shared per-condition input maps to each unit of it),
  # for Bioana's input-aware routes; total reads per library are in chip.qc.tsv
  sm <- utils::read.delim(res$sample_metadata, stringsAsFactors = FALSE)
  qc <- utils::read.delim(res$qc, stringsAsFactors = FALSE)
  ip <- data.frame(library_id = sm$library_id, sample_id = sm$sample, condition = sm$condition, assay = "chip", stringsAsFactors = FALSE)
  shared <- identical(a$args$input_design, "per_condition")
  inp <- data.frame(library_id = if (shared) paste0(sm$condition, "_input") else sm$library_id, sample_id = sm$sample,
                    condition = sm$condition, assay = "input", stringsAsFactors = FALSE)
  inp <- inp[inp$library_id %in% qc$library_id[qc$assay == "input"], , drop = FALSE]
  libs <- rbind(ip, inp)
  lp <- file.path(cdir, "chip.libraries.tsv")
  utils::write.table(libs, lp, sep = "\t", row.names = FALSE, quote = FALSE)
  res$libraries <- lp
  list(paths = unlist(res), args = a,
       truth = list(n_peaks = nrow(pk), n_differential = nrow(dt), condition_term = ctx$cond_term,
                    reference = attr(d, "levels")[1], peaks = "chipseq/chip.truth_peaks.tsv",
                    differential = "chipseq/chip.differential_binding_truth.tsv",
                    goal_truth = if (!is.null(res$goal_truth)) "chipseq/chip.goal_truth.tsv",
                    libraries = "chipseq/chip.libraries.tsv", library_sizes = "chipseq/chip.qc.tsv",
                    assay_type = a$args$assay_type, histone_mark = if (identical(a$args$assay_type, "histone")) a$args$histone_mark,
                    spike_in_fraction = as.numeric(a$args$spike_in_fraction %||% 0),
                    inputs = list(design = a$args$input_design %||% "per_library", reads_per_input = cargs$input_reads,
                                  depth_ratio = as.numeric(a$args$input_depth_ratio %||% 1)),
                    depth = .suite_depth("assay_chip_seq", ctx$spec, as.numeric(a$args$n_reads), "ChIP reads per library",
                                         genome_bp = .suite_args("suite_peak_genome", ctx$spec, ctx$params)$args$chromosome_length),
                    library_to_unit = "chipseq/chip.sample_metadata.tsv (column sample = sample_id)"))
}

# ATAC-seq: simulate_atacseq() takes replicates per condition; libraries are mapped to units in order.
.suite_assay_atac_seq <- function(ctx) {
  d <- .suite_unit_design(ctx$meta, ctx$frame, ctx$p, ctx$cond_term, ctx$uncovered)
  adir <- file.path(ctx$outdir, "atacseq"); dir.create(adir, showWarnings = FALSE)
  g <- .suite_peak_genome(ctx, adir)
  a <- .suite_goal_log2(.suite_args("simulate_atacseq", ctx$spec, ctx$params), "differential_effect_log2", ctx)
  lev <- attr(d, "levels")
  per <- table(factor(d$condition, levels = lev))
  res <- .suite_call(simulate_atacseq,
                     list(genome_fa = g$fasta, out_prefix = file.path(adir, "atac"), annotation_gff3 = g$gff3,
                          conditions = lev, biological_replicates = as.integer(max(per)), seed = ctx$seed), a$args)
  lib <- utils::read.delim(res$sample_metadata, stringsAsFactors = FALSE)
  lib$sample_id <- NA_character_
  for (l in lev) {
    u <- d$sample[d$condition == l]
    i <- which(lib$condition == l)
    lib$sample_id[i[seq_along(u)]] <- u
  }
  mp <- file.path(adir, "library_to_unit.tsv")
  utils::write.table(lib, mp, sep = "\t", row.names = FALSE, quote = FALSE, na = "")
  pk <- utils::read.delim(res$peaks, stringsAsFactors = FALSE)
  dt <- utils::read.delim(res$differential_truth, stringsAsFactors = FALSE)
  list(paths = c(unlist(res), library_to_unit = mp), args = a,
       truth = list(n_peaks = nrow(pk), n_differential = nrow(dt), condition_term = ctx$cond_term,
                    reference = lev[1], peaks = "atacseq/atac.truth_peaks.tsv",
                    differential = "atacseq/atac.differential_accessibility_truth.tsv",
                    library_to_unit = "atacseq/library_to_unit.tsv",
                    unused_libraries = sum(is.na(lib$sample_id)),
                    depth = .suite_depth("assay_atac_seq", ctx$spec, as.numeric(a$args$n_reads), "reads per library",
                                         genome_bp = .suite_args("suite_peak_genome", ctx$spec, ctx$params)$args$chromosome_length)))
}

# Pooled CRISPR screen: each unit is one screen arm (one delivery of the library), sampled at every time point.
.suite_assay_crispr_screen <- function(ctx) {
  d <- .suite_unit_design(ctx$meta, ctx$frame, ctx$p, ctx$cond_term, ctx$uncovered)
  cdir <- file.path(ctx$outdir, "crispr_screen"); dir.create(cdir, showWarnings = FALSE)
  a <- .suite_args("simulate_crispr_screen", ctx$spec, ctx$params)
  res <- .suite_call(simulate_crispr_screen, list(conditions = attr(d, "levels"), design = d[, c("sample", "condition", "batch")],
                                                  out_prefix = file.path(cdir, "crispr"), seed = ctx$seed), a$args)
  tr <- jsonlite::read_json(res$truth)
  rel <- function(f) sub(paste0("^", ctx$outdir, "/"), "", f)
  sm <- utils::read.delim(res$samples, stringsAsFactors = FALSE)
  list(paths = unlist(res), args = a,
       truth = list(condition_term = ctx$cond_term, reference = attr(d, "levels")[1],
                    n_guides = tr$n_genes * tr$guides_per_gene + tr$n_controls, n_genes = tr$n_genes, guides_per_gene = tr$guides_per_gene,
                    n_controls = tr$n_controls, timepoints = unlist(tr$timepoints), n_hits = tr$n_hits,
                    guide_counts = rel(res$guide_counts), guide_library = rel(res$guide_library), samples = rel(res$samples),
                    gene_truth = rel(res$gene_truth), condition_truth = rel(res$condition_truth), truth_json = rel(res$truth),
                    guide_efficiency = tr$guide_efficiency, not_modelled = tr$not_modelled,
                    depth = c(.suite_depth("assay_crispr_screen", ctx$spec, mean(sm$reads), "reads per sample"),
                              list(reads_per_guide = round(mean(sm$reads) / (tr$n_genes * tr$guides_per_gene + tr$n_controls))))))
}

.suite_assay_runner <- function(simulator) {
  switch(simulator,
         simulate_rnaseq_experiment = .suite_assay_rnaseq,
         simulate_rnaseq_from_gwas = .suite_assay_eqtl,
         simulate_scrnaseq_experiment = .suite_assay_single_cell,
         simulate_chipseq = .suite_assay_chip_seq,
         simulate_atacseq = .suite_assay_atac_seq,
         methylation_simulator = .suite_assay_methylation,
         simulate_merip = .suite_assay_m6a,
         simulate_crispr_screen = .suite_assay_crispr_screen,
         small_rnaseq_template = function(ctx) .suite_assay_template(ctx, "small_rnaseq", c("small_rnaseq", "mirna_seq", "srna_seq")),
         microbiome_template = function(ctx) .suite_assay_template(ctx, "microbiome", c("amplicon", "16s", "its", "amplicon_16s", "metagenomics", "microbiome")),
         stop("No runner for simulator ", simulator, call. = FALSE))
}

# Kingdom of the study organism (inst/suite/templates.json): from the genus, else from the system; character(0) if unknown.
.suite_kingdom <- function(spec) {
  rules <- .suite_rules("templates")
  genus <- sub(" .*", "", tolower(trimws(paste(unlist(spec$organism), collapse = " "))))
  k <- names(Filter(function(g) genus %in% g, rules$kingdom_by_genus))
  if (!length(k)) k <- names(Filter(function(s) any(.suite_norm(spec$system) %in% s), rules$kingdom_by_system))
  k
}

# Template for a count assay: same species, else same kingdom (inst/suite/templates.json), else NULL.
.suite_pick_template <- function(assay_values, spec, user = NULL, kind = "counts") {
  tab <- simitall_templates()
  if (!is.null(user) && nzchar(user)) {
    if (!user %in% tab$id) stop("Unknown template '", user, "'. See simitall_templates().", call. = FALSE)
    return(list(id = user, why = "chosen in params"))
  }
  ok <- tab$kind == kind & vapply(strsplit(tab$assays, "|", fixed = TRUE), function(a) any(assay_values %in% a), logical(1))
  tab <- tab[ok, , drop = FALSE]
  if (!nrow(tab)) return(NULL)
  org <- tolower(trimws(paste(unlist(spec$organism), collapse = " ")))
  same <- tab[nzchar(org) & tolower(tab$organism) == org, , drop = FALSE]
  if (nrow(same)) return(list(id = same$id[1], why = sprintf("same species (%s)", spec$organism)))
  kingdom <- .suite_kingdom(spec)
  if (length(kingdom)) {
    k <- tab[tab$kingdom == kingdom[1], , drop = FALSE]
    if (nrow(k)) return(list(id = k$id[1], why = sprintf("nearest template: same kingdom (%s); no %s template", kingdom[1], if (nzchar(org)) spec$organism else "species-specific")))
  }
  NULL
}

# Count assays simulated from a reference template (small RNA-seq, 16S/ITS microbiome), with a
# native negative-binomial fallback where templates.json names one.
.suite_assay_template <- function(ctx, kind, assay_values) {
  d <- .suite_unit_design(ctx$meta, ctx$frame, ctx$p, ctx$cond_term, ctx$uncovered)
  a <- .suite_args("simulate_counts_from_template", ctx$spec, ctx$params)
  pick <- .suite_pick_template(assay_values, ctx$spec, a$args$template)
  odir <- file.path(ctx$outdir, kind); dir.create(odir, showWarnings = FALSE)
  if (is.null(pick)) {
    fb <- .suite_rules("templates")$native_fallback[[kind]]
    if (is.null(fb)) stop(sprintf("No %s template fits organism '%s' and there is no native fallback.", kind, ctx$spec$organism %||% "?"), call. = FALSE)
    na <- .suite_args(fb, ctx$spec, ctx$params)
    na$args$n_genes <- a$args$n_features_native %||% na$args$n_genes
    res <- .suite_call(get(fb, envir = asNamespace("simitall")),
                       list(out_prefix = file.path(odir, kind), replicate_mode = "biological", design = d, seed = ctx$seed),
                       na$args[setdiff(names(na$args), c("n_features_native", "library_depth"))])
    counts <- utils::read.delim(res$counts, check.names = FALSE)
    sm <- utils::read.delim(res$sample_metadata, stringsAsFactors = FALSE)
    names(counts)[-1] <- sm$sample[match(names(counts)[-1], sm$library_id)]
    tinfo <- list(template = NULL, mode = "native_negative_binomial",
                  why = sprintf("no %s template for organism '%s' (simitall_templates()); native negative binomial", kind, ctx$spec$organism %||% "?"))
    ct <- res$condition_truth
  } else {
    targs <- a$args[setdiff(names(a$args), c("template", "n_features_native", "library_depth"))]
    res <- .suite_call(simulate_counts_from_template,
                       list(template = pick$id, design = d, out_prefix = file.path(odir, kind), seed = ctx$seed), targs)
    counts <- utils::read.delim(res$counts, check.names = FALSE)
    tinfo <- c(res$truth[setdiff(names(res$truth), "template_sample_per_unit")], list(why = pick$why))
    ct <- res$condition_truth
  }
  counts <- counts[, c("gene_id", ctx$meta$sample_id)]
  path <- .suite_write_counts(counts, ctx)
  list(paths = c(counts = path, condition_truth = ct), args = a,
       counts_truth = list(n_genes = nrow(counts), condition_term = ctx$cond_term, batch_term = attr(d, "batch_term"),
                           reference = attr(d, "levels")[1], feature_type = kind, de_genes = .suite_de_truth(ct)),
       truth = c(list(template_choice = tinfo), list(condition_truth = sub(paste0("^", ctx$outdir, "/"), "", ct),
                 depth = .suite_depth(paste0("assay_", kind), ctx$spec, mean(colSums(as.matrix(counts[, -1, drop = FALSE]))), "reads (counts) per library"))))
}

# DNA methylation: real template of the same species / kingdom (methylation_counts), else native CG/CHG/CHH
# regions for the organism's kingdom; beta values when the platform is an array.
.suite_assay_methylation <- function(ctx) {
  d0 <- .suite_unit_design(ctx$meta, ctx$frame, ctx$p, ctx$cond_term, ctx$uncovered)
  d <- d0[match(ctx$meta$sample_id, d0$sample), , drop = FALSE]          # files in layout order
  attr(d, "levels") <- attr(d0, "levels"); attr(d, "batch_term") <- attr(d0, "batch_term")
  a <- .suite_args("simulate_methylation", ctx$spec, ctx$params)
  if ("methylation_array" %in% .suite_norm(ctx$spec$assays) && !identical(unname(a$source["platform"]), "from params")) a$args$platform <- "array"
  array <- identical(a$args$platform, "array")
  pick <- .suite_pick_template(if (array) "methylation_array" else c("methylation", "wgbs", "rrbs", "bisulfite_seq"),
                               ctx$spec, a$args$template, kind = if (array) "beta" else "methylation_counts")
  kingdom <- .suite_kingdom(ctx$spec)
  if (array && is.null(pick)) stop("No methylation-array template fits this organism.", call. = FALSE)
  odir <- file.path(ctx$outdir, "methylation"); dir.create(odir, showWarnings = FALSE)
  args <- a$args[setdiff(names(a$args), c("platform", "template"))]
  if (!is.null(args$dmr_contexts) && is.character(args$dmr_contexts)) args$dmr_contexts <- strsplit(args$dmr_contexts, "[, ]+")[[1]]
  fixed <- list(design = d, out_prefix = file.path(odir, "methylation"), seed = ctx$seed)
  if (!is.null(pick)) {
    fixed$template <- pick$id; fixed$engine <- if (array) "array" else "template"
    why <- pick$why
  } else {
    fixed$engine <- "native"; fixed$kingdom <- if (length(kingdom)) kingdom[1] else "animal"
    why <- sprintf("no %s methylation template for '%s': native %s preset%s", if (array) "array" else "sequencing", ctx$spec$organism %||% "?",
                   fixed$kingdom, if (!length(kingdom)) " (kingdom unknown, animal assumed)" else "")
  }
  res <- .suite_call(simulate_methylation, fixed, args)
  rel <- function(x) sub(paste0("^", ctx$outdir, "/"), "", x)
  list(paths = unlist(res[setdiff(names(res), "truth")]), args = a,
       truth = c(res$truth, list(why = why, dmr_truth = rel(res$dmr_truth),
                                 depth = c(.suite_depth("assay_methylation", ctx$spec, NA_real_, "reads per library"),
                                           list(simulated_mean_coverage = res$truth$mean_coverage %||% a$args$mean_coverage,
                                                coverage_note = "simulated as reads per cytosine; Ziller et al. 2015 recommend 5-15x per sample with >= 2 replicates")),
                                 files = lapply(res[setdiff(names(res), c("truth", "dmr_truth"))], rel))))
}

# m6A MeRIP-seq: IP and input counts per window for each unit (simulate_merip()).
# Expression levels come from an RNA-seq template of the same species only (gene ids must fit the organism).
.suite_assay_m6a <- function(ctx) {
  d0 <- .suite_unit_design(ctx$meta, ctx$frame, ctx$p, ctx$cond_term, ctx$uncovered)
  d <- d0[match(ctx$meta$sample_id, d0$sample), , drop = FALSE]
  attr(d, "levels") <- attr(d0, "levels"); attr(d, "batch_term") <- attr(d0, "batch_term")
  a <- .suite_args("simulate_merip", ctx$spec, ctx$params)
  pick <- .suite_pick_template(c("rnaseq", "rna_seq"), ctx$spec, a$args$template, kind = "counts")
  if (!is.null(pick) && !grepl("^(same species|chosen)", pick$why)) pick <- NULL
  odir <- file.path(ctx$outdir, "m6a"); dir.create(odir, showWarnings = FALSE)
  fixed <- list(design = d, out_prefix = file.path(odir, "m6a"), seed = ctx$seed, template = pick$id)
  why <- if (!is.null(pick)) paste("expression from template", pick$id, "-", pick$why) else
    sprintf("no RNA-seq template for '%s': native log-normal expression", ctx$spec$organism %||% "?")
  res <- .suite_call(simulate_merip, fixed, a$args[setdiff(names(a$args), "template")])
  rel <- function(x) sub(paste0("^", ctx$outdir, "/"), "", x)
  list(paths = unlist(res[setdiff(names(res), "truth")]), args = a,
       truth = c(res$truth, list(why = why, files = lapply(res[setdiff(names(res), "truth")], rel),
                                 depth = .suite_depth("assay_m6a", ctx$spec,
                                                      tryCatch(mean(colSums(as.matrix(utils::read.delim(res$input, check.names = FALSE)[, -1, drop = FALSE]))), error = function(e) NA_real_),
                                                      "input reads per library (in the simulated windows)"))))
}

# Biodes goal_effect stated on log2 for a treatment_effect goal: the assay's differential effect follows it.
.suite_goal_log2 <- function(a, arg, ctx) {
  v <- ctx$goal_log2
  if (is.null(v) || identical(unname(a$source[arg]), "from params")) return(a)
  a$args[[arg]] <- abs(as.numeric(v)); a$source[[arg]] <- ctx$goal_log2_source
  a
}

# Sequencing depth of an assay next to the real median for the organism and technique (inst/suite/real_depth.tsv,
# from Biodes' published-practice archive of SRA runs). Simulated libraries are smaller for speed; the scale factor
# says by how much. For ChIP/ATAC the synthetic genome is scaled too (genome_bp), so reads per kb are compared.
.suite_depth <- function(route, spec, simulated, what, genome_bp = NULL) {
  tech <- c(assay_chip_seq = "ChIP-seq", assay_atac_seq = "ATAC-seq", assay_rnaseq = "Bulk RNA-seq", assay_eqtl = "Bulk RNA-seq",
            assay_single_cell = "scRNA/snRNA-seq", assay_small_rnaseq = "small RNA-seq", assay_methylation = "Bisulfite / methylome",
            assay_m6a = "m6A / MeRIP-seq", assay_microbiome = "Amplicon", assay_crispr_screen = "CRISPR screen")[[route]]
  tab <- .suite_tsv("real_depth")
  org <- trimws(paste(unlist(spec$organism), collapse = " "))
  r <- tab[tab$technique == tech & tolower(tab$organism) == tolower(org), , drop = FALSE]
  real <- if (nrow(r)) as.numeric(r$mreads_median[1]) * 1e6 else NA_real_
  out <- list(technique = tech, simulated = if (is.finite(simulated)) round(simulated) else NULL, simulated_unit = what,
              real_median_reads_per_library = if (is.finite(real)) real,
              real_iqr_reads = if (nrow(r)) c(as.numeric(r$mreads_q25[1]), as.numeric(r$mreads_q75[1])) * 1e6,
              real_n_designs = if (nrow(r)) as.integer(r$n_designed[1]),
              organism = if (nzchar(org)) org,
              scale_factor = if (is.finite(real) && is.finite(simulated) && simulated > 0) signif(real / simulated, 3),
              source = sprintf("Biodes published-practice archive (SRA runs, %s %s; inst/suite/real_depth.tsv)", org, tech))
  if (!nrow(r)) out$note <- sprintf("no %s depth for '%s' in the archive", tech, org)
  else if (!is.null(out$scale_factor) && out$scale_factor > 1)
    out$note <- sprintf("scaled for speed: real libraries are %sx larger", format(out$scale_factor))
  if (!is.null(genome_bp)) {
    out$simulated_genome_bp <- as.numeric(genome_bp)
    out$simulated_reads_per_kb <- signif(simulated / (as.numeric(genome_bp) / 1000), 3)
    out$note <- paste0(out$note %||% "", "; the synthetic genome is scaled too, compare simulated_reads_per_kb with real reads / genome size")
  }
  out[!vapply(out, is.null, logical(1))]
}

# ChIP target from the question: a named histone mark (H3K27ac, H3K4me3, ...) or the word histone makes it a
# histone ChIP; otherwise the registry's assay_type (TF). params win.
.suite_chip_target <- function(a, spec) {
  if (identical(unname(a$source["assay_type"]), "from params")) return(a)
  q <- paste(c(unlist(spec$question), unlist(spec$assays), unlist(spec$primary_outcome)), collapse = " ")
  mk <- regmatches(q, regexpr("\\bH(2A|2B|3|4)(\\.[0-9])?K[0-9]+(me[1-3]|ac|ub[0-9]?|cr)\\b", q, ignore.case = TRUE, perl = TRUE))
  src <- "from the text (study_spec field question)"
  if (length(mk)) {
    mark <- sub("^h", "H", sub("k", "K", tolower(mk), fixed = TRUE))
    a$args$assay_type <- "histone"; a$source[["assay_type"]] <- src
    if (!identical(unname(a$source["histone_mark"]), "from params")) {
      known <- c("H3K4me3", "H3K27ac", "H3K27me3", "H3K36me3")
      hit <- known[tolower(known) == tolower(mark)]
      if (length(hit)) { a$args$histone_mark <- hit; a$source[["histone_mark"]] <- src }
      else a$source[["histone_mark"]] <- sprintf("default (the question names %s, which has no preset: one of %s)", mk, paste(known, collapse = ", "))
    }
  } else if (grepl("\\bhistone", q, ignore.case = TRUE)) {
    a$args$assay_type <- "histone"; a$source[["assay_type"]] <- src
  }
  # a TF or nucleosome ChIP has no histone mark: leave it out so the parameters do not suggest one
  if (!identical(a$args$assay_type, "histone")) { a$args$histone_mark <- NULL; a$source <- a$source[names(a$source) != "histone_mark"] }
  a
}

# Broad histone peaks on the small synthetic genome: keep peaks to at most a quarter of it (real H3K27ac covers a few
# per cent of a genome), first with fewer peaks (at least 100), then narrower ones. Values the user set are kept.
.suite_chip_fit_peaks <- function(a, genome_bp, cover = 0.25, min_peaks = 100L) {
  if (!identical(a$args$assay_type, "histone")) return(a)
  width <- as.numeric(a$args[["peak_width"]] %||% .simitall_chip_preset("histone", a$args[["histone_mark"]] %||% "H3K27ac")$width)
  n <- as.integer(a$args[["n_peaks"]] %||% 100L)
  if (n * width <= cover * genome_bp) return(a)
  why <- sprintf("broad %s peaks on the %s bp synthetic genome: scaled so peaks cover <= %d%% of it", a$args[["histone_mark"]] %||% "histone", format(genome_bp), round(100 * cover))
  if (!identical(unname(a$source["n_peaks"]), "from params")) {
    a$args$n_peaks <- max(min_peaks, as.integer(floor(cover * genome_bp / width))); a$source[["n_peaks"]] <- paste0("default (", why, ")")
  }
  if (a$args[["n_peaks"]] * width > cover * genome_bp && !identical(unname(a$source["peak_width"]), "from params")) {
    a$args$peak_width <- as.integer(floor(cover * genome_bp / a$args[["n_peaks"]])); a$source[["peak_width"]] <- paste0("default (", why, ")")
  }
  a
}
