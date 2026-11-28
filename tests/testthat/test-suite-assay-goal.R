# A treatment_effect goal on an assay-only design is planted on the assay's features (BioCore a2a931f request),
# with per-parameter sources, sourced registry rows, input controls and the real-depth scale factor.

chip_spec <- function(...) {
  utils::modifyList(list(handoff_version = "0.6.0", organism = "Arabidopsis thaliana", system = "greenhouse",
                         question = "arabidopsis greenhouse nitrogen experiment for chipseq",
                         factors = list(list(name = "nitrogen", n_levels = 2)), assays = list("chip_seq"),
                         analysis = list(goals = list("treatment_effect")),
                         assumptions = list(analysis.goals = "assumed: treatment_effect"),
                         design = list(reps = 3, chosen = "rcbd", randomization_seed = 42)), list(...))
}

test_that("ChIP-seq takes the treatment goal: goal features, manifest truth.goal, sources and depth", {
  d <- biodes_folder(chip_spec(), "chip")
  suppressMessages(simitall_from_biodes(d, seed = 1, params = list(simulate_chipseq = list(n_reads = 20000L, input_design = "per_condition"))))
  t <- jsonlite::read_json(file.path(d, "sim_truth.json"))
  gf <- t$goal_truth$features$chip_seq
  expect_false(is.null(gf))
  g <- utils::read.delim(file.path(d, gf$file))
  dt <- utils::read.delim(file.path(d, "chipseq/chip.differential_binding_truth.tsv"))
  expect_setequal(g$feature_id, dt$peak_id)
  expect_true(all(c("feature_id", "term", "effect", "change") %in% names(g)))
  expect_match(t$goal_truth$outcome_note, "the goal is in the assays listed under features")
  m <- jsonlite::read_json(file.path(d, "data_manifest.json"))
  expect_equal(m$data[[1]]$truth$goal$file, gf$file)
  a <- t$assays$assay_chip_seq
  expect_equal(a$parameter_source$n_reads, "from params")
  expect_equal(a$parameter_source$fragment_mean, "default")
  expect_equal(a$inputs$design, "per_condition")
  qc <- utils::read.delim(file.path(d, "chipseq/chip.qc.tsv"))
  expect_equal(sum(qc$assay == "input"), 2)                       # one input per condition
  expect_equal(a$depth$real_median_reads_per_library, 22.8e6)      # Arabidopsis ChIP-seq median, Biodes archive
  expect_equal(a$depth$scale_factor, 1140)                        # 22.8 M / 20,000
})

test_that("a spec field Biodes did not mark as assumed is 'from the text'", {
  spec <- list(question = "an F6 RIL population", population = list(generations = "F6"),
               assumptions = list(population.parents = "assumed: two parents"))
  a <- simitall:::.suite_args("suite_genotype_cross", spec)
  expect_equal(a$source[["self_generations"]], "from the text (study_spec field population.generations)")
  expect_equal(a$source[["snp_rate"]], "default")
  spec$population$parents <- list("B73", "Mo17")
  expect_equal(simitall:::.suite_args("suite_genotype_cross", spec)$source[["n_founders"]], "from study_spec field population.parents")
})

test_that("every assay simulator row carries unit, range and source", {
  tab <- simitall:::.suite_tsv("simulator_parameters")
  expect_true(all(c("unit", "range", "source") %in% names(tab)))
  assay <- tab[grepl("^simulate_|^suite_peak_genome$", tab$simulator), ]
  expect_true(all(nzchar(assay$unit) & nzchar(assay$range) & nzchar(assay$source)))
  used <- c("signal_fraction", "peak_width", "read_length", "fragment_mean", "duplicate_rate", "sequencing_error_rate",
            "sample_effect_sd", "input_depth_ratio", "input_design")
  expect_true(all(used %in% tab$argument[tab$simulator == "simulate_chipseq"]))
  expect_match(tab$source[tab$simulator == "simulate_chipseq" & tab$argument == "n_reads"], "Landt")
})

test_that("an interaction goal is planted on ChIP peaks; histone marks, libraries and library sizes reach the manifest", {
  skip_if_not_installed("studyforge")
  spec <- studyforge::studyforge_ask("H3K27ac ChIP-seq of wild type and mutant arabidopsis under high and low nitrogen in the greenhouse, 3 replicates")$spec
  spec$design$reps <- spec$design$reps %||% 3
  spec$analysis$goals <- list("interaction"); spec$analysis$primary_goal <- "interaction"
  spec$analysis$goal_terms <- list(interaction = list("treatment", "treatment2"))
  d <- biodes_folder(spec, "chip_inter")
  suppressMessages(simitall_from_biodes(d, seed = 3, params = list(simulate_chipseq = list(n_reads = 20000L, spike_in_fraction = 0.05))))
  t <- jsonlite::read_json(file.path(d, "sim_truth.json"))
  a <- t$assays$assay_chip_seq
  expect_equal(a$assay_type, "histone")
  expect_equal(a$histone_mark, "H3K27ac")
  expect_equal(a$parameter_source$assay_type, "from the text (study_spec field question)")
  expect_lte(a$parameters$n_peaks * a$parameters$peak_width, 0.25 * 300000)
  gf <- t$goal_truth$features$chip_seq
  expect_equal(gf$term, "treatment:treatment2")
  expect_gt(gf$n_features, 0)
  g <- utils::read.delim(file.path(d, gf$file))
  expect_length(intersect(g$feature_id, utils::read.delim(file.path(d, "chipseq/chip.differential_binding_truth.tsv"))$peak_id), 0)
  m <- jsonlite::read_json(file.path(d, "data_manifest.json"))$data[[1]]
  expect_equal(m$files$library_sizes, "chipseq/chip.qc.tsv")
  expect_equal(m$truth$goal$file, gf$file)
  qc <- utils::read.delim(file.path(d, m$files$library_sizes))
  expect_true(all(c("library_id", "assay", "total_reads", "spike_in_reads") %in% names(qc)))
  libs <- utils::read.delim(file.path(d, m$files$libraries))
  expect_setequal(unique(libs$assay), c("chip", "input"))
  expect_true(all(libs$library_id %in% qc$library_id))
})
