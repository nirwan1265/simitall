test_that("simulate_crispr_screen: controls stay flat, fitness hits drop out, truth says what is not modelled", {
  p <- suppressMessages(simulate_crispr_screen(n_genes = 200, guides_per_gene = 4, n_controls = 50, replicates = 3,
                                               out_prefix = file.path(tempdir(), "cr1"), seed = 5))
  cm <- utils::read.delim(p$guide_counts, check.names = FALSE)
  lib <- utils::read.delim(p$guide_library)
  sm <- utils::read.delim(p$samples)
  gt <- utils::read.delim(p$gene_truth)
  expect_equal(nrow(cm), 200 * 4 + 50)
  expect_equal(nrow(sm), 2 * 3 * 2)                                   # 2 conditions x 3 arms x 2 time points
  expect_true(all(lib$efficiency[lib$is_control] == 0))
  cpm <- function(z) t(t(as.matrix(cm[, z])) / colSums(cm[, z]))
  lfc <- log2(rowMeans(cpm(sm$sample_id[sm$timepoint == 14])) / rowMeans(cpm(sm$sample_id[sm$timepoint == 0])))
  hit <- lib$gene_id %in% gt$gene_id[gt$is_hit]
  expect_lt(mean(lfc[hit]), mean(lfc[lib$is_control]) - 0.5)
  expect_lt(abs(median(lfc[lib$is_control])), 0.3)
  tr <- jsonlite::read_json(p$truth)
  expect_match(tr$guide_efficiency$source, "not a prediction")
  expect_true(all(c("on_target_prediction", "off_target", "indel_outcomes") %in% names(tr$not_modelled)))
})

test_that("a Biodes design with assays crispr_screen gets guide counts, gene truth and a manifest entry", {
  spec <- list(handoff_version = "0.6.0", organism = "Oryza sativa", system = "growth chamber",
               factors = list(list(name = "salt", n_levels = 2)), assays = list("crispr_screen"),
               design = list(reps = 3, chosen = "crd", randomization_seed = 3))
  d <- biodes_folder(spec, "crispr")
  suppressMessages(simitall_from_biodes(d, seed = 2, params = list(simulate_crispr_screen = list(n_genes = 100L))))
  t <- jsonlite::read_json(file.path(d, "sim_truth.json"))
  x <- t$assays$assay_crispr_screen
  expect_equal(x$n_guides, 100 * 4 + 100)
  expect_equal(x$parameter_source$n_genes, "from params")
  m <- Filter(function(z) identical(z$id, "crispr_screen"), jsonlite::read_json(file.path(d, "data_manifest.json"))$data)[[1]]
  expect_equal(m$data_type, "guide_counts")
  expect_true(file.exists(file.path(d, m$files$counts)))
  expect_equal(m$truth$level, "gene")
  expect_false(is.null(t$goal_truth$features$crispr_screen))           # a treatment goal is the salt-specific genes
})

test_that("a null screen runs (condition_hit_fraction = 0)", {
  p <- suppressMessages(simulate_crispr_screen(n_genes = 50, condition_hit_fraction = 0, out_prefix = file.path(tempdir(), "cr0"), seed = 2))
  expect_equal(nrow(utils::read.delim(p$condition_truth)), 0)
  expect_equal(jsonlite::read_json(p$truth)$n_condition_hits$treated, 0)
})

test_that("Biodes answers in simulation.parameters are used and drop out of the open questions", {
  spec <- list(handoff_version = "0.6.0", organism = "Oryza sativa", system = "growth chamber",
               factors = list(list(name = "salt", n_levels = 2)), assays = list("crispr_screen"),
               design = list(reps = 3, chosen = "crd", randomization_seed = 3),
               simulation = list(parameters = list(simulate_crispr_screen = list(guides_per_gene = 6, timepoints = list(0, 7, 21)))))
  d <- biodes_folder(spec, "crispr_answered")
  q <- simitall_questions(d)
  expect_false("guides_per_gene" %in% q$argument)
  expect_true("library_size_mean" %in% q$argument)
  expect_true(all(c("moves_power", "answer_field") %in% names(q)))
  suppressMessages(simitall_from_biodes(d, seed = 2, params = list(simulate_crispr_screen = list(n_genes = 60L))))
  t <- jsonlite::read_json(file.path(d, "sim_truth.json"))
  x <- t$assays$assay_crispr_screen
  expect_equal(x$guides_per_gene, 6)
  expect_equal(unlist(x$timepoints), c(0, 7, 21))
  expect_match(x$parameter_source$guides_per_gene, "simulation.parameters.simulate_crispr_screen.guides_per_gene (answered)", fixed = TRUE)
  oq <- vapply(t$open_questions, function(z) z$argument, "")
  expect_false("guides_per_gene" %in% oq)
  expect_gt(t$power_basis$unanswered_power_questions, 0)
})

test_that("simitall_answer writes typed answers that simitall_from_biodes uses", {
  spec <- list(handoff_version = "0.6.0", organism = "Oryza sativa", factors = list(list(name = "salt", n_levels = 2)),
               assays = list("crispr_screen"), design = list(reps = 3, chosen = "crd", randomization_seed = 3))
  d <- biodes_folder(spec, "crispr_answer_fn")
  q <- simitall_questions(d)
  simitall_answer(d, list("simulation.parameters.simulate_crispr_screen.guides_per_gene" = "5",
                          "simulation.parameters.simulate_crispr_screen.timepoints" = "0, 10, 20",
                          "simulation.parameters.simulate_crispr_screen.cells_per_guide" = ""))
  s <- jsonlite::read_json(file.path(d, "study_spec.json"))
  expect_identical(s$simulation$parameters$simulate_crispr_screen$guides_per_gene, 5L)
  expect_null(s$simulation$parameters$simulate_crispr_screen$cells_per_guide)
  q2 <- simitall_questions(d)
  expect_equal(nrow(q2), nrow(q) - 2)
  expect_error(simitall_answer(d, list("simulation.parameters.simulate_crispr_screen.guides_per_gene" = "many")), "not a integer")
})
