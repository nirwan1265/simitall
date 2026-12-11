# BioCore 2026-12-11: no known SD -> standardized with a power_basis flag; organism-aware genome; design-fit flags.

base_spec <- function(...) utils::modifyList(list(handoff_version = "0.6.0", organism = "Arabidopsis thaliana", system = "greenhouse",
  factors = list(list(name = "nitrogen", n_levels = 2)), design = list(reps = 4, chosen = "rcbd", randomization_seed = 7)), list(...))

test_that("a continuous outcome with no SD and no unit is standardized, and power is flagged as not supportable", {
  d <- biodes_folder(base_spec(), "nosd")
  suppressMessages(simitall_from_biodes(d, seed = 1))
  t <- jsonlite::read_json(file.path(d, "sim_truth.json"))
  expect_true(t$outcome_scale$standardized)
  expect_equal(t$residual_sd, 1)
  expect_false(t$power_basis$supportable)
  expect_match(t$power_basis$statement, "not supportable")
})

test_that("a stated SD and difference make power supportable in units; an a-priori d makes it supportable in SDs", {
  d <- biodes_folder(base_spec(power = list(residual_sd = 4, minimum_detectable_difference = 6),
                               primary_outcome = list(name = "shoot dry weight", unit = "g")), "sd")
  suppressMessages(simitall_from_biodes(d, seed = 1))
  t <- jsonlite::read_json(file.path(d, "sim_truth.json"))
  expect_false(t$outcome_scale$standardized)
  expect_true(t$power_basis$supportable_in_units)
  expect_match(t$power_basis$statement, "6 g with residual SD 4 g")
  d2 <- biodes_folder(base_spec(power = list(method = "pwr.t.test", effect_size_name = "d", effect_size = 0.8)), "apriori")
  suppressMessages(simitall_from_biodes(d2, seed = 1))
  pb <- jsonlite::read_json(file.path(d2, "sim_truth.json"))$power_basis
  expect_true(pb$supportable)
  expect_false(pb$supportable_in_units)
})

test_that("chromosome number and cM map follow the organism", {
  g <- simitall:::.suite_organism_genome(simitall:::.suite_args("suite_genotype_cross", list()), list(organism = "tef"))
  expect_equal(g$args$n_chromosomes, 20L)
  expect_equal(g$args$n_chromosomes * g$args$cM_per_chromosome, 1489, tolerance = 0.5)
  expect_match(g$source[["n_chromosomes"]], "^from study_spec field organism \\(Eragrostis tef")
  expect_equal(simitall:::.suite_organism_genome(simitall:::.suite_args("suite_genotype_cross", list()), list(organism = "Sorghum bicolor"))$args$n_chromosomes, 10L)
  keep <- simitall:::.suite_organism_genome(simitall:::.suite_args("suite_genotype_cross", list(), list(suite_genotype_cross = list(n_chromosomes = 3L))), list(organism = "tef"))
  expect_equal(keep$args$n_chromosomes, 3L)
  expect_false(simitall:::.suite_organism_genome(simitall:::.suite_args("suite_genotype_panel", list()), list(organism = "chickpea"))$genome$matched)
})

test_that("a RIL population given a fixed line x treatment interaction is flagged", {
  p <- list(fixed_labels = c("treatment", "treatment2", "treatment:treatment2", "block"))
  frame <- data.frame(treatment = rep(c("ww", "drought"), 60), treatment2 = rep(paste0("L", 1:60), each = 2))
  f <- simitall:::.suite_design_fit(list(route = "genetics_cross"), "treatment2", paste0("L", 1:60), p,
                                    list(design = list(chosen = "factorial"), population = list(mating = "ril")), frame)
  expect_length(f, 1)
  expect_equal(f[[1]]$issue, "fixed_line_interaction")
  expect_match(f[[1]]$note, "59 interaction terms")
  expect_length(simitall:::.suite_design_fit(list(route = "genetics_cross"), "treatment2", paste0("L", 1:60),
                                             list(fixed_labels = c("treatment", "treatment2", "block")), list(), frame), 0)
})
