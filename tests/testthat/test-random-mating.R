# Random mating of outbred founders (scheme RANDOM): the mean heterozygosity over replicate populations follows the
# exact recursion in breeding_expectations(); one population drifts as a whole, so the check is over replicates.

random_het <- function(N, G, reps, dir) {
  fa <- file.path(dir, sprintf("p%d.fa", N))
  invisible(utils::capture.output(generate_random_haplotype_panel(out_fa = fa, n_haplotypes = 2 * N, length = 300L, n_chromosomes = 1L,
                                                                  snp_rate = 0.02, indel_rate = 0, seed = 1)))
  vapply(seq_len(reps), function(r) {
    pre <- file.path(dir, sprintf("rm_%d_%d_%d", N, G, r))
    invisible(utils::capture.output(simulate_breeding(haplotype_fa = fa, out_prefix = pre, scheme = "RANDOM",
                                                      founders = paste0("hap", seq_len(2 * N), collapse = ","),
                                                      n_offspring = 20, self_generations = G, seed = r)))
    suppressWarnings(summarize_breeding_population(paste0(pre, ".ancestry.tsv"), "RANDOM", self_generations = G, n_founders = N))$metrics$heterozygosity
  }, numeric(1))
}

test_that("random-mating theory: first generation fully heterozygous, then the coancestry recursion", {
  expect_equal(breeding_expectations("RANDOM", self_generations = 1, n_founders = 5)$heterozygosity, 1)
  expect_equal(breeding_expectations("RANDOM", self_generations = 2, n_founders = 4)$heterozygosity, 1 - 1 / 8)   # theta1 = (1/N)/2
  expect_lt(breeding_expectations("RANDOM", self_generations = 10, n_founders = 3)$heterozygosity,
            breeding_expectations("RANDOM", self_generations = 10, n_founders = 30)$heterozygosity)
})

test_that("simulated random mating matches the theory over replicate populations", {
  skip_on_cran()
  d <- tempfile(); dir.create(d)
  for (x in list(c(4, 2), c(4, 6), c(3, 10))) {
    h <- random_het(x[1], x[2], reps = 30, dir = d)
    e <- breeding_expectations("RANDOM", self_generations = x[2], n_founders = x[1])$heterozygosity
    expect_lt(abs(mean(h) - e) / (stats::sd(h) / sqrt(length(h)) + 1e-9), 3.5)
  }
})

test_that("RANDOM needs two haplotypes per founder", {
  d <- tempfile(); dir.create(d); fa <- file.path(d, "p.fa")
  invisible(utils::capture.output(generate_random_haplotype_panel(out_fa = fa, n_haplotypes = 5, length = 200L, n_chromosomes = 1L,
                                                                  snp_rate = 0.02, indel_rate = 0, seed = 1)))
  expect_error(suppressMessages(utils::capture.output(simulate_breeding(haplotype_fa = fa, out_prefix = file.path(d, "x"), scheme = "RANDOM",
                                                                       founders = "hap1,hap2,hap3", n_offspring = 5, self_generations = 1))),
               "even number")
})

test_that("a Biodes design with population.mating random_mating gets outbred individuals from N founders", {
  d <- make_design_folder("crd", "y ~ treatment", list(design_factor("genotype", 40)), reps = 1,
                          extra = list(population = list(mating = "random_mating", parents = 6, generations = 3)))
  suppressMessages(simitall_from_biodes(d, params = list(suite_genotype_cross = list(chromosome_length_bp = 3000L, n_chromosomes = 2L, snp_rate = 0.03))))
  t <- jsonlite::read_json(file.path(d, "sim_truth.json"))
  expect_equal(t$genetics$genotype_source$scheme, "RANDOM")
  expect_equal(t$genetics$genotype_source$n_founders, 6)
  expect_equal(t$genetics$genotype_source$self_generations, 3)
  anc <- utils::read.delim(file.path(d, "genetic_truth", "founder_ancestry.tsv"))
  expect_true(all(anc$founder %in% paste0("hap", 1:12)))
  v <- simitall:::.simitall_read_genotypes(file.path(d, "genotypes.vcf"))
  expect_gt(mean(v$genotype == 1, na.rm = TRUE), 0.2)                       # outbred: many heterozygous calls
})
