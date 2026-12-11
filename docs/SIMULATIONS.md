# What Simitall can simulate

Every simulation Simitall can run, in one place. There are two ways in:

- **From a Biodes design** (`simitall_from_biodes(dir, seed = 2026)`): Simitall reads `study_spec.json`, picks the
  routes below from the spec, and writes the data plus `sim_truth.json` (the answer key) and `data_manifest.json`
  (read by Bioana). This is the main path.
- **Standalone R functions**: each simulator can also be called on its own, without a Biodes design.

The route table below is kept in [`inst/suite/simulators.tsv`](../inst/suite/simulators.tsv); `simitall_routes(dir)`
shows which routes a given design uses and why, and `simitall_simulator_parameters("<simulator>")` lists every
parameter of a simulator with its default, unit, typical range, source and the question to ask.

## 1. From a Biodes design

A design gets one outcome route, an optional genetics layer, and any number of assay routes.

### Outcomes (the measured trait, one per design)

| Route | What is simulated | Truth recorded |
|---|---|---|
| `outcome_continuous` | Gaussian trait from the design's model: treatments, blocks, random terms (e.g. split-plot whole plots), subsamples, attrition; covariates and regression slopes; repeated measures with AR(1) or random slopes | treatment, interaction and adjustment effects; residual and random SDs; block effects; regression slopes; within-subject correlation |
| `outcome_binary` | yes/no trait by liability threshold or logit (prevalence, odds ratio) | effects on the liability and odds-ratio scale |
| `outcome_count` | negative binomial or Poisson counts | effects on the mean |
| `outcome_ordinal` | ordered scores (cut points from category probabilities) | effects on the latent scale, category probabilities |
| `outcome_nominal` | unordered classes (multinomial logit; segregation ratios for genetic classes) | class probabilities per group, odds ratios |
| `outcome_survival` | time to event: Weibull PH, exponential, log-normal AFT, delayed / crossing / early effects; censoring, loss to follow-up, competing events, strata and frailty | hazard ratios; per group survival, RMST, cumulative incidence and medians, conditional and marginal |

Also on any outcome: correlated secondary traits, several raters (agreement truth), covariates (ANCOVA, regression).

With no residual SD known (most papers state none), a continuous outcome is simulated standardized (SD 1, mean 0,
effects in SDs), and `power_basis` in `sim_truth.json` says whether a power number from the run is supportable.

### Genetics (when the design has a genotype factor)

| Route | What is simulated |
|---|---|
| `genetics_panel` | diversity panel (GWAS, GBS, WGS, capture): subpopulations with chosen F_ST, markers in `genotypes.vcf` |
| `genetics_cross` / `genetics_mapping` | lines from a cross with `simulate_breeding()`: RIL, DH, NAM, MAGIC, backcross/NIL, F2, selfing, sib mating, biparental, random mating; founder ancestry kept as truth |
| `genetics_study_type` | breeding study with no assay or cross given: diversity panel |

Chromosome number and genetic map length (cM) follow the spec's organism ([`inst/suite/organisms.tsv`](../inst/suite/organisms.tsv),
with sources: tef 20 groups / 1,489 cM, sorghum 10 / 1,430 cM, maize 10 / 1,470 cM, ...); physical length stays scaled
for speed. A mapping population or panel crossed as a fixed factor with a treatment is flagged in `design_fit`.

Phenotype models on top of the genotypes: additive, additive + dominance, epistatic, genotype × environment, or all
of them, at a chosen heritability. Truth: `genetic_truth/qtn_truth.tsv`, `genetic_values.tsv`,
`population_structure.tsv`.

### Assays (omics data per unit)

| Route | Simulator | What is simulated | Truth recorded |
|---|---|---|---|
| `assay_rnaseq` | `simulate_rnaseq_experiment` | bulk RNA-seq counts (`counts.tsv`) | DE genes per condition, goal genes |
| `assay_eqtl` | `simulate_rnaseq_from_gwas` | RNA-seq from each unit's genotypes | cis/trans eQTLs, G×E, DE genes |
| `assay_single_cell` | `simulate_scrnaseq_experiment` | cells per unit with cell types, dropout, doublets, ambient RNA; pseudobulk counts | cell types, markers, DE genes |
| `assay_chip_seq` | `simulate_chipseq` | ChIP-seq reads on a synthetic genome: TF or histone marks, inputs (per library or per condition), spike-in, peak counts | peaks, differential binding, goal peaks |
| `assay_atac_seq` | `simulate_atacseq` | ATAC-seq read positions with nucleosome-free fragments | peaks, differential accessibility |
| `assay_small_rnaseq` | `simulate_counts_from_template` | miRNA counts from a real template of the species | DE features |
| `assay_microbiome` | `simulate_counts_from_template` | 16S/ITS taxa counts from a real template (plant root, gut, ...) | DE taxa |
| `assay_methylation` | `simulate_methylation` | bisulfite (methylated / covering reads per cytosine) or array beta values | DMRs |
| `assay_m6a` | `simulate_merip` | m6A MeRIP-seq IP and input counts per window | m6A peaks and their changes |
| `assay_crispr_screen` | `simulate_crispr_screen` | pooled CRISPR screen: guide counts per arm and time point (skewed library, delivery bottleneck, per-guide efficiency, non-targeting controls) | fitness genes and treatment-specific genes; `not_modelled` lists the sequence-level biology (on-target prediction, indels, off-targets) |

An interaction, time-course or trend goal is planted on a share of the features of count assays and ChIP-seq; a
treatment goal uses each assay's own differential truth. Each assay records its simulated depth next to the real
median for the organism (`inst/suite/real_depth.tsv`) and the scale factor.

### Planned (not simulated yet)

Compositional outcomes, MeDIP, amplicon genotyping (edited alleles), immune repertoires and reporter assays
(STARR-seq, MPRA). A design that asks for these still gets its outcome simulated, and Simitall says
which part it skipped. Gene editing, overexpression and complementation are treatments, not data.

### Planning tools on a design

| Function | What it does |
|---|---|
| `simitall_power_check(dir, n_sim)` | simulate many times, analyse each with Bioana, report how often the planted effect is found |
| `simitall_power_sweep(dir, reps)` | the same over a range of replicate numbers ("replicates by simulation") |
| `simitall_from_question(question)` | Biodes and Simitall in one call, from a typed question |

## 2. Standalone R functions

| Area | Functions | What they simulate |
|---|---|---|
| Genomes | `simulate_genome`, `simulate_annotations` | genomes with repeats (random or from a reference, haploid to polyploid); genes, CDS, promoters, TSSs, rRNA/tRNA, CRISPR arrays, plasmids, regulatory elements as GFF3 |
| GWAS | `simulate_gwas_cohort`, `generate_random_haplotype_panel`, `simulate_phenotypes` | cohorts with LD blocks, recombination maps and subpopulations; quantitative or binary phenotypes (simplePHENOTYPES architectures) |
| Breeding | `simulate_breeding`, `breeding_expectations`, `simupop_api` | F1, F2, backcross, selfing, RIL, NIL, DH, NAM, MAGIC, random mating; simuPOP forward simulations (needs Python and `reticulate`) |
| Traits and pedigrees | `simulate_count_trait`, `simulate_ordinal_trait`, `simulate_family_effects`, `simulate_parental_effects` | count and ordinal breeding traits and shared family effects (simstudy); direct, maternal and paternal effects across a pedigree (pedtricks) |
| Human markers | `simulate_human_marker_frequencies`, `simulate_human_pedigree_groups` | anonymous marker frequencies and relationship templates |
| Expression | `simulate_rnaseq_experiment`, `simulate_rnaseq_from_gwas`, `simulate_rnaseq_reads` | bulk RNA-seq counts, eQTL RNA-seq from genotypes, RNA-seq FASTQ reads |
| Single cell | `simulate_scrnaseq_experiment`, `simulate_scrnaseq_from_gwas`, `simulate_celltype_eqtls`, `aggregate_scrnaseq_pseudobulk` | scRNA-seq with cell types, pseudotime, dropout, ambient RNA, doublets; donor-aware data with cell-type eQTLs; pseudobulk |
| Chromatin and epigenome | `simulate_chipseq`, `simulate_atacseq`, `simulate_methylation`, `simulate_merip` | ChIP-seq and ATAC-seq reads and peaks, DNA methylation, m6A |
| Functional screens | `simulate_crispr_screen` | pooled CRISPR knockout / CRISPRi / CRISPRa screens as guide counts; efficiency is a draw, not a sequence prediction |
| Templates | `simulate_counts_from_template`, `simitall_templates` | counts for any design from real reference data (miRNA, microbiome, methylation, RNA) |
| Sequencing reads | `sim_illumina_art`, `sim_pacbio`, `sim_nanopore`, `run_grid_both` | Illumina (ART), PacBio CLR and HiFi (PBSIM), Nanopore (Badread) reads; hybrid read grids. Need the external tools, see the install profiles in [README_DETAILED.md](README_DETAILED.md) |

Every standalone function has a help page (`?simulate_chipseq`) with its arguments and an example.
