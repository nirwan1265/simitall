# Which simulators a Biodes design runs, and with which parameters.
#
# Routing is a lookup on Biodes' StudySpec fields (never on the user's words:
# Biodes already read those). inst/suite/simulators.tsv maps a field value
# (primary_outcome.type, assays, population.mating, study_type) to a simulator;
# inst/suite/simulator_parameters.tsv gives each simulator's arguments, their
# defaults and the spec field that overrides a default. Any other argument of a
# package simulator keeps that function's own default and can be set through
# `params`.

.suite_tsv <- function(name) {
  p <- system.file("suite", paste0(name, ".tsv"), package = "simitall")
  if (!nzchar(p)) p <- file.path("inst", "suite", paste0(name, ".tsv"))
  utils::read.delim(p, stringsAsFactors = FALSE, colClasses = "character", na.strings = character(), quote = "")
}

# Value at a dotted path ("population.mating") in a nested list.
.suite_get <- function(x, path) {
  for (k in strsplit(path, ".", fixed = TRUE)[[1]]) {
    if (!is.list(x) || is.null(x[[k]])) return(NULL)
    x <- x[[k]]
  }
  x
}

.suite_norm <- function(x) gsub("[^a-z0-9]+", "_", tolower(trimws(as.character(unlist(x)))))

# Routes matched by a spec: one row per matched simulators.tsv row.
.suite_match_routes <- function(spec) {
  tab <- .suite_tsv("simulators")
  hit <- logical(nrow(tab))
  matched_value <- character(nrow(tab))
  assay_vals <- .suite_assay_values(spec)
  for (i in seq_len(nrow(tab))) {
    vals <- if (tab$field[i] == "assays") assay_vals else .suite_norm(.suite_get(spec, tab$field[i]))
    want <- strsplit(tab$values[i], "|", fixed = TRUE)[[1]]
    m <- intersect(vals, want)
    if (length(m)) { hit[i] <- TRUE; matched_value[i] <- paste(m, collapse = ",") }
  }
  out <- tab[hit, , drop = FALSE]
  out$matched <- matched_value[hit]
  # no outcome type given: the continuous outcome
  if (!any(out$layer == "outcome")) {
    row <- tab[tab$route == "outcome_continuous", , drop = FALSE]
    row$matched <- "(not given)"
    out <- rbind(row, out)
  }
  # several genetics rows can match (assays gwas + population.mating ril): the cross wins over the panel
  gen <- out$layer == "genetics"
  if (sum(gen) > 1) {
    keep <- if (any(out$simulator[gen] == "suite_genotype_cross")) which(gen & out$simulator == "suite_genotype_cross")[1] else which(gen)[1]
    out$matched[keep] <- paste(unique(out$matched[gen]), collapse = ",")
    out <- out[!gen | seq_len(nrow(out)) == keep, , drop = FALSE]
  }
  # eQTL needs genotypes: turn the panel on when nothing else did
  if (any(out$route == "assay_eqtl") && !any(out$layer == "genetics")) {
    row <- tab[tab$route == "genetics_panel", , drop = FALSE]
    row$matched <- "eqtl"
    out <- rbind(out, row)
  }
  # an assay listed twice under different names runs once
  out <- out[!duplicated(out$route), , drop = FALSE]
  rownames(out) <- NULL
  out[order(match(out$layer, c("outcome", "genetics", "assay"))), , drop = FALSE]
}

# The assay values routing sees: spec$assays (coarse) plus spec$assay_kinds (finer, Biodes >= 0.5.1). A coarse
# label is dropped when a finer kind replaces it and none keeps it (inst/suite/assay_kinds.tsv: amplicon with only
# amplicon_genotyping is not a microbiome).
.suite_assay_values <- function(spec) {
  coarse <- .suite_norm(spec$assays)
  kinds <- .suite_norm(spec$assay_kinds)
  if (!length(kinds)) return(coarse)
  k <- .suite_tsv("assay_kinds")
  k <- k[k$kind %in% kinds, , drop = FALSE]
  drop <- setdiff(k$coarse[k$action == "replace"], k$coarse[k$action == "keep"])
  unique(c(setdiff(coarse, drop), kinds))
}

# Parse one simulator_parameters.tsv value by its type.
.suite_parse_value <- function(value, type) {
  if (!nzchar(value)) return(NULL)
  switch(type,
         integer = as.integer(value),
         numeric = as.numeric(value),
         logical = as.logical(value),
         numeric_vector = as.numeric(strsplit(value, ",", fixed = TRUE)[[1]]),
         value)
}

# Arguments for one simulator: user `params` > spec field > table default.
# Returns list(args, source) where source says where each value came from.
.suite_args <- function(simulator, spec, params = NULL) {
  tab <- .suite_tsv("simulator_parameters")
  tab <- tab[tab$simulator == simulator, , drop = FALSE]
  args <- list(); src <- character()
  for (i in seq_len(nrow(tab))) {
    a <- tab$argument[i]
    # spec_field may list alternatives ("population.self_generations|population.generations"): the first given wins
    sv <- NULL; sf <- ""
    for (f in if (nzchar(tab$spec_field[i])) strsplit(tab$spec_field[i], "|", fixed = TRUE)[[1]] else character()) {
      sv <- .suite_get(spec, f); sf <- f
      if (!is.null(sv) && length(sv)) break
    }
    if (!is.null(sv) && length(sv)) {
      args[a] <- list(sv); src[a] <- .suite_spec_source(spec, sf)
    } else {
      v <- .suite_parse_value(tab$value[i], tab$type[i])
      if (!is.null(v)) { args[a] <- list(v); src[a] <- "default" }
    }
  }
  # answers the researcher gave to Simitall's questions, written by Biodes into study_spec.json
  # (simulation.parameters.<simulator>.<argument>); they beat values inferred from other spec fields
  ans <- spec$simulation$parameters[[simulator]] %||% list()
  for (a in intersect(names(ans), tab$argument)) {
    v <- unlist(ans[[a]])
    if (length(v)) { args[a] <- list(v); src[a] <- sprintf("from study_spec field simulation.parameters.%s.%s (answered)", simulator, a) }
  }
  user <- params[[simulator]] %||% list()
  for (a in names(user)) { args[a] <- list(user[[a]]); src[a] <- "from params" }
  list(args = args, source = src)
}

# Where a spec value came from. Biodes lists what it filled in itself under spec$assumptions (keyed by field
# path); a field it did not mark there was read from the question: "from the text (study_spec field X)".
# A marked field, or a spec with no question, is "from study_spec field X".
.suite_spec_source <- function(spec, field) {
  keys <- as.character(names(spec$assumptions) %||% character())
  assumed <- any(keys == field | startsWith(keys, paste0(field, ".")) | startsWith(field, paste0(keys, ".")))
  q <- paste(unlist(spec$question), collapse = " ")
  if (!assumed && nzchar(trimws(q))) sprintf("from the text (study_spec field %s)", field) else sprintf("from study_spec field %s", field)
}

#' Which simulators a Biodes design will run
#'
#' Reads a Biodes design folder and lists, without simulating anything, the
#' simulators that [simitall_from_biodes()] will run (from
#' `inst/suite/simulators.tsv`, matched on the spec's `primary_outcome.type`,
#' `assays`, `population.mating` and `study_type`), the parameters each gets
#' and where each value comes from (your `params`, a spec field, or the default
#' in `inst/suite/simulator_parameters.tsv`). Requests with no simulator yet
#' (`planned`, `not_supported`) are listed too.
#'
#' @param biodes_dir Folder written by Biodes `write_design_package()`.
#' @param params Optional overrides: a list named by simulator, e.g.
#'   `list(simulate_chipseq = list(n_peaks = 500), suite_genetics = list(heritability = 0.8))`.
#' @return Invisibly, a list with `routes` (data frame) and `args` (per simulator).
#' @examples
#' \dontrun{
#' simitall_routes("~/biodes_runs/my_design")
#' }
#' @export
simitall_routes <- function(biodes_dir, params = NULL) {
  h <- .suite_read_biodes(biodes_dir)
  routes <- .suite_match_routes(h$spec)
  sims <- unique(c(routes$simulator[routes$status == "ready"],
                   if (any(routes$layer == "genetics" & routes$status == "ready")) "suite_genetics",
                   if (any(routes$route %in% c("assay_chip_seq", "assay_atac_seq"))) "suite_peak_genome"))
  sims <- setdiff(sims, "-")
  # template-based count assays share simulate_counts_from_template()'s parameters
  if (any(grepl("_template$", sims))) sims <- unique(c(sims[!grepl("_template$", sims)], "simulate_counts_from_template"))
  sims[sims == "methylation_simulator"] <- "simulate_methylation"
  args <- stats::setNames(lapply(sims, function(s) .suite_args(s, h$spec, params)), sims)
  # outcome settings: only those of the matched outcome type
  keep <- switch(routes$route[routes$layer == "outcome"][1],
                 outcome_binary = "prevalence", outcome_count = c("count_distribution", "dispersion", "min_mean"),
                 outcome_survival = c("median_time", "time_sd", "censored_fraction"),
                 outcome_ordinal = "category_probabilities", character())
  if (!is.null(args$suite_outcome)) {
    args$suite_outcome$args <- args$suite_outcome$args[intersect(names(args$suite_outcome$args), keep)]
    args$suite_outcome$source <- args$suite_outcome$source[intersect(names(args$suite_outcome$source), keep)]
  }
  cat("simitall routes for design '", h$spec$design$chosen %||% "?", "' (", h$model, "):\n", sep = "")
  for (i in seq_len(nrow(routes))) {
    r <- routes[i, ]
    cat(sprintf("  [%s] %-22s %-30s %s (%s = %s)\n", r$layer, r$route, r$simulator, r$status, r$field, r$matched))
  }
  for (s in names(args)) {
    a <- args[[s]]
    if (!length(a$args)) next
    cat("  ", s, ":\n", sep = "")
    for (n in names(a$args)) cat(sprintf("    %-30s %-22s %s\n", n, paste(format(a$args[[n]]), collapse = ","), a$source[[n]]))
  }
  # questions worth answering (simulator_parameters.tsv ask column) whose answer is still a default
  tab <- .suite_tsv("simulator_parameters")
  q <- tab[tab$simulator %in% names(args) & nzchar(tab$ask), , drop = FALSE]
  src_of <- function(i) { v <- unname(args[[q$simulator[i]]]$source[q$argument[i]]); if (is.na(v)) "" else v }
  q <- q[!vapply(seq_len(nrow(q)), function(i) src_of(i) == "from params" || startsWith(src_of(i), "from the text") ||
                                               grepl("(answered)", src_of(i), fixed = TRUE), logical(1)), , drop = FALSE]
  # only arguments this design uses (e.g. prevalence only for a binary outcome); no-default ones always apply
  q <- q[!nzchar(q$value) | vapply(seq_len(nrow(q)), function(i) q$argument[i] %in% names(args[[q$simulator[i]]]$args), logical(1)), , drop = FALSE]
  if (nrow(q)) {
    cat("Questions (answer in study_spec.json simulation.parameters.<simulator>.<argument>, or params = list(<simulator> = list(<argument> = ...)); otherwise the default is used; * = moves a power answer):\n")
    for (i in seq_len(nrow(q))) cat(sprintf("  %s %s [%s$%s, default %s]\n", if (identical(q$power[i], "yes")) "*" else "-", q$ask[i], q$simulator[i], q$argument[i],
                                            if (nzchar(q$value[i])) q$value[i] else "from the data"))
  }
  qs <- data.frame(simulator = q$simulator, argument = q$argument, ask = q$ask,
                   default = vapply(seq_len(nrow(q)), function(i) { v <- args[[q$simulator[i]]]$args[[q$argument[i]]]; if (is.null(v)) "" else paste(format(v), collapse = ",") }, character(1)),
                   current_source = vapply(seq_len(nrow(q)), src_of, character(1)),
                   unit = q$unit, range = q$range, source = q$source, moves_power = q$power == "yes",
                   answer_field = sprintf("simulation.parameters.%s.%s", q$simulator, q$argument), stringsAsFactors = FALSE)
  invisible(list(routes = routes, args = args, questions = qs))
}

#' The questions Simitall needs answered for a design
#'
#' Every simulator setting this design uses that has a question (`ask` in
#' `inst/suite/simulator_parameters.tsv`) and is still a default: not answered,
#' not read from the question text, not passed in `params`. `moves_power` marks
#' the ones that change a power answer. Biodes asks them and writes each answer to
#' `study_spec.json` at `answer_field` (`simulation.parameters.<simulator>.<argument>`),
#' where [simitall_from_biodes()] reads it (source: "... (answered)").
#'
#' @param biodes_dir A Biodes design folder.
#' @param params As in [simitall_from_biodes()].
#' @param power_only Only the questions that move a power answer.
#' @return A data.frame: simulator, argument, ask, default, current_source, unit,
#'   range, source (guideline or paper), moves_power, answer_field.
#' @export
simitall_questions <- function(biodes_dir, params = NULL, power_only = FALSE) {
  utils::capture.output(r <- simitall_routes(biodes_dir, params))
  q <- r$questions
  if (power_only) q <- q[q$moves_power, , drop = FALSE]
  rownames(q) <- NULL
  q
}

#' Every parameter a simulator takes
#'
#' Lists all arguments of a simitall simulator with the function's own default,
#' the value the Biodes bridge uses (`inst/suite/simulator_parameters.tsv`), the
#' spec field that can set it, what it changes (`note`), its unit, typical range,
#' source (guideline or paper) and the question to ask (`ask`). Use it to see what can be passed through
#' `params` in [simitall_from_biodes()].
#'
#' @param simulator A simulator name as in `inst/suite/simulators.tsv`, e.g.
#'   `"simulate_chipseq"` or `"suite_genetics"`.
#' @return A data frame, one row per argument.
#' @export
simitall_simulator_parameters <- function(simulator) {
  tab <- .suite_tsv("simulator_parameters")
  tab <- tab[tab$simulator == simulator, , drop = FALSE]
  fn <- if (exists(simulator, envir = asNamespace("simitall"), inherits = FALSE) && !startsWith(simulator, "suite_")) {
    get(simulator, envir = asNamespace("simitall"))
  } else NULL
  if (is.null(fn) && !nrow(tab)) stop("Unknown simulator: ", simulator, call. = FALSE)
  fargs <- if (is.null(fn)) character() else setdiff(names(formals(fn)), "...")
  all_args <- unique(c(tab$argument, fargs))
  fdef <- vapply(all_args, function(a) {
    if (!a %in% fargs) return(NA_character_)
    txt <- paste(deparse(formals(fn)[[a]]), collapse = "")
    if (nzchar(txt)) txt else "(required)"
  }, "")
  i <- match(all_args, tab$argument)
  data.frame(argument = all_args, function_default = unname(fdef),
             bridge_value = ifelse(is.na(i), NA, tab$value[i]),
             spec_field = ifelse(is.na(i), NA, tab$spec_field[i]),
             note = ifelse(is.na(i), NA, tab$note[i]), unit = ifelse(is.na(i), NA, tab$unit[i]),
             range = ifelse(is.na(i), NA, tab$range[i]), source = ifelse(is.na(i), NA, tab$source[i]),
             ask = ifelse(is.na(i), NA, tab$ask[i]), stringsAsFactors = FALSE)
}

#' Write the researcher's answers into a design's study_spec.json
#'
#' Stores answers to [simitall_questions()] at `simulation.parameters.<simulator>.<argument>`
#' in `study_spec.json`, typed by the parameter table (numbers as numbers, `numeric_vector`
#' as a list), so [simitall_from_biodes()] uses them and marks them "(answered)". An app can
#' pass the values straight from its inputs (text is converted).
#'
#' @param biodes_dir A Biodes design folder.
#' @param answers A named list keyed by `answer_field` from [simitall_questions()], e.g.
#'   `list("simulation.parameters.simulate_crispr_screen.guides_per_gene" = 6)`, or a
#'   data.frame with `answer_field` and `value`. Empty values (`NULL`, `NA`, `""`) are skipped.
#' @return Invisibly, a data.frame of what was written (answer_field, value).
#' @export
simitall_answer <- function(biodes_dir, answers) {
  if (is.data.frame(answers)) answers <- stats::setNames(as.list(answers$value), answers$answer_field)
  tab <- .suite_tsv("simulator_parameters")
  path <- file.path(biodes_dir, "study_spec.json")
  spec <- jsonlite::read_json(path, simplifyVector = FALSE)
  done <- list()
  for (field in names(answers)) {
    v <- unlist(answers[[field]])
    if (!length(v) || all(is.na(v)) || all(!nzchar(trimws(as.character(v))))) next
    parts <- strsplit(sub("^simulation\\.parameters\\.", "", field), ".", fixed = TRUE)[[1]]
    if (length(parts) != 2) stop("answer field must be simulation.parameters.<simulator>.<argument>: ", field, call. = FALSE)
    row <- tab[tab$simulator == parts[1] & tab$argument == parts[2], , drop = FALSE]
    if (!nrow(row)) stop("no parameter ", parts[2], " for simulator ", parts[1], call. = FALSE)
    if (is.character(v) && length(v) == 1 && row$type %in% c("numeric_vector")) v <- strsplit(v, "[,; ]+")[[1]]
    val <- switch(row$type,
                  integer = suppressWarnings(as.integer(v)), numeric = suppressWarnings(as.numeric(v)), logical = as.logical(v),
                  numeric_vector = as.list(suppressWarnings(as.numeric(v))), as.character(v))
    if (row$type != "character" && anyNA(unlist(val))) stop("answer for ", field, " is not a ", row$type, ": ", paste(v, collapse = ","), call. = FALSE)
    spec$simulation$parameters[[parts[1]]][[parts[2]]] <- val
    done[[length(done) + 1]] <- data.frame(answer_field = field, value = paste(unlist(val), collapse = ","), stringsAsFactors = FALSE)
  }
  writeLines(jsonlite::toJSON(spec, auto_unbox = TRUE, pretty = TRUE, null = "null", digits = NA), path)
  invisible(if (length(done)) do.call(rbind, done) else data.frame(answer_field = character(), value = character()))
}
