#!/usr/bin/env Rscript

# Numerical stability checks for corrected galaxies, Epanechnikov h = 515.
#
# Run all missing trials sequentially:
#   Rscript galaxies_stability.R
#
# Run one trial (useful for separate Linux jobs):
#   Rscript galaxies_stability.R --trial=seed_2
#
# Rebuild the summary from completed trials without fitting:
#   Rscript galaxies_stability.R --summarize

`%||%` <- function(x, y) if (is.null(x)) y else x

.stability_script_file <- local({
  arguments <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", arguments, value = TRUE)
  candidate <- if (length(hit))
    sub("^--file=", "", hit[1L]) else
    tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.null(candidate) || !nzchar(candidate))
    candidate <- file.path(getwd(), "galaxies_stability.R")
  normalizePath(candidate, winslash = "/", mustWork = FALSE)
})
.stability_script_dir <- dirname(.stability_script_file)
.analysis_file <- file.path(.stability_script_dir, "galaxies_analysis.R")
if (!file.exists(.analysis_file))
  stop("galaxies_analysis.R must be beside galaxies_stability.R.")
source(.analysis_file, local = FALSE, chdir = TRUE)

stability_trials <- function(base_seed = 20250420L) {
  data.frame(
    trial = c(
      "seed_1", "seed_2", "seed_3", "seed_4", "seed_5",
      "nstart_30", "lambda_n_121"
    ),
    seed = c(
      base_seed, base_seed + 10000L, base_seed + 20000L,
      base_seed + 30000L, base_seed + 40000L,
      base_seed, base_seed
    ),
    nstart = c(rep(20L, 5L), 30L, 20L),
    lambda_n = c(rep(81L, 6L), 121L),
    source = c(
      "main result", rep("stability fit", 4L),
      "stability fit", "stability fit"
    ),
    stringsAsFactors = FALSE
  )
}

fit_modes <- function(result, relative_height = 0.02) {
  kde <- result$path$kde
  density <- normalize_grid_density(
    fit_density(kde$grid, result$pmhd), kde$w
  )
  index <- which(diff(sign(diff(density))) < 0) + 1L
  index <- index[
    density[index] >= relative_height * max(density)
  ]
  kde$grid[index]
}

compact_trial_row <- function(trial, result) {
  selection <- result$selected$selection
  eligible_jumps <- selection$jumps[selection$eligible]
  ordered_jumps <- sort(eligible_jumps, decreasing = TRUE)
  second_jump <- if (length(ordered_jumps) >= 2L)
    ordered_jumps[2L] else NA_real_
  dominant_ratio <- if (is.finite(second_jump) && second_jump > 0)
    selection$dominant_jump / second_jump else Inf
  pmhd_row <- result$summary[
    result$summary$method == "PMHD-MCP", , drop = FALSE
  ]
  data.frame(
    trial = trial$trial,
    seed = trial$seed,
    nstart = trial$nstart,
    lambda_n = trial$lambda_n,
    Khat = result$selected$K,
    lambda = result$selected$lambda,
    H2 = pmhd_row$H2,
    H = pmhd_row$H,
    selected_jump = selection$selected_jump, cutoff = selection$cutoff,
    dominant_jump = selection$dominant_jump,
    second_jump = second_jump,
    dominant_to_second = dominant_ratio,
    component_locations = paste(
      signif(sort(result$pmhd$mu), 9), collapse = ";"
    ),
    mode_locations = paste(
      signif(fit_modes(result), 9), collapse = ";"
    ),
    source = trial$source,
    stringsAsFactors = FALSE
  )
}

trial_result_file <- function(output_dir, trial_name) {
  if (identical(trial_name, "seed_1")) {
    file.path(
      .stability_script_dir, "galaxies_paper_results",
      "order_starts_v1_epan_h515", "galaxies_results.rds"
    )
  } else {
    file.path(output_dir, trial_name, "order_starts_v1_epan_h515",
              "galaxies_results.rds")
  }
}

read_completed_trial <- function(trial, output_dir) {
  file <- trial_result_file(output_dir, trial$trial)
  if (!file.exists(file)) return(NULL)
  object <- readRDS(file)
  result <- object$result %||% object
  if (is.null(result$selected) || is.null(result$summary))
    stop("Invalid completed result: ", file)
  compact_trial_row(trial, result)
}

write_stability_summary <- function(trials, output_dir) {
  rows <- lapply(seq_len(nrow(trials)), function(i)
    read_completed_trial(trials[i, , drop = FALSE], output_dir)
  )
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) {
    progress_message("No completed stability results are available.")
    return(invisible(NULL))
  }
  table <- do.call(rbind, rows)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(
    table, file.path(output_dir, "galaxies_stability.csv"),
    row.names = FALSE
  )
  overview <- data.frame(
    completed = nrow(table),
    planned = nrow(trials),
    K6_count = sum(table$Khat == 6L),
    K6_fraction = mean(table$Khat == 6L),
    K_min = min(table$Khat),
    K_max = max(table$Khat),
    H_min = min(table$H),
    H_max = max(table$H),
    min_dominant_to_second = min(
      table$dominant_to_second, na.rm = TRUE
    )
  )
  utils::write.csv(
    overview, file.path(output_dir, "galaxies_stability_overview.csv"),
    row.names = FALSE
  )
  split_locations <- function(value) {
    if (is.na(value) || !nzchar(value)) return(numeric())
    as.numeric(strsplit(value, ";", fixed = TRUE)[[1L]])
  }
  write_location_spread <- function(values, file, label) {
    locations <- lapply(values, split_locations)
    counts <- lengths(locations)
    if (length(locations) < 2L || length(unique(counts)) != 1L)
      return(invisible(NULL))
    matrix <- do.call(rbind, locations)
    spread <- data.frame(
      index = seq_len(ncol(matrix)),
      minimum = apply(matrix, 2L, min),
      maximum = apply(matrix, 2L, max),
      range = apply(matrix, 2L, function(z) diff(range(z))),
      type = label
    )
    utils::write.csv(spread, file, row.names = FALSE)
    invisible(spread)
  }
  K6 <- table[table$Khat == 6L, , drop = FALSE]
  write_location_spread(
    K6$component_locations,
    file.path(output_dir, "galaxies_component_location_stability.csv"),
    "sorted component locations among K=6 trials"
  )
  mode_counts <- vapply(
    lapply(table$mode_locations, split_locations), length, integer(1)
  )
  common_mode_count <- as.integer(names(which.max(base::table(mode_counts))))
  common_modes <- table[
    mode_counts == common_mode_count, , drop = FALSE
  ]
  write_location_spread(
    common_modes$mode_locations,
    file.path(output_dir, "galaxies_mode_location_stability.csv"),
    paste0("fitted modes among trials with ", common_mode_count, " modes")
  )
  print(table)
  print(overview)
  invisible(table)
}

run_stability_trial <- function(trial, output_dir, force = FALSE) {
  if (identical(trial$trial, "seed_1")) {
    progress_message(
      "Trial seed_1 reuses the completed main galaxies result."
    )
    return(invisible(NULL))
  }
  trial_dir <- file.path(output_dir, trial$trial)
  progress_message(
    "Running stability trial ", trial$trial,
    ": seed=", trial$seed,
    ", nstart=", trial$nstart,
    ", lambda_n=", trial$lambda_n, "."
  )
  run_galaxies_analysis(
    output_dir = trial_dir,
    force = force,
    quick = FALSE,
    K_max = 8L,
    lambda_n = trial$lambda_n,
    lambda_min = 1e-4,
    lambda_max = 0.5,
    nstart = trial$nstart,
    gap_nstart = 6L,
    polish_nstart = 12L,
    gamma = 3,
    grid_n = 1024L,
    alpha_lower = 1,
    alpha_upper = 8.5,
    seed = trial$seed
  )
  invisible(NULL)
}

parse_stability_cli <- function(arguments) {
  config <- list(
    output_dir = file.path(
      .stability_script_dir, "galaxies_paper_stability_results"
    ),
    trial = "all",
    summarize = FALSE,
    force = FALSE
  )
  value_after <- function(argument, prefix)
    sub(paste0("^", prefix), "", argument)
  for (argument in arguments) {
    if (argument == "--summarize") config$summarize <- TRUE
    else if (argument == "--force") config$force <- TRUE
    else if (grepl("^--trial=", argument))
      config$trial <- value_after(argument, "--trial=")
    else if (grepl("^--out=", argument))
      config$output_dir <- value_after(argument, "--out=")
    else stop("Unknown option: ", argument)
  }
  config
}

run_galaxies_stability <- function(
    output_dir, trial = "all", summarize = FALSE, force = FALSE) {
  trials <- stability_trials()
  allowed <- c("all", trials$trial)
  if (!trial %in% allowed)
    stop(
      "Unknown trial '", trial, "'. Choose one of: ",
      paste(allowed, collapse = ", "), "."
    )
  output_dir <- normalizePath(
    output_dir, winslash = "/", mustWork = FALSE
  )
  if (!summarize) {
    selected <- if (identical(trial, "all"))
      trials else trials[trials$trial == trial, , drop = FALSE]
    for (i in seq_len(nrow(selected))) {
      run_stability_trial(selected[i, , drop = FALSE], output_dir, force)
      write_stability_summary(trials, output_dir)
    }
  } else {
    progress_message("Summarizing completed stability trials only.")
  }
  write_stability_summary(trials, output_dir)
  invisible(NULL)
}

if (sys.nframe() == 0L)
  do.call(
    run_galaxies_stability,
    parse_stability_cli(commandArgs(trailingOnly = TRUE))
  )
