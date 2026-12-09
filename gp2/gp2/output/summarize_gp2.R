# Keep Unicode treatment labels intact when Windows starts R in an ASCII locale.
if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}

# Stage 2: descriptive well-level summaries from the completed import.
# From the repository root:
# Rscript "output test 2/summarize_gp2.R" [ros_data.csv] [output-directory]

args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args)) args[1L] else "output test 2/ros_data.csv"
output <- if (length(args) >= 2L) args[2L] else dirname(input)
if (!file.exists(input)) stop("Input file does not exist: ", input)
if (!dir.exists(output) && !dir.create(output, recursive = TRUE)) stop("Cannot create output.")
output_names <- c("ros_summary.csv", "ros_summary.rds", "summary_settings.R",
                  "summary_sessionInfo.txt", "summary_validation.txt")
if (any(file.exists(file.path(output, output_names)))) {
  stop("Summary outputs already exist. Choose a new output directory.")
}

ros_data <- utils::read.csv(input, stringsAsFactors = FALSE, check.names = FALSE,
                            na.strings = c("", "NA", "NaN"), fileEncoding = "UTF-8")
required <- c("source_file", "plate_id", "well", "condition", "cycle", "time_min", "RLU")
if (!all(required %in% names(ros_data)) || !nrow(ros_data)) stop("Invalid measurement schema.")
if (!is.numeric(ros_data$RLU) || any(is.infinite(ros_data$RLU)) ||
    !is.numeric(ros_data$time_min) || any(!is.finite(ros_data$time_min))) {
  stop("Expected numeric RLU and finite numeric times; resolve invalid values first.")
}
for (field in c("plate_id", "well", "condition")) {
  if (anyNA(ros_data[[field]]) || any(!nzchar(trimws(ros_data[[field]])))) {
    stop("Missing identifier in ", field)
  }
}
if (anyDuplicated(ros_data[c("plate_id", "well", "time_min")])) {
  stop("Duplicate well/time observations require resolution.")
}
replicate_columns <- intersect(c("biological_replicate", "technical_replicate"), names(ros_data))
for (field in replicate_columns) {
  if (any(!is.na(ros_data[[field]]) & nzchar(trimws(ros_data[[field]])))) {
    stop("This run uses unknown replicate identities. Supplied replicate IDs require reviewing aggregation.")
  }
}
well_assignments <- unique(ros_data[c("plate_id", "well", "condition")])
if (anyDuplicated(well_assignments[c("plate_id", "well")])) {
  stop("A well changes condition within a plate.")
}

summarize_values <- function(y) {
  n <- sum(!is.na(y))
  mean_RLU <- if (n) mean(y, na.rm = TRUE) else NA_real_
  sd_RLU <- if (n >= 2L) stats::sd(y, na.rm = TRUE) else NA_real_
  data.frame(n = n, mean_RLU = mean_RLU, sd_RLU = sd_RLU,
             se_RLU = if (n >= 2L) sd_RLU / sqrt(n) else NA_real_)
}

# Verify statistical behavior, including missing and insufficient observations.
known <- summarize_values(c(1, 3, 5))
singleton <- summarize_values(7)
empty <- summarize_values(c(NA_real_, NA_real_))
mixed <- summarize_values(c(1, NA_real_, 3, 5))
stopifnot(known$n == 3, known$mean_RLU == 3, known$sd_RLU == 2,
          isTRUE(all.equal(known$se_RLU, 2 / sqrt(3))),
          singleton$n == 1, singleton$mean_RLU == 7,
          is.na(singleton$sd_RLU), is.na(singleton$se_RLU),
          empty$n == 0, is.na(empty$mean_RLU), is.na(empty$sd_RLU), is.na(empty$se_RLU),
          identical(known, mixed))

summaries <- list()
for (plate in unique(ros_data$plate_id)) {
  plate_data <- ros_data[ros_data$plate_id == plate, ]
  for (condition in unique(plate_data$condition)) {
    condition_data <- plate_data[plate_data$condition == condition, ]
    for (time in sort(unique(plate_data$time_min))) {
      y <- condition_data$RLU[condition_data$time_min == time]
      summaries[[length(summaries) + 1L]] <- cbind(
        data.frame(plate_id = plate, condition = condition, time_min = time),
        summarize_values(y), replicate_unit = "well"
      )
    }
  }
}
ros_summary <- do.call(rbind, summaries)
rownames(ros_summary) <- NULL
stopifnot(!anyDuplicated(ros_summary[c("plate_id", "condition", "time_min")]),
          sum(ros_summary$n) == sum(!is.na(ros_data$RLU)))

utils::write.csv(ros_summary, file.path(output, "ros_summary.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")
saveRDS(ros_summary, file.path(output, "ros_summary.rds"))
settings <- list(
  stage = "2_summarize-ros-timecourse",
  skill = "skills/analyze-ros-timecourse/2_summarize-ros-timecourse.md",
  input = normalizePath(input, winslash = "/"),
  input_md5 = unname(tools::md5sum(input)),
  upstream_settings = file.path(dirname(input), "settings.R"),
  processing = "Raw RLU from import; no correction, normalization, smoothing, or exclusions",
  grouping = c("plate_id", "condition", "time_min"),
  replicate_unit = "well", biological_replicate_identity = "Unknown",
  aggregation = "Each well contributes once at each time; plates retained separately",
  n_definition = "Number of nonmissing well measurements at each condition/time",
  sd_definition = "Sample SD; denominator n - 1; missing for n < 2",
  uncertainty = "SE = SD / sqrt(n); missing for n < 2; descriptive across wells",
  missing_handling = "Nonmissing counts vary by group; retain all condition/time groups; mean missing for n = 0",
  time_unit = "min", response_unit = "RLU", time_range_min = range(ros_data$time_min),
  n_input_rows = nrow(ros_data), n_summary_rows = nrow(ros_summary),
  n_missing_measurements = sum(is.na(ros_data$RLU)),
  additional_analyses = "None; no hypothesis tests, confidence intervals, AUC, or peak calculations",
  R_version = R.version.string, generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
)
dput(settings, file.path(output, "summary_settings.R"))
writeLines(capture.output(utils::sessionInfo()), file.path(output, "summary_sessionInfo.txt"))
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_arg)) {
  source_script <- sub("^--file=", "", script_arg[1L])
  destination_script <- file.path(output, "summarize_gp2.R")
  if (!identical(normalizePath(source_script, winslash = "/"),
                 normalizePath(destination_script, winslash = "/", mustWork = FALSE))) {
    if (!file.copy(source_script, destination_script, overwrite = FALSE)) stop("Could not save code.")
  }
}
reloaded <- utils::read.csv(file.path(output, "ros_summary.csv"), stringsAsFactors = FALSE, fileEncoding = "UTF-8")
stopifnot(isTRUE(all.equal(reloaded, ros_summary, tolerance = 1e-12)),
          identical(readRDS(file.path(output, "ros_summary.rds")), ros_summary))
validation <- c(
  paste("PASS:", nrow(ros_data), "input observations summarized into", nrow(ros_summary), "groups"),
  paste("PASS:", length(unique(ros_data$condition)), "conditions;",
        length(unique(ros_data$time_min)), "time points; range",
        paste(range(ros_data$time_min), collapse = " to "), "minutes"),
  paste("PASS: nonmissing n per group ranges from", min(ros_summary$n), "to", max(ros_summary$n)),
  "PASS: duplicate keys absent; each well counted once per time; plates kept separate",
  "PASS: known mean/SD/SE, singleton, all-missing, and mixed-missing checks",
  "PASS: exported CSV and RDS reopened and matched to calculated summaries",
  "LIMITATION: descriptive well-level uncertainty; biological/technical replicate identities unavailable"
)
writeLines(validation, file.path(output, "summary_validation.txt"))
cat(paste(validation, collapse = "\n"), "\n")
print(utils::head(ros_summary))
cat("OUTPUT:", normalizePath(output, winslash = "/"), "\n")
