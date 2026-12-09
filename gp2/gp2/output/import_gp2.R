# Keep Unicode treatment labels intact when Windows starts R in an ASCII locale.
if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}

# Import stage only: no averaging, statistical summaries, or plots.
# From the project root:
# Rscript "output test 2/import_gp2.R" [input.csv] [output-directory]
# Treatment mapping and time conversion are documented in gp2 lineplot.R.

args <- commandArgs(trailingOnly = TRUE)
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[1L]) else NULL
input <- if (length(args)) args[1L] else "gp2/gp2/gp2.csv"
output <- if (length(args) >= 2L) args[2L] else if (!is.null(script_path)) {
  dirname(script_path)
} else "output test 2"
metadata_path <- file.path(dirname(input), "gp2 lineplot.R")
if (!file.exists(input)) stop("Input does not exist: ", input)
if (!dir.exists(output) && !dir.create(output, recursive = TRUE)) stop("Cannot create output.")
output_files <- c("ros_data.csv", "ros_data.rds", "sample_map.csv", "settings.R",
                  "sessionInfo.txt", "validation.txt")
if (any(file.exists(file.path(output, output_files)))) {
  stop("Import outputs already exist. Select a new output directory to preserve them.")
}

raw <- utils::read.csv(input, check.names = FALSE, stringsAsFactors = FALSE,
                       na.strings = c("", "NA", "NaN"), fileEncoding = "UTF-8")
if (!nrow(raw) || anyDuplicated(names(raw))) stop("Empty input or duplicate column names.")
cycle_columns <- which(grepl("^[0-9]+$", names(raw)))
id_columns <- setdiff(seq_along(raw), cycle_columns)
if (length(id_columns) != 1L || !length(cycle_columns)) {
  stop("Expected one well-ID column and numbered measurement columns.")
}
cycles <- as.integer(names(raw)[cycle_columns])
cycle_columns <- cycle_columns[order(cycles)]
cycles <- sort(cycles)
if (anyDuplicated(cycles) || min(cycles) != 1L || any(diff(cycles) != 1L)) {
  stop("Resolve duplicate or missing cycles before assigning regular times.")
}
original_well <- as.character(raw[[id_columns]])
well_text <- toupper(trimws(original_well))
if (anyNA(well_text) || any(!grepl("^[A-H]0*([1-9]|1[0-2])$", well_text))) {
  stop("Invalid 96-well position; expected A1-H12.")
}
well <- paste0(substr(well_text, 1L, 1L), as.integer(sub("^[A-H]", "", well_text)))
if (anyDuplicated(well)) stop("Duplicate well after normalizing identifiers.")

# Explicit mapping from the supplied experiment script, not inferred biology.
condition_map <- data.frame(
  row_code = c("A", "B", "C", "D"),
  genotype = c("Col-0", "Col-0", "spe2", "spe2"),
  treatment = c("ddH₂O", "Flagellin22", "ddH₂O", "Flagellin22"),
  condition = c("Col-0 + ddH₂O", "Col-0 + Flagellin22", "spe2 + ddH₂O", "spe2 + Flagellin22")
)
map_index <- match(substr(well, 1L, 1L), condition_map$row_code)
if (anyNA(map_index)) stop("Unmapped well; supply the experiment's treatment map.")
sample_map <- data.frame(
  source_file = normalizePath(input, winslash = "/", mustWork = TRUE),
  plate_id = "gp2", well = well, original_well = original_well,
  condition = condition_map$condition[map_index],
  genotype = condition_map$genotype[map_index],
  treatment = condition_map$treatment[map_index],
  biological_replicate = NA_character_, technical_replicate = NA_character_
)
values <- do.call(cbind, lapply(cycle_columns, function(j) {
  original <- raw[[j]]
  parsed <- suppressWarnings(as.numeric(original))
  if (any(!is.na(original) & is.na(parsed)) || any(is.infinite(parsed))) {
    stop("Resolve invalid or saturation values in cycle ", names(raw)[j])
  }
  parsed
}))
interval_min <- 2
first_time_min <- 0
time_min <- first_time_min + (cycles - 1L) * interval_min

ros_data <- sample_map[rep(seq_len(nrow(sample_map)), each = length(cycles)), ]
ros_data$cycle <- rep(cycles, times = nrow(sample_map))
ros_data$time_min <- rep(time_min, times = nrow(sample_map))
ros_data$RLU <- as.vector(t(values))
required_columns <- c("source_file", "plate_id", "well", "condition", "cycle", "time_min", "RLU")
ros_data <- ros_data[c(required_columns, setdiff(names(ros_data), required_columns))]
rownames(ros_data) <- NULL

# Check every transformed observation against its exact source cell.
source_values <- values[cbind(match(ros_data$well, well), match(ros_data$cycle, cycles))]
stopifnot(nrow(ros_data) == nrow(raw) * length(cycles),
          !anyDuplicated(ros_data[c("plate_id", "well", "time_min")]),
          !anyNA(ros_data$condition),
          isTRUE(all.equal(ros_data$RLU, source_values)),
          all(ros_data$time_min == first_time_min + (ros_data$cycle - 1L) * interval_min))

utils::write.csv(ros_data, file.path(output, "ros_data.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")
saveRDS(ros_data, file.path(output, "ros_data.rds"))
utils::write.csv(sample_map, file.path(output, "sample_map.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")
settings <- list(
  stage = "1_import-ros-plate-data",
  skill = "skills/analyze-ros-timecourse/1_import-ros-plate-data.md",
  source_file = normalizePath(input, winslash = "/"),
  source_md5 = unname(tools::md5sum(input)),
  metadata_source = metadata_path,
  metadata_md5 = if (file.exists(metadata_path)) unname(tools::md5sum(metadata_path)) else NA_character_,
  metadata_basis = "A-D treatment mapping and time = cycle * 2 - 2 from gp2 lineplot.R",
  reader = "utils::read.csv; CSV; comma separator; decimal point; UTF-8",
  input_layout = "First row headers; first column well; remaining numbered columns cycles",
  na_strings = c("", "NA", "NaN"), sheet = NA_character_,
  plate_id = "gp2", interval_min = interval_min, first_time_min = first_time_min,
  cycles = cycles, time_range_min = range(time_min), n_wells = nrow(raw),
  n_measurements = nrow(ros_data), n_missing = sum(is.na(ros_data$RLU)),
  n_invalid = 0L, n_unmapped_wells = 0L,
  processing = "Raw RLU preserved; no averaging, correction, normalization, interpolation, or exclusion",
  replicate_metadata = "Biological and technical identities unavailable; retained as missing",
  original_well_preserved = TRUE,
  R_version = R.version.string, generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
)
dput(settings, file.path(output, "settings.R"))
writeLines(capture.output(utils::sessionInfo()), file.path(output, "sessionInfo.txt"))
if (!is.null(script_path)) {
  destination_script <- file.path(output, "import_gp2.R")
  same_file <- identical(normalizePath(script_path, winslash = "/"),
                          normalizePath(destination_script, winslash = "/", mustWork = FALSE))
  if (!same_file && !file.copy(script_path, destination_script, overwrite = FALSE)) {
    stop("Could not preserve import script in output directory.")
  }
}
reloaded <- utils::read.csv(file.path(output, "ros_data.csv"), stringsAsFactors = FALSE, fileEncoding = "UTF-8")
stopifnot(nrow(reloaded) == nrow(ros_data),
          isTRUE(all.equal(reloaded$RLU, ros_data$RLU)),
          isTRUE(all.equal(reloaded$time_min, ros_data$time_min)),
          identical(readRDS(file.path(output, "ros_data.rds")), ros_data))
validation <- c(
  paste("PASS:", nrow(raw), "wells x", length(cycles), "cycles =", nrow(ros_data), "observations"),
  paste("PASS: time range", paste(range(time_min), collapse = " to "), "minutes"),
  "PASS: every RLU reconciled to its original well/cycle source cell",
  "PASS: unique plate/well/time keys and complete treatment mapping",
  paste("PASS:", sum(is.na(ros_data$RLU)), "missing values; zero invalid values; no exclusions"),
  "PASS: CSV and RDS reopened; numeric values and R data frame preserved",
  "LIMITATION: biological/technical replicate identities are not recorded"
)
writeLines(validation, file.path(output, "validation.txt"))
cat(paste(validation, collapse = "\n"), "\n")
print(table(sample_map$condition))
cat("OUTPUT:", normalizePath(output, winslash = "/"), "\n")
