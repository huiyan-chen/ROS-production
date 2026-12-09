# Keep Unicode treatment labels intact when Windows starts R in an ASCII locale.
if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}

# Step 1: import the three biological repeats; preserve all observations.
# R1=gp2; R2=gp2 f1; R3=gp2 f2_Analysis window: 0-60 min.
# Usage: Rscript "1_extract_ros_repeats.R" [output-directory] [--overwrite]
# Default output is this script's folder; existing result files are protected.

cli <- commandArgs(trailingOnly = TRUE)
overwrite <- '--overwrite' %in% cli
cli <- cli[cli != '--overwrite']
script_arg <- grep('^--file=', commandArgs(), value = TRUE)
script_dir <- if (length(script_arg)) {
  dirname(normalizePath(sub('^--file=', '', script_arg[1L]), winslash = '/'))
} else normalizePath('gp2/biological summary', winslash = '/')
repo_root <- normalizePath(file.path(script_dir, '..', '..'), winslash = '/')
prepare_output <- function(output, names) {
  if (!overwrite && any(file.exists(file.path(output, names)))) {
    stop('Stage outputs already exist. Choose a new directory or explicitly add --overwrite.')
  }
  if (!dir.exists(output) && !dir.create(output, recursive = TRUE)) stop('Cannot create output directory.')
}
save_csv <- function(x, name) utils::write.csv(x, file.path(output, name), row.names = FALSE, na = '', fileEncoding = "UTF-8")
read_stage_csv <- function(name) {
  path <- file.path(input, name)
  if (!file.exists(path)) stop('Required input missing: ', path)
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, na.strings = c('', 'NA'), fileEncoding = "UTF-8")
}
condition_order <- c('Col-0 + ddH₂O', 'Col-0 + Flagellin22', 'spe2 + ddH₂O', 'spe2 + Flagellin22')

output <- if (length(cli)) cli[1L] else script_dir
prepare_output(output, c('1_ros_repeat_data.csv', '1_repeat_map.csv'))

files <- c(R1 = 'gp2/gp2/gp2.csv', R2 = 'gp2/gp2 f1/gp2 f1.csv',
           R3 = 'gp2/gp2 f2/gp2 f2.csv')
files <- vapply(files, function(path) file.path(repo_root, path), character(1))
labels <- data.frame(row_code = c('A','B','C','D'),
                     genotype = c('Col-0','Col-0','spe2','spe2'),
                     elicitor = c('ddH₂O','Flagellin22','ddH₂O','Flagellin22'),
                     condition = c('Col-0 + ddH₂O','Col-0 + Flagellin22',
                                   'spe2 + ddH₂O','spe2 + Flagellin22'))
condition_order <- labels$condition
structure_status <- 'User-specified three biological repeats; within-repeat well averaging per requested workflow'
long_parts <- list()
map_parts <- list()
for (id in names(files)) {
  source <- files[[id]]
  experiment <- tools::file_path_sans_ext(basename(source))
  metadata <- file.path(dirname(source), paste0(experiment, ' lineplot.R'))
  raw <- utils::read.csv(source, check.names = FALSE, stringsAsFactors = FALSE,
                         na.strings = c('', 'NA', 'NaN'), fileEncoding = 'UTF-8')
  if (!nrow(raw) || anyDuplicated(names(raw))) stop('Invalid input headers or empty input.')
  cycle_columns <- which(grepl('^[0-9]+$', names(raw)))
  id_columns <- setdiff(seq_along(raw), cycle_columns)
  if (length(id_columns) != 1L) stop('Expected a single well identifier column.')
  cycles <- as.integer(names(raw)[cycle_columns])
  cycle_columns <- cycle_columns[order(cycles)]
  cycles <- sort(cycles)
  if (anyDuplicated(cycles) || min(cycles) != 1L || any(diff(cycles) != 1L)) stop('Invalid cycle grid.')
  original_well <- as.character(raw[[id_columns]])
  normalized <- toupper(trimws(original_well))
  if (anyNA(normalized) || any(!grepl('^[A-H]0*([1-9]|1[0-2])$', normalized))) stop('Invalid well.')
  well <- paste0(substr(normalized, 1L, 1L), as.integer(sub('^[A-H]', '', normalized)))
  if (anyDuplicated(well)) stop('Duplicate normalized well.')
  index <- match(substr(well, 1L, 1L), labels$row_code)
  if (anyNA(index)) stop('Unmapped well.')
  values <- do.call(cbind, lapply(cycle_columns, function(j) {
    original <- raw[[j]]
    numeric <- suppressWarnings(as.numeric(original))
    if (any(!is.na(original) & is.na(numeric)) || any(is.infinite(numeric))) stop('Invalid RLU.')
    numeric
  }))
  times <- (cycles - 1L) * 2
  selected <- times >= 0 & times <= 60
  if (!identical(as.numeric(times[selected]), seq(0,60,2))) stop('Common window is incomplete.')
  samples <- data.frame(source_file = normalizePath(source, winslash = '/'),
                         bio_repeat = id, plate_id = experiment, well = well,
                         original_well = original_well, genotype = labels$genotype[index],
                         elicitor = labels$elicitor[index], condition = labels$condition[index])
  long <- samples[rep(seq_len(nrow(samples)), each = length(cycles)), ]
  long$cycle <- rep(cycles, times = nrow(samples))
  long$time_min <- rep(times, times = nrow(samples))
  long$RLU <- as.vector(t(values))
  long$in_analysis_window <- long$time_min >= 0 & long$time_min <= 60
  long$replicate_structure_status <- structure_status
  stopifnot(!anyDuplicated(long[c('bio_repeat','plate_id','well','time_min')]),
            isTRUE(all.equal(long$RLU, values[cbind(match(long$well,well),match(long$cycle,cycles))])))
  long_parts[[id]] <- long
  map_parts[[id]] <- data.frame(
    bio_repeat=id, plate_id=experiment, source_file=normalizePath(source,winslash='/'),
    source_md5=unname(tools::md5sum(source)), metadata_source=normalizePath(metadata,winslash='/'),
    metadata_md5=unname(tools::md5sum(metadata)),
    well_mapping='A: Col-0 + ddH₂O; B: Col-0 + Flagellin22; C: spe2 + ddH₂O; D: spe2 + Flagellin22',
    interval_min=2, first_time_min=0, recorded_end_min=max(times),
    window_start_min=0, window_end_min=60, n_wells=nrow(raw), n_cycles=length(cycles),
    n_imported=nrow(long), n_selected=sum(long$in_analysis_window),
    replicate_structure_status=structure_status,
    design_note='User labels override the skill example and alternative SPE2 filename labels')
}


ros_repeat_data <- do.call(rbind, long_parts)
repeat_map <- do.call(rbind, map_parts)
rownames(ros_repeat_data) <- rownames(repeat_map) <- NULL
if (anyDuplicated(repeat_map$source_md5)) stop('Duplicate acquisitions assigned to different repeats.')
stopifnot(nrow(ros_repeat_data) == 5904L, sum(ros_repeat_data$in_analysis_window) == 4464L)
save_csv(ros_repeat_data, '1_ros_repeat_data.csv')
save_csv(repeat_map, '1_repeat_map.csv')
stopifnot(nrow(utils::read.csv(file.path(output, '1_ros_repeat_data.csv'), fileEncoding = "UTF-8")) == nrow(ros_repeat_data))
cat('STEP 1 COMPLETE: 5904 full observations; 4464 within 0-60 min; R1=gp2, R2=gp2 f1, R3=gp2 f2.\n')
cat('OUTPUT:', normalizePath(output, winslash='/'), '\n')
