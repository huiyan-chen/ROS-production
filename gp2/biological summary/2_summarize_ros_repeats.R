# Keep Unicode treatment labels intact when Windows starts R in an ASCII locale.
if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}

# Step 2: sum each well's 31 raw measurements, average wells within repeats,
# then calculate biological means, sample SD and SE across three repeats.
# Usage: Rscript "2_summarize_ros_repeats.R" [input-directory] [output-directory] [--overwrite]
# Directories default to this script's folder. No ANOVA is performed here.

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

input <- if (length(cli)) cli[1L] else script_dir
output <- if (length(cli) >= 2L) cli[2L] else input
prepare_output(output, c('2_well_totals.csv', '2_biological_responses.csv', '2_biological_summary.csv'))

ros_repeat_data <- read_stage_csv('1_ros_repeat_data.csv')
repeat_map <- read_stage_csv('1_repeat_map.csv')
required <- c('source_file','bio_repeat','plate_id','well','original_well','genotype',
              'elicitor','condition','cycle','time_min','RLU','in_analysis_window')
if (!all(required %in% names(ros_repeat_data))) stop('Invalid imported measurement schema.')
if (!is.numeric(ros_repeat_data$RLU) || any(is.infinite(ros_repeat_data$RLU)) ||
    !is.numeric(ros_repeat_data$time_min) || any(!is.finite(ros_repeat_data$time_min))) {
  stop('Invalid numeric response or time.')
}
if (anyDuplicated(ros_repeat_data[c('bio_repeat','plate_id','well','time_min')])) stop('Duplicate observations.')
selected_flag <- as.logical(ros_repeat_data$in_analysis_window)
if (anyNA(selected_flag) || any(selected_flag != (ros_repeat_data$time_min >= 0 & ros_repeat_data$time_min <= 60))) {
  stop('Inconsistent analysis window flags.')
}
structure_status <- unique(repeat_map$replicate_structure_status)
if (length(structure_status) != 1L || is.na(structure_status)) stop('Unresolved replicate structure.')
if (!identical(as.character(repeat_map$bio_repeat), c('R1','R2','R3'))) stop('Review repeat identities.')
files <- stats::setNames(repeat_map$source_file, repeat_map$bio_repeat)
window_data <- ros_repeat_data[selected_flag, ]
keys <- unique(window_data[c('bio_repeat','plate_id','well')])
sample_fields <- c('source_file','bio_repeat','plate_id','well','original_well',
                   'genotype','elicitor','condition')
well_parts <- lapply(seq_len(nrow(keys)), function(i) {
  key <- keys[i,]
  d <- window_data[window_data$bio_repeat == key$bio_repeat &
                    window_data$plate_id == key$plate_id & window_data$well == key$well, ]
  d <- d[order(d$time_min), ]
  if (!identical(as.numeric(d$time_min), seq(0,60,2))) stop('Incomplete acquisition grid.')
  if (length(unique(d$condition)) != 1L) stop('Well changes condition.')
  wt <- d[1L, sample_fields, drop=FALSE]
  wt$metric <- 'sum_RLU'
  wt$window_start_min <- 0
  wt$window_end_min <- 60
  wt$n_expected <- 31L
  wt$n_valid <- sum(!is.na(d$RLU))
  wt$complete_curve <- wt$n_valid == wt$n_expected
  wt$total_RLU <- if (wt$complete_curve) sum(d$RLU) else NA_real_
  wt$total_e3 <- wt$total_RLU / 1000
  wt$exclusion_reason <- if (wt$complete_curve) '' else 'Incomplete common-window curve; total unavailable'
  wt$processing <- 'Raw RLU; no correction or normalization'
  wt$replicate_structure_status <- structure_status
  wt
})
well_totals <- do.call(rbind, well_parts)
rownames(well_totals) <- NULL
if (any(!well_totals$complete_curve)) stop('Resolve incomplete well curves before final aggregation.')

bio_parts <- list()
for (id in names(files)) for (condition in condition_order) {
  d <- well_totals[well_totals$bio_repeat==id & well_totals$condition==condition, ]
  bio_parts[[length(bio_parts)+1L]] <- data.frame(
    bio_repeat=id, genotype=d$genotype[1L], elicitor=d$elicitor[1L], condition=condition,
    n_wells=nrow(d), response_total_RLU=mean(d$total_RLU), response_e3=mean(d$total_e3),
    metric='sum_RLU', window_start_min=0, window_end_min=60,
    processing='Raw RLU; no correction or normalization', replicate_structure_status=structure_status
  )
}
biological_responses <- do.call(rbind,bio_parts)
biological_responses$bio_repeat <- factor(biological_responses$bio_repeat, levels=names(files))
biological_responses$genotype <- factor(biological_responses$genotype, levels=c('Col-0','spe2'))
biological_responses$elicitor <- factor(biological_responses$elicitor, levels=c('ddH₂O','Flagellin22'))
summary_parts <- lapply(condition_order,function(condition) {
  d <- biological_responses[biological_responses$condition==condition, ]
  n <- sum(!is.na(d$response_e3))
  sd <- if (n>=2L) stats::sd(d$response_e3,na.rm=TRUE) else NA_real_
  data.frame(genotype=as.character(d$genotype[1L]),elicitor=as.character(d$elicitor[1L]),
             condition=condition,n_bio=n,mean_e3=if (n) mean(d$response_e3,na.rm=TRUE) else NA_real_,
             sd_e3=sd,se_e3=sd/sqrt(n),metric='sum_RLU',window_start_min=0,window_end_min=60,
             response_unit='10^3 RLU',processing='Raw RLU; no correction or normalization',
             replicate_structure_status=structure_status)
})
biological_summary <- do.call(rbind,summary_parts)
stopifnot(nrow(ros_repeat_data)==5904L,sum(ros_repeat_data$in_analysis_window)==4464L,
          nrow(well_totals)==144L,nrow(biological_responses)==12L,nrow(biological_summary)==4L,
          all(biological_summary$n_bio==3L), all(biological_responses$n_wells==12L),
          !anyDuplicated(biological_responses[c('bio_repeat','genotype','elicitor')]),
          all(table(biological_responses$bio_repeat,biological_responses$genotype,
                    biological_responses$elicitor)==1L))


save_csv(well_totals, '2_well_totals.csv')
save_csv(biological_responses, '2_biological_responses.csv')
save_csv(biological_summary, '2_biological_summary.csv')
cat('STEP 2 COMPLETE: 144 well totals; 12 biological responses; 4 summaries; biological n=3.\n')
cat('OUTPUT:', normalizePath(output, winslash='/'), '\n')
