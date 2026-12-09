# Typeset the control name with a true subscript in plot labels.
chemical_labels <- function(values) {
  control <- paste0("ddH", "\u2082", "O")
  as.expression(lapply(as.character(values), function(value) {
    position <- regexpr(control, value, fixed = TRUE)[1L]
    if (is.na(position) || position < 0L) return(value)
    before <- substr(value, 1L, position - 1L)
    after <- substring(value, position + nchar(control))
    bquote(.(before) * plain(ddH)[2] * plain(O) * .(after))
  }))
}

# Keep Unicode treatment labels intact when Windows starts R in an ASCII locale.
if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}

# Reproduce the gp2 ROS analysis using base R only.
# Run from the repository root:
# Rscript gp2/gp2/analyze_gp2.R [input.csv] [new-output-directory]
# Timing and treatment mapping come from the accompanying gp2 lineplot.R.

args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args) >= 1L) args[1L] else "gp2/gp2/gp2.csv"
output <- if (length(args) >= 2L) args[2L] else file.path(
  dirname(input), "output", paste0("gp2_", format(Sys.time(), "%Y%m%d_%H%M%S"))
)
if (!file.exists(input)) stop("Input file does not exist: ", input)
if (dir.exists(output) || file.exists(output)) stop("Output already exists: ", output)

interval_min <- 2
first_time_min <- 0
mapping <- data.frame(
  group = c("A", "B", "C", "D"),
  genotype = c("Col-0", "Col-0", "spe2", "spe2"),
  treatment = c("ddH₂O", "Flagellin22", "ddH₂O", "Flagellin22"),
  label = c("Col-0 + ddH₂O", "Col-0 + Flagellin22", "spe2 + ddH₂O", "spe2 + Flagellin22")
)
palette <- c("#237A57", "#C04432", "#3069A3", "#8B55A2")

raw <- utils::read.csv(input, check.names = FALSE, stringsAsFactors = FALSE,
                       na.strings = c("", "NA", "NaN"), fileEncoding = "UTF-8")
if (!nrow(raw) || anyDuplicated(names(raw))) stop("Empty input or duplicate column names.")
cycle_columns <- which(grepl("^[0-9]+$", names(raw)))
id_columns <- setdiff(seq_along(raw), cycle_columns)
if (length(id_columns) != 1L || length(cycle_columns) < 2L) {
  stop("Expected one sample-ID column and at least two numbered cycle columns.")
}
cycles <- as.integer(names(raw)[cycle_columns])
cycle_columns <- cycle_columns[order(cycles)]
cycles <- sort(cycles)
if (anyDuplicated(cycles) || min(cycles) != 1L || any(diff(cycles) != 1L)) {
  stop("Expected unique consecutive cycles starting at one; resolve missing cycles explicitly.")
}
well <- trimws(as.character(raw[[id_columns]]))
if (anyNA(well) || anyDuplicated(well) || any(!grepl("^[A-D][0-9]+$", well))) {
  stop("Expected unique well IDs in mapped rows A-D, such as A1 or A10.")
}
groups <- sub("[0-9]+$", "", well)
numeric_columns <- lapply(cycle_columns, function(j) {
  value <- raw[[j]]
  converted <- suppressWarnings(as.numeric(value))
  if (any(!is.na(value) & is.na(converted)) || any(is.infinite(converted))) {
    stop("Nonnumeric or infinite measurement in cycle ", names(raw)[j])
  }
  converted
})
values <- do.call(cbind, numeric_columns)
times <- first_time_min + (cycles - 1L) * interval_min
source_file <- normalizePath(input, winslash = "/", mustWork = TRUE)
sample_map <- data.frame(
  source_file = source_file, experiment = "gp2", well = well, group = groups,
  genotype = mapping$genotype[match(groups, mapping$group)],
  treatment = mapping$treatment[match(groups, mapping$group)],
  label = mapping$label[match(groups, mapping$group)],
  biological_replicate = NA_character_, technical_replicate = NA_character_
)

# Matrix values are flattened in cycle order, preserving every well/cycle pair.
long <- sample_map[rep(seq_len(nrow(sample_map)), times = length(cycles)), ]
rownames(long) <- NULL
long$cycle <- rep(cycles, each = nrow(raw))
long$time_min <- rep(times, each = nrow(raw))
long$raw_RLU <- as.vector(values)
long$processed_RLU <- long$raw_RLU
long$processing <- "Raw RLU; no correction"

summary_rows <- lapply(mapping$group, function(g) {
  do.call(rbind, lapply(seq_along(cycles), function(k) {
    y <- values[groups == g, k]
    n <- sum(!is.na(y))
    sd <- if (n >= 2L) stats::sd(y, na.rm = TRUE) else NA_real_
    data.frame(
      group = g, label = mapping$label[match(g, mapping$group)],
      cycle = cycles[k], time_min = times[k], n_wells = n,
      mean_RLU = if (n) mean(y, na.rm = TRUE) else NA_real_,
      sd_RLU = sd, se_RLU = sd / sqrt(n), replicate_unit = "well"
    )
  }))
})
summary_table <- do.call(rbind, summary_rows)

response_metrics <- function(y, t) {
  complete <- all(is.finite(y))
  valid <- which(is.finite(y))
  peak <- if (length(valid)) max(y[valid]) else NA_real_
  peak_time <- if (length(valid)) t[which(!is.na(y) & y == peak)[1L]] else NA_real_
  auc <- if (complete && length(t) >= 2L) {
    sum(diff(t) * (head(y, -1L) + tail(y, -1L)) / 2)
  } else NA_real_
  data.frame(auc_RLU_min = auc, peak_RLU = peak, time_to_peak_min = peak_time,
             complete_curve = complete, n_valid_cycles = length(valid))
}
metrics <- cbind(sample_map, do.call(rbind, lapply(seq_len(nrow(values)), function(i) {
  response_metrics(values[i, ], times)
})))

# Check calculation behavior with a known integral, a tied peak, and a missing cycle.
known <- response_metrics(c(0, 2, 0), c(0, 2, 4))
stopifnot(known$auc_RLU_min == 4, known$time_to_peak_min == 2,
          response_metrics(c(2, 2, 0), c(0, 2, 4))$time_to_peak_min == 0,
          is.na(response_metrics(c(1, NA, 3), c(0, 2, 4))$auc_RLU_min),
          nrow(long) == nrow(raw) * length(cycles),
          !anyDuplicated(long[c("well", "cycle")]),
          nrow(summary_table) == nrow(mapping) * length(cycles))

draw_summary <- function() {
  old <- graphics::par(mar = c(5, 5, 4.5, 1.5), family = "sans")
  on.exit(graphics::par(old))
  bounds <- range(c(0, summary_table$mean_RLU - summary_table$se_RLU,
                    summary_table$mean_RLU + summary_table$se_RLU), finite = TRUE)
  graphics::plot(range(times), bounds, type = "n", xlab = "Time (min)",
                 ylab = "Luminescence (raw RLU)", main = "gp2 | ROS time course",
                 las = 1, bty = "l")
  graphics::grid(col = "#E7E9EC")
  for (i in seq_len(nrow(mapping))) {
    d <- summary_table[summary_table$group == mapping$group[i], ]
    ok <- is.finite(d$mean_RLU) & is.finite(d$se_RLU)
    graphics::arrows(d$time_min[ok], d$mean_RLU[ok] - d$se_RLU[ok],
                     d$time_min[ok], d$mean_RLU[ok] + d$se_RLU[ok],
                     angle = 90, code = 3, length = 0.025,
                     col = grDevices::adjustcolor(palette[i], 0.5))
    graphics::lines(d$time_min, d$mean_RLU, col = palette[i], lwd = 2)
  }
  counts <- vapply(mapping$group, function(g) sum(groups == g), integer(1))
  graphics::legend("topright", chemical_labels(paste0(mapping$label, " (", counts, " wells)")),
                   col = palette, lwd = 2, bty = "n", cex = 0.85)
  graphics::mtext("Mean +/- SE across wells; biological replicate identities unavailable",
                  side = 3, line = 0.5, cex = 0.8)
}

draw_individual <- function() {
  old <- graphics::par(mfrow = c(2, 2), mar = c(4.5, 5, 3, 1),
                       oma = c(3, 0, 3, 0), family = "sans")
  on.exit(graphics::par(old))
  shared_ylim <- range(c(0, values), finite = TRUE)
  for (i in seq_len(nrow(mapping))) {
    selected <- which(groups == mapping$group[i])
    graphics::plot(range(times), shared_ylim, type = "n", xlab = "Time (min)",
                   ylab = "Raw RLU", main = chemical_labels(paste0(mapping$label[i], " | n = ", length(selected))),
                   las = 1, bty = "l")
    graphics::grid(col = "#E7E9EC")
    for (j in selected) graphics::lines(times, values[j, ],
                                       col = grDevices::adjustcolor(palette[i], 0.3), lwd = 1)
    d <- summary_table[summary_table$group == mapping$group[i], ]
    graphics::lines(d$time_min, d$mean_RLU, col = palette[i], lwd = 2.5)
  }
  graphics::mtext("gp2 | Individual well responses", outer = TRUE, side = 3,
                  line = 0.5, font = 2, cex = 1.1)
  graphics::mtext("Thin lines: individual wells. Thick lines: well mean. Shared y-axis scale.",
                  outer = TRUE, side = 1, line = 1, cex = 0.8)
}

if (!dir.create(output, recursive = TRUE)) stop("Could not create output directory.")
save_csv <- function(object, name) utils::write.csv(object, file.path(output, name),
                                                  row.names = FALSE, na = "", fileEncoding = "UTF-8")
save_csv(sample_map, "sample_map.csv")
save_csv(long, "processed_long.csv")
save_csv(summary_table, "timepoint_summary.csv")
save_csv(metrics, "well_response_metrics.csv")
for (name in c("summary", "individual")) {
  draw <- if (name == "summary") draw_summary else draw_individual
  figure_height <- if (name == "individual") 1500 else 1200
  grDevices::png(file.path(output, paste0(name, ".png")), width = 1800, height = figure_height, res = 180)
  tryCatch(draw(), finally = grDevices::dev.off())
  grDevices::cairo_pdf(file.path(output, paste0(name, ".pdf")), width = 10, height = figure_height / 180)
  tryCatch(draw(), finally = grDevices::dev.off())
}
settings <- list(
  input = source_file, input_md5 = unname(tools::md5sum(input)),
  metadata_source = "gp2/gp2/gp2 lineplot.R: treatment mapping and time = cycle * 2 - 2",
  interval_min = interval_min, first_time_min = first_time_min,
  analysis_window_min = range(times), n_wells = nrow(raw), n_cycles = length(cycles),
  n_missing_measurements = sum(is.na(values)), replicate_unit = "well",
  biological_replicates = "Unknown; no biological inference or hypothesis tests",
  uncertainty = "SE = sample SD / sqrt(number of nonmissing wells); descriptive only",
  processing = "Raw RLU; no correction, normalization, smoothing, interpolation, or exclusions",
  auc = "Per-well trapezoidal AUC over full window; missing for incomplete curves",
  peak = "Maximum observed per well; earliest time for ties",
  companion_csv = "gp2 (SPE2 R3).csv is not pooled into this analysis",
  analysis_engine = R.version.string,
  generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
)
dput(settings, file = file.path(output, "settings.R"))
writeLines(capture.output(utils::sessionInfo()), file.path(output, "sessionInfo.txt"))
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script_arg)) {
  file.copy(sub("^--file=", "", script_arg[1L]), file.path(output, "analyze_gp2.R"))
}

# Reopen exported tables and check dimensions and sample/cycle preservation.
reloaded <- utils::read.csv(file.path(output, "processed_long.csv"), fileEncoding = "UTF-8")
stopifnot(nrow(reloaded) == length(values),
          length(unique(reloaded$well)) == nrow(raw),
          length(unique(reloaded$cycle)) == length(cycles),
          isTRUE(all.equal(reloaded$raw_RLU, as.vector(values))),
          all(file.info(file.path(output, c("summary.png", "summary.pdf", "individual.png",
                                           "individual.pdf")))$size > 0))
validation <- c(
  paste("PASS:", nrow(raw), "unique wells;", length(cycles), "cycles;", nrow(long), "observations"),
  paste("PASS: time range", paste(range(times), collapse = " to "), "minutes"),
  paste("PASS:", sum(is.na(values)), "missing measurements; no samples excluded"),
  "PASS: known-integral, tied-peak, and incomplete-curve calculation checks",
  "PASS: exported long table reread and matched to input measurements",
  "PASS: all four plot files exist and are nonempty",
  "LIMITATION: SE describes wells; biological replicate identities unavailable"
)
writeLines(validation, file.path(output, "validation.txt"))
cat(paste(validation, collapse = "\n"), "\n")
cat("OUTPUT:", normalizePath(output, winslash = "/"), "\n")
