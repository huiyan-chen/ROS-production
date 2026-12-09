---
name: analyze-ros-timecourse
description: Process plate-reader ROS luminescence time-course data, annotate samples, summarize replicate responses, quantify response kinetics, and generate reproducible plots and tables. Use for reactive oxygen species burst assays measured over time in relative light units (RLU).
metadata:
  short-description: Analyze ROS Time Course
---

# Analyze ROS Time Course

Use this skill when the user wants the following reusable outcome:

> Turn raw ROS luminescence measurements and experimental metadata into traceable time-course plots, replicate summaries, and requested response measurements using a reproducible R analysis.

## Workflow

### 1_ Inspect the measurements and existing analysis before choosing a transformation.
   - Identify sample or well IDs, measurement columns, timestamps or cycle numbers, missing values, nonnumeric entries, and duplicate records. Use plate or experiment IDs when well names repeat across files.
   - Support wide plate-reader tables and already-long tables. In a wide table, detect all measurement columns and sort cycles numerically. Never silently truncate to a fixed range such as columns 2-32.
   - Treat `linear-plot.R`, when available, as an example of the intended analysis. Its 31-cycle selection, A-H treatment mapping, two-minute interval, file paths, and axis ranges are experiment-specific choices.

### 2_ Establish the experimental metadata and time scale from supplied files and instructions.
   - Obtain the sample-to-genotype/treatment mapping, biological and technical replicate identities, and relevant plate or experiment identifiers. A sample sheet or an explicit user-provided mapping is sufficient; do not infer treatment from plate position alone.
   - Use recorded timestamps when available. Otherwise obtain the sampling interval, its units, and the time assigned to the first cycle. For cycles starting at one, calculate `time = first_time + (cycle - 1) * interval`.
   - Ask for unresolved metadata before producing results that depend on it. Do not invent treatment names, assume two-minute sampling, or call wells independent biological replicates. Continue input inspection and clearly labelled well-level descriptions when possible.

### 3_ Prepare a traceable long-format dataset.
   - Retain source file, sample identity, cycle, time, raw RLU, and available experimental annotations. Parse full well identifiers such as A10 without losing digits.
   - Validate that each sample has at most one observation per time point and that its time values are ordered and unambiguous. Resolve duplicate observations explicitly rather than silently averaging them.
   - Preserve the input files. Use explicit paths, explicit column references, and qualified R functions where package names conflict; avoid `attach()`, `detach()`, and machine-specific working directories.

### 4_ Apply only the processing needed for the requested analysis.
   - Default to raw RLU with no background subtraction, normalization, smoothing, interpolation, or automatic sample exclusion.
   - If correction is requested, establish the control matching or baseline window and calculation first. Keep raw and processed values separately, retain negative corrected values, and record processing order and units.
   - Flag missing or invalid observations and document their handling. Record every exclusion and its reason; do not silently convert invalid text to zero or remove unusual curves.

### 5_ Summarize the appropriate replicate unit at each time point.
   - When biological replicate identities are known, average technical replicates within each biological replicate and condition before calculating treatment summaries. Preserve plate or experiment membership and avoid combining unrelated replicate IDs.
   - Calculate the mean, count of nonmissing replicate units, standard deviation, and standard error (`SD / sqrt(n)`). Use missing values for SD and SE when fewer than two replicate units contribute.
   - If replicate identities are unknown, report descriptive well-level summaries and label their counts and variability accordingly. Do not present well-level SE as uncertainty across biological replicates.
   - Perform statistical comparisons only when requested and supported by the experimental design. Account for repeated measurements from the same sample and any matching or experimental blocks.

### 6_ Calculate response measurements when requested.
   - Use an explicit analysis window and the same processing convention across compared samples. Default to the full recorded window; disclose unequal sample coverage before making comparisons.
   - Calculate AUC for each sample using the trapezoidal sum over ordered observations: `sum((y[i] + y[i+1]) / 2 * (t[i+1] - t[i]))`. Report RLU multiplied by the time unit, or the corresponding processed-response units.
   - Report the maximum observed response and the earliest observed time attaining that maximum. Do not describe the observed maximum as a fitted or continuous peak.
   - Flag incomplete curves. By default, leave full-window AUC missing when required observations are missing or fewer than two time points exist; do not bridge gaps silently. Label peaks from incomplete curves and return missing peak values for curves with no valid observations.
   - Retain per-well measurements. For biological summaries of response measurements, calculate each biological replicate's mean technical-replicate curve first, then calculate its AUC and peak; state this aggregation order.

### 7_ Generate figures and reproducible outputs appropriate to the request.
   - By default, show individual sample curves and a treatment summary with mean plus/minus SE, clearly identifying the replicate unit. Follow a requested alternative uncertainty measure and label it explicitly.
   - Label time units, response units, treatment names, and processing state. Use data-driven axis limits that include negative corrected responses and error bars; keep missing segments visibly disconnected.
   - Export processed long-format data, time-point summaries, and figures to the requested destination or a dedicated analysis output folder. Export response measurements when calculated. Use CSV tables without added row-number columns and save figures explicitly, using PNG and PDF by default.
   - Save executable R analysis code and a settings record covering input paths, sample mapping, time conversion, processing, exclusions, analysis window, replicate aggregation, and software versions. Use distinct output names for new runs to preserve earlier results.

### 8_ Verify the executed analysis and inspect its outputs.
   - Reconcile input and output sample/cycle counts, including explicit exclusions. Check time endpoints, treatment mapping, replicate counts, missing-value handling, and any calculated measurements.
   - Inspect saved figures for clipped curves or error bars, incorrect labels, and misleading missing-data connections. Confirm exported tables and figures exist and can be read.
   - Distinguish completed and verified work from user-reported execution, failed attempts, and proposed analyses. If R or a required dependency is unavailable, report the limitation and provide the prepared code without claiming it ran or installing software automatically.

## Final response

Link the generated code, tables, figures, and settings. Briefly state the time scale, processing, replicate unit and counts, uncertainty measure, requested response measurements, and verification performed. Identify unresolved metadata or incomplete analyses, and keep biological interpretation within what the experiment and completed analysis support.
