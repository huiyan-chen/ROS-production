---
name: summarize-ros-timecourse
description: Calculate condition-by-time means, replicate counts, SD, SE, and requested uncertainty measures from ROS luminescence data. Use when a time-course plot needs treatment summaries or error bars, or existing summaries need validation.
metadata:
  short-description: Summarize ROS Time Course
---

# Summarize ROS Time Course

Use this skill when the user wants the following reusable outcome:

> Calculate the replicate summaries and uncertainty needed to draw an accurately labelled ROS time-course figure.

## Workflow

### 1_ Establish whether statistics are needed and validate the input.
   - Accept long-format measurements with `source_file`, `plate_id`, `well`, `condition`, `cycle`, `time_min`, and `RLU`, or an explicitly mapped equivalent schema. Check numeric measurements, missing values, duplicate observation keys, time units, and processing state.
   - For validated compatible summaries, verify their calculations and replicate definition instead of averaging them again. For an individual-sample plot without averaging, return the validated measurements and state that summary statistics were skipped.
### 2_ Define the replicate unit before calculating uncertainty.
   - When biological identities are known, average technical replicates within each biological replicate, condition, and time before calculating biological summaries. Retain experimental blocks and plate membership; combine plates only according to the documented replicate design.
   - Biological replicate IDs can span plates or repeat in unrelated experiments. Establish their full experiment-specific identity instead of pooling by a short label alone.
   - If identities are unknown, calculate descriptive well-level summaries and label `replicate_unit` as `well`. Do not count repeated time points as independent replicates or interpret well-level SE as biological uncertainty.
### 3_ Calculate `ros_summary` for each condition and time, retaining any required experimental blocks.
   - Include `condition`, `time_min`, `n`, `mean_RLU`, `sd_RLU`, `se_RLU`, and `replicate_unit`. Here `n` is the number of nonmissing contributing replicate units at that time, not a fixed plate-wide count.
   - Calculate the arithmetic mean, sample SD with denominator `n - 1`, and `SE = SD / sqrt(n)`. When `n = 0`, return a missing mean; when `n < 2`, return missing SD and SE rather than zero.
   - Default to mean plus/minus SE for a treatment-summary figure. Calculate SD bands or confidence intervals when requested and record the choice. For a requested ordinary 95% t interval, use `mean +/- qt(0.975, df = n - 1) * SE` for `n >= 2` and state its assumptions.
   - Retain missing groups/time points so the plotting stage can show gaps and changing sample counts. Document any exclusions; do not smooth, interpolate, normalize, or subtract background silently. If processing is requested, retain raw values and record the operation and control matching before summarizing.
### 4_ Keep additional analyses tied to the user's request.
   - Perform hypothesis tests only when requested and supported by the experimental design, accounting for repeated observations, matching, and experimental blocks.
   - If AUC or response kinetics are requested, use a defined common analysis window. Calculate trapezoidal AUC on ordered observations, report response multiplied by time units, and flag incomplete curves instead of silently bridging gaps.
   - For peaks, report the maximum observed response and its earliest observed time when tied. Leave all-missing curves' peaks missing. For biological summaries of kinetics, calculate each biological replicate's technical-mean curve first, then its metrics; retain per-well results separately.
### 5_ Verify calculations and export the results.
   - Reconcile condition/time groups, replicate counts, missing-value handling, and aggregation order with the input. Check a representative group's mean and SE independently, including any single-replicate or all-missing groups.
   - Export `ros_summary.csv` without row numbers, contributing replicate-level data when aggregated, executable R code, and settings identifying grouping, processing, replicate units, exclusions, and uncertainty. Save requested response metrics separately from time-point summaries.
   - Preserve earlier outputs and pass the validated summary and uncertainty definition to the plotting stage. Do not claim statistical significance from mean curves or overlapping/nonoverlapping error bars alone.

## Final response

Link the summary tables, code, and settings. Report the grouping, replicate unit and counts, uncertainty definition, missing-data handling, and calculations verified. State whether statistics were calculated, reused, or skipped, and distinguish descriptive well-level results from biological inference.
