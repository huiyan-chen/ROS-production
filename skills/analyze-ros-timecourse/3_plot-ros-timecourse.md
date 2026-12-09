---
name: plot-ros-timecourse
description: Draw publication-style ROS time-course figures with ggplot2 and ggpubr, using time on the x-axis, RLU on the y-axis, distinct coloured condition lines, and labelled uncertainty when available. Use after measurements or summaries have been validated.
metadata:
  short-description: Plot ROS Time Course
---

# Plot ROS Time Course

Use this skill when the user wants the following reusable outcome:

> Draw a publication figure showing time against RLU, with one distinguishable coloured response line per treatment condition and clearly defined error bars when needed.

## Workflow

### 1_ Inspect the plotting inputs and requested figure.
   - For treatment summaries, require `condition`, `time_min`, `mean_RLU`, the selected uncertainty columns, `n`, and `replicate_unit`, with processing and grouping documented.
   - For individual-sample curves, require `condition`, `time_min`, `RLU`, and identifiers distinguishing samples across plates. An individual curve needs no calculated SE; several wells must not be connected into a single treatment line accidentally.
   - Use the summary stage when means or uncertainty are missing. Do not compute a second mean of already-averaged values or derive uncertainty from the number of time points.
   - Check that `ggplot2` and `ggpubr` are available. If unavailable, report the missing packages and provide prepared R code; do not silently replace them with base graphics or claim the figure was generated.
### 2_ Establish labels, ordering, and axes.
   - Use numeric `time_min` on the x-axis and mean RLU or individual RLU on the y-axis. Label axes `Time (min)` and `Luminescence (RLU)`, explicitly describing any correction or normalization and its resulting units.
   - Use full condition labels that distinguish genotype and treatment where relevant. Keep treatment order and colour mapping consistent between figures and panels.
   - Retain actual acquisition times. Do not horizontally dodge treatment curves, smooth observations, or silently connect across missing intervals. If absent rows would bridge a gap, retain explicit missing rows or separate valid curve segments.
### 3_ Build the figure with `ggplot2` and style it with `ggpubr`.
   - For the default treatment figure, map time to x, mean RLU to y, and condition to both colour and group. Draw one line per condition, using a named, colourblind-friendly palette. Add a distinguishing line type when colour alone is insufficient.
   - Add mean plus/minus SE error bars when supported by the summary. Use the requested SD or confidence bounds instead when specified, and omit unavailable uncertainty for `n < 2` without hiding the valid mean.
   - Keep individual-sample lines grouped by sample identity if requested. Use lighter lines or separate panels to maintain readability, and explain any overlaid means.
   - Apply `ggpubr::theme_pubr()` with readable text, clean axes, balanced line widths, and a legend that does not obscure measurements. Use approximately 9-11 point text at final figure size unless a journal or user specifies otherwise.
   - Choose axis limits from the data and uncertainty bounds, retaining negative corrected values and complete error bars. Do not reuse experiment-specific ranges or log-transform the axes without an explicit reason and label.
### 4_ Save editable, publication-oriented outputs.
   - Use `ggplot2::ggsave()` with an explicit plot object. Default to a 180 by 120 mm figure, a 300 dpi PNG preview, and a vector PDF; follow user or journal requirements when supplied.
   - Save the plot object as RDS, executable plotting code, the exact plot-data table, and settings recording colour mapping, treatment order, dimensions, uncertainty, processing, package versions, and input provenance.
   - Provide a caption defining the response, conditions, replicate unit/counts, and error bars. Report variable `n` when it changes over time. Do not add significance markers without an executed, appropriate statistical analysis.
   - Write to a new output folder or distinct filenames, preserving earlier results.
### 5_ Verify the exported figure.
   - Check that each intended condition is represented, times are numerically ordered, colours match the legend, and the plotted values and bounds match the input summaries.
   - Open the saved preview and inspect text size, clipping, overlapping labels, legend placement, visible gaps, and error bars. Confirm the PNG, PDF, RDS, code, and plot data exist and can be read with the appropriate tools.
   - Distinguish figures actually rendered and inspected from code prepared for later execution. Record missing dependencies or unresolved metadata as limitations.

## Final response

Link the PNG, PDF, editable plot object, plotting code, plot data, and settings. Briefly describe the time range, response processing, colour/group mapping, replicate counts, error-bar meaning, and visual checks. State any limitations affecting publication use without claiming a journal-specific requirement was checked unless it was supplied.
