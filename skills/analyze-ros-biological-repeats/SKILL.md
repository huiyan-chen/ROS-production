---
name: analyze-ros-biological-repeats
description: Coordinate extracting ROS biological-repeat measurements, quantifying common-window responses, performing blocked factorial ANOVA with Tukey comparisons, and drawing an annotated summary figure. Use to compare gp2 genotypes and elicitors across independent experiments.
metadata:
  short-description: Analyze ROS Biological Repeats
---

# Analyze ROS Biological Repeats

Use this skill when the user wants the following reusable outcome:

> Summarize a common ROS measurement window across biological repeats and produce a figure whose means, uncertainty, ANOVA labels, and post-hoc comparisons are traceable to the experimental design.

## Skill pack summary

This is an instruction-only pack with four stages. Read the relevant linked skill for a partial task, or use all four in order for a complete analysis. The pack does not bundle R programs or claim that its biological aggregation or statistical model has already been verified experimentally.

| Step | Skill | Result files |
| --- | --- | --- |
| 1 | [Extract ROS Biological Repeats](1_extract-ros-biological-repeats.md) | `1_ros_repeat_data.csv`, `1_repeat_map.csv` |
| 2 | [Summarize ROS Biological Repeats](2_summarize-ros-biological-repeats.md) | `2_well_totals.csv`, `2_biological_responses.csv`, `2_biological_summary.csv` |
| 3 | [Compare ROS Biological Repeats](3_compare-ros-biological-repeats.md) | `3_anova_results.csv`, `3_posthoc_results.csv`, `3_plot_annotations.csv` |
| 4 | [Plot ROS Biological Summary](4_plot-ros-biological-summary.md) | `4_ros_biological_summary.pdf`, `4_plot_data.csv` |

For executed analyses, save only CSV and PDF results in the requested output folder, unless the user requests additional artifacts. Preserve earlier results. Temporary code and inspection previews may be used without adding scripts, PNGs, RDS files, or text logs to that result folder.

The gp2 starting configuration is:

- R1: `gp2/gp2 f1/gp2 f1.csv`; R2: `gp2/gp2 f2/gp2 f2.csv`; R3: `gp2/gp2/gp2.csv`.
- The files labelled SPE2 R1/R2/R3 are alternate copies, not additional repeats. Confirm input identities when running the pack.
- Each experiment has Col-0 and spe2 under ddH₂Oand Flagellin22; use its accompanying experiment script for the well mapping and time conversion.
- Compare 0-60 minutes: 31 measurements at two-minute intervals. Preserve R3's measurements beyond 60 minutes in the imported table, but exclude them explicitly from this summary window.
- Default response: summed raw RLU, with a second display column divided by 1,000. This is a discrete sum, not time-integrated AUC.
- Proposed aggregation: wells are within-repeat subsamples, averaged to one response per condition per biological repeat. Confirm that interpretation before inferential analysis; file names alone do not establish biological independence.

## Workflow

### 1_ Use step 1 to establish the canonical repeat files, sample mapping, timing, and replicate structure. Keep explicit `bio_repeat`, `plate_id`, `well`, `genotype`, `elicitor`, and `condition` fields; never recover biological factors by splitting a display label at hyphens.
### 2_ Use step 2 to calculate well totals and biological-repeat responses. Carry `metric`, `window_start_min`, `window_end_min`, processing, and replicate-structure status into the response tables. Require a common acquisition grid for discrete sums.
### 3_ Use step 3 only on confirmed biological-repeat responses. Default to `response_e3 ~ bio_repeat + genotype * elicitor`, with all predictors categorical. Use `stats` for ANOVA and `emmeans` for one Tukey-adjusted family of six comparisons among the four genotype-elicitor combinations.
### 4_ Use step 4 to draw biological means plus/minus SE and all biological-repeat points with `ggplot2` and `ggpubr`. Add model-derived ANOVA results and selected Tukey-adjusted comparisons; do not run a second, inconsistent test in a plotting layer.
### 5_ Verify the data contracts between stages. `2_biological_responses.csv` contains one `response_e3` per biological repeat and condition; `2_biological_summary.csv` contains `n_bio`, `mean_e3`, `sd_e3`, and `se_e3` per condition. Model results and figure labels must use those same responses, factors, window, and units.
### 6_ Reconcile expected gp2 counts before claiming completion: 5,904 full imported observations, 4,464 observations in the common window, 144 well totals, 12 biological responses, four condition summaries, and biological n = 3 per condition when no values are missing or excluded. If counts differ, investigate and report the cause rather than forcing the expected result.

## Final response

Link the generated CSV and PDF results. State completed stages, source repeats, response metric and window, aggregation, biological sample counts, uncertainty, model, and multiplicity adjustment. Distinguish executed and verified work from prepared or blocked analysis, and explain unresolved experimental assumptions or runtime limitations.
