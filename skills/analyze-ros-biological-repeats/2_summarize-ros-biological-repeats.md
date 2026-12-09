---
name: summarize-ros-biological-repeats
description: Calculate common-window ROS totals per well, aggregate within biological repeats, and summarize means, SD, and SE across biological repeats. Use after repeat extraction and before ANOVA or a biological-repeat summary figure.
metadata:
  short-description: Summarize ROS Biological Repeats
---

# Summarize ROS Biological Repeats

Use this skill when the user wants the following reusable outcome:

> Convert individual well time courses into one response per condition per biological repeat, then calculate biological means and uncertainty without treating subsample wells as independent experiments.

## Workflow

### 1_ Validate the extracted data and response definition.
   - Read `1_ros_repeat_data.csv` and `1_repeat_map.csv`, or a documented equivalent. Require explicit repeat/well/condition identities, numeric RLU and time, and one observation per acquisition/well/time.
   - Default to raw summed RLU over 0-60 minutes inclusive for gp2_Verify that all compared wells use the same 31 scheduled time points. Record `metric = sum_RLU`, window bounds, and processing.
   - Preserve raw values. Do not subtract background, normalize, smooth, or replace a sum with AUC without an explicit analysis choice. If AUC is requested, use a defined common window and report its response-times-time units separately.
### 2_ Calculate each well's response before combining replicates.
   - Sum the selected RLU values for each `bio_repeat`, `plate_id`, `well`, and condition. Keep the original `total_RLU` and `total_e3 = total_RLU / 1000`.
   - Record expected and valid time-point counts and `complete_curve`. Leave the total missing for an incomplete curve by default; do not use `rowSums(..., na.rm = TRUE)` to produce an unlabelled partial-window total.
   - Save `2_well_totals.csv` with these values, identifiers, factor annotations, metric, window, completeness, and any explicit exclusion reason.
### 3_ Aggregate within each biological repeat according to the established design.
   - When wells are confirmed within-repeat subsamples, average their complete well totals within each biological repeat, genotype, and elicitor. Keep one response per repeat and condition, including the number of contributing wells.
   - If the structure is still unconfirmed, descriptive aggregates may be prepared, but mark them provisional. Do not present them as verified biological units or permit inferential testing until the design is resolved.
   - Resolve incomplete or excluded wells explicitly before treating an aggregate as final. Avoid unintended weighting across plates or unequal subsample groups; use the documented specimen hierarchy when wells do not share equal status.
   - Save `2_biological_responses.csv` with `bio_repeat`, `genotype`, `elicitor`, `condition`, `n_wells`, `response_total_RLU`, `response_e3`, metric, window bounds, processing, and `replicate_structure_status`. Average well totals, not time-point SEs or prior figure summaries.
### 4_ Summarize across biological repeats.
   - For each condition, calculate `n_bio`, `mean_e3`, sample `sd_e3`, and `se_e3 = sd_e3 / sqrt(n_bio)` from the repeat-level responses.
   - Count only nonmissing biological responses, retaining unavailable conditions. Return a missing mean for n = 0 and missing SD/SE for n < 2; do not replace unavailable uncertainty with zero.
   - Save `2_biological_summary.csv` with genotype, elicitor, condition, biological sample counts, these statistics, metric, window, units, and structure status. These SEs describe variation among biological-repeat means, not model-based confidence intervals.
### 5_ Verify aggregation and hand off the tables.
   - Recalculate representative well totals and repeat means independently. Reconcile all contributing wells and repeats; check that each repeat contributes at most one final value per condition.
   - For complete gp2 data under the proposed design, expect 144 well totals, 12 biological responses, four condition summaries, and n = 3 per condition. Never obtain n = 36 by pooling wells across experiments.
   - Preserve previous outputs and export only CSV results. Pass the biological-response table to statistics and the response/summary tables to plotting; no ANOVA is performed by this skill.

## Final response

Link the three CSV outputs. State the metric, common window, scaling, well-to-biological aggregation, biological counts, exclusions or incomplete curves, uncertainty definition, and verification performed. Distinguish provisional descriptive aggregates from a confirmed biological design.
