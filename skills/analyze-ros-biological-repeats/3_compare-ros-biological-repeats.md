---
name: compare-ros-biological-repeats
description: Fit blocked genotype-by-elicitor ANOVA to confirmed biological-repeat ROS responses and calculate Tukey-adjusted condition comparisons. Use for inferential analysis and figure-annotation tables after repeat-level quantification.
metadata:
  short-description: Compare ROS Biological Repeats
---

# Compare ROS Biological Repeats

Use this skill when the user wants the following reusable outcome:

> Test genotype, elicitor, and their interaction across independent biological repeats, then export adjusted post-hoc comparisons and figure labels derived from the same fitted model.

## Workflow

### 1_ Establish that the input supports biological inference.
   - Read `2_biological_responses.csv` and the repeat design. Require one final response per biological repeat and genotype-elicitor combination, a common metric/window/processing, and confirmed independent experiments with the documented within-repeat aggregation.
   - Use `response_e3` as the response and categorical `bio_repeat`, `genotype`, and `elicitor` as predictors. Never substitute raw well totals, pooled well-level n, or plotted means/SE as the model observations.
   - For the default gp2 design, require all four combinations in each of three repeats. Flag missing cells, unconfirmed structure, confounding, or a different matching design before fitting the default model.
### 2_ Check dependencies and the model's suitability.
   - Use R's `stats` package for ANOVA and `emmeans` for post-hoc comparisons. Check availability and report missing dependencies; do not claim tests executed when only code was prepared.
   - Inspect responses by repeat/condition and residual patterns, including variance differences, unusual influence, and experimental independence. With n = 3 biological repeats, a nonsignificant normality test does not establish that the assumptions hold.
   - The default model treats repeat as a fixed blocking factor and assumes an additive block effect with suitable residual errors. If the design, missingness, or diagnostic patterns make this model unsuitable, flag the issue before producing inferential labels. Do not silently switch models, transform responses, or delete observations to obtain significance.
### 3_ Fit the blocked factorial ANOVA.
   - Fit `stats::aov(response_e3 ~ bio_repeat + genotype * elicitor, data = biological_responses)` using the confirmed complete balanced design.
   - Export `3_anova_results.csv` with model formula, response metric/window, each term, sums and mean squares, numerator/residual degrees of freedom, F statistics, p-values, and a diagnostic/model-status note. Keep residual and block information, not only significant experimental terms.
   - Report genotype, elicitor, and interaction results separately. If an interaction is present, interpret genotype differences within elicitors rather than describing an averaged genotype effect as universal.
### 4_ Calculate one explicitly defined post-hoc comparison family.
   - Obtain the four combination means with `emmeans::emmeans(fit, ~ genotype * elicitor)` and use `pairs(..., adjust = "tukey")` for all six pairwise comparisons as one family at alpha = 0.05.
   - Export `3_posthoc_results.csv` with both conditions' explicit factor identities, contrast direction, estimated difference, SE, degrees of freedom, Tukey-adjusted p-value, simultaneous 95% confidence limits, family definition, and adjustment method.
   - Do not form two separately adjusted families and describe them as one six-comparison Tukey analysis. Use the model's Tukey procedure; `stats::p.adjust()` does not implement Tukey HSD.
   - Export the complete comparison family regardless of which comparisons will be drawn. Do not select a test or suppress results according to whether their p-values cross 0.05.
### 5_ Prepare figure annotations and verify the statistical handoff.
   - Save `3_plot_annotations.csv` with annotation type, term or condition pair, F statistic and degrees of freedom where applicable, raw ANOVA p-value or adjusted post-hoc p-value, formatted label, model/adjustment identity, and validity status. Leave irrelevant fields empty for that annotation type.
   - Include three ANOVA term labels and, by default, the two genotype comparisons within ddH₂O and Flagellin22_Their adjusted p-values must come from the full six-comparison family, not freshly fitted pairwise tests.
   - Format labels from numeric results; never report a rounded value as p = 0. Never reuse the hardcoded significance letters in `barplot.R` or infer significance from error-bar overlap.
   - Verify input row counts, factor identities, model rank, residual degrees of freedom, six unique post-hoc pairs, and agreement between numeric results and annotation labels. For a complete 12-response balanced design, the proposed model has six residual degrees of freedom; inspect deviations rather than hardcoding that value in labels.
   - Export only CSV results. If the design/model is unresolved, report the stage as incomplete and withhold inferential annotations instead of exporting apparently valid significance labels.

## Final response

Link ANOVA, post-hoc, and annotation CSVs. State biological n, model, block definition, diagnostic limitations, comparison family, alpha, adjustment, and completed checks. Distinguish model-level ANOVA results from pairwise post-hoc findings, and identify anything that prevents valid inference.

R references: [ANOVA](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/aov.html), [emmeans comparisons](https://rvlenth.github.io/emmeans/articles/comparisons.html), [interaction interpretation](https://rvlenth.github.io/emmeans/articles/interactions.html).
