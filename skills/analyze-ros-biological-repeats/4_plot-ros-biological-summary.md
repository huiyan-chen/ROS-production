---
name: plot-ros-biological-summary
description: Draw grouped ROS biological-repeat bars with ggplot2 and ggpubr, overlay repeat points, and add verified ANOVA labels and Tukey-adjusted comparisons. Use after biological summaries and statistical annotation tables are available.
metadata:
  short-description: Plot ROS Biological Summary
---

# Plot ROS Biological Summary

Use this skill when the user wants the following reusable outcome:

> Draw a publication figure showing biological mean responses, uncertainty and individual repeats, with ANOVA and post-hoc annotations taken directly from verified statistical results.

## Workflow

### 1_ Validate the plotting and statistical inputs.
   - Read `2_biological_responses.csv`, `2_biological_summary.csv`, `3_anova_results.csv`, and `3_plot_annotations.csv`, with the post-hoc table available for cross-checking.
   - Check identical metric, window, units, factor labels, aggregation, and repeat identities across inputs. Reconcile every displayed biological-response point with the values used to fit the model.
   - Require valid, completed statistical results before displaying inferential labels. If statistics are pending or unsuitable, offer or generate a clearly labelled descriptive-only figure when requested, with no fabricated p-values or significance marks.
   - Check `ggplot2` and `ggpubr` availability. Report missing dependencies and prepared work honestly; do not silently replace the requested plotting packages.
### 2_ Draw the grouped response summary.
   - Put elicitor on the x-axis, ordered ddH₂O then Flagellin22_Distinguish Col-0 and spe2 by a consistent named fill palette, and draw the mean of biological responses using `geom_col()`.
   - Add mean plus/minus biological SE error bars and all three biological-repeat points per condition. Keep point shape or another visible identifier consistent for R1, R2, and R3 across conditions.
   - Use identical dodge positions for bars, error bars, repeat points, and comparison endpoints. Keep the y-range large enough to include points as well as means, uncertainty, and statistical annotations.
   - For the default metric, label the y-axis `Summed luminescence (10^3 RLU; 0-60 min)`. Update labels if the metric, scale, processing, or window changes; do not call summed RLU an AUC.
### 3_ Add the ANOVA and post-hoc labels from saved results.
   - Put the model description and genotype, elicitor, and genotype-by-elicitor F tests in the caption or a legible annotation panel. Display the fitted degrees of freedom and p-values, not assumed constants.
   - Use `ggpubr::stat_pvalue_manual()` for the two default genotype-within-elicitor brackets, supplying the existing Tukey-adjusted values and explicit bar endpoints. Show nonsignificant adjusted p-values as well; do not annotate only comparisons selected for significance.
   - State that the brackets are Tukey comparisons adjusted over all six combination pairs. The full pairwise table remains a separate CSV even though only two comparisons are drawn.
   - Do not use `stat_compare_means()` or another plotting layer to rerun an unblocked test. ANOVA labels and pairwise brackets are different results and must be named accordingly.
### 4_ Style and export the publication figure.
   - Apply `ggpubr::theme_pubr()`, readable text at final size, an unobstructed legend, and enough vertical spacing for brackets and the model caption. Use a vector PDF, defaulting to 180 by 140 mm unless the user specifies a journal size.
   - Use `ggplot2::ggsave()` with an explicit plot object to save `4_ros_biological_summary.pdf`. State biological n, mean plus/minus SE, replicate aggregation, metric/window, model, and adjustment in the figure caption.
   - Save `4_plot_data.csv` with one row per biological repeat and condition, including its plotted `response_e3`, corresponding group `n_bio`, `mean_e3`, `sd_e3`, `se_e3`, factor identities, and metric/window. Repeated group summaries in this export are plotting metadata and must not become additional observations for analysis.
   - Respect the CSV/PDF-only result requirement. Use temporary preview images or temporary R code for inspection rather than saving PNGs, RDS objects, scripts, or text captions in the result folder. Preserve previous results.
### 5_ Verify the figure and report its limits.
   - Check that plotted point/bar/error coordinates match their source tables and that the two bracket endpoints and adjusted p-values match the intended condition comparisons.
   - Verify the displayed ANOVA F statistics, degrees of freedom, and p-values against the fitted results. Never transfer labels by row order alone.
   - Open the PDF or a temporary preview and inspect point visibility, text size, label overlap, legend placement, clipping, and annotation spacing. Confirm that the PDF and plot-data CSV can be read.
   - Distinguish successful exports and checks from warnings, failed execution, or runtime shutdown errors. Do not call a figure journal-compliant unless the actual journal requirements were supplied and checked.

## Final response

Link the PDF and plot-data CSV. State metric/window, biological sample counts, uncertainty, model, displayed comparison family, and data/visual checks. Report missing or withheld annotations and material execution limitations.

R reference: [ggpubr statistical annotations](https://rpkgs.datanovia.com/ggpubr/reference/stat_pvalue_manual.html).
