# ROS-production

Analyze reactive oxygen species (ROS) burst assays measured as luminescence with a microplate reader, including the Tecan Infinite 200 PRO.

This repository contains raw gp2 measurements, R analysis examples, generated figures, and two AI skill packs:

| Goal | Skill pack | Figure |
| --- | --- | --- |
| Inspect how each treatment responds over time | [Analyze ROS Time Course](skills/analyze-ros-timecourse/SKILL.md) | Time on the x-axis, RLU on the y-axis, coloured condition curves with uncertainty |
| Compare total responses across independent experiments | [Analyze ROS Biological Repeats](skills/analyze-ros-biological-repeats/SKILL.md) | Grouped biological means, SE, individual repeat points, ANOVA results and Tukey comparisons |

The skills are Markdown instructions for an AI coding assistant. They guide the assistant in inspecting data, preparing R code, running an analysis, and verifying its outputs. They are not an installed R package. The existing R scripts are examples tailored to the gp2 datasets.

## Repository layout

```text
ROS-production/
├── skills/
│   ├── analyze-ros-timecourse/             # Three-step time-course workflow
│   └── analyze-ros-biological-repeats/     # Four-step biological-summary workflow
├── gp2/
│   ├── gp2/                              # First biological repeat and time-course example
│   │   ├── gp2.csv
│   │   └── output/                       # Import, summary and plotting scripts/results
│   ├── gp2 f1/                           # Second biological repeat
│   ├── gp2 f2/                           # Third biological repeat
│   └── biological summary/               # Four R scripts and numbered CSV/PDF results
└── original R script/
    ├── plot_ros_timecourse.R              # Original time-course analysis
    └── plot_ros_total_response.R          # Original total-response analysis
```

The original scripts provide historical context. Use the skill packs and the maintained gp2 examples for the staged workflows described below.

## Data and experimental metadata

The example CSVs contain one well per row and numbered measurement cycles in columns. A shortened example is:

```csv
Cycle Nr.,1,2,3
A1,225,126,106
A2,247,92,80
```

Before analyzing a new experiment, supply its well-to-condition mapping, sampling interval or timestamps, first measurement time, and biological/technical replicate identities. Do not infer those details from plate position alone.

For the three gp2 datasets used here, measurements are two minutes apart, with cycle 1 at zero minutes:

```r
time_min <- (cycle - 1) * 2
```

| Biological repeat | Canonical input file | Wells | Cycles | Recorded time |
| --- | --- | ---: | ---: | --- |
| R1 | [gp2.csv](gp2/gp2/gp2.csv) | 48 | 61 | 0–120 min |
| R2 | [gp2 f1.csv](gp2/gp2%20f1/gp2%20f1.csv) | 48 | 31 | 0–60 min |
| R3 | [gp2 f2.csv](gp2/gp2%20f2/gp2%20f2.csv) | 48 | 31 | 0–60 min |

These repeat labels describe the current project analysis. Specify them explicitly when using the biological-repeat skill; its general example configuration may use a different ordering.

The condition mapping for these three files is:

| Well row | Genotype | Elicitor | Condition |
| --- | --- | --- | --- |
| A | Col-0 | ddH₂O | Col-0 + ddH₂O |
| B | Col-0 | Flagellin22 | Col-0 + Flagellin22 |
| C | spe2 | ddH₂O | spe2 + ddH₂O |
| D | spe2 | Flagellin22 | spe2 + Flagellin22 |

Each condition has 12 wells in each experiment. In the biological-summary workflow, these wells are treated as within-experiment subsamples and averaged before comparing the three biological repeats. Confirm that structure for any new experiment.

Use each canonical acquisition once. Alternate copies of a CSV do not constitute additional biological repeats. Some duplicate exports, legacy experiment scripts, local package libraries, and test folders are excluded from Git tracking and may not be present in a fresh clone.

## Before generating plots

- Open the repository in an AI coding assistant with access to the project files and an R runtime.
- Ask the assistant to read the relevant `SKILL.md` and its linked step documents. Referencing the file path works without claiming that the pack is already installed as a personal skill.
- Provide the input files, experimental metadata, desired output folder, and output formats.
- Use a new output folder for a new run. Review any overwrite request before replacing existing results.

R must be available to execute the generated code. Plotting uses `ggplot2` and `ggpubr`; biological post-hoc comparisons also use `emmeans`. Excel import may require `readxl`. Install the packages in an R console if they are missing:

```r
install.packages(
  c("ggplot2", "ggpubr", "emmeans"),
  repos = "https://cloud.r-project.org"
)

# Optional: for Excel input
install.packages("readxl", repos = "https://cloud.r-project.org")
```

Package caches are not a substitute for dependency setup on a fresh clone. The command-line examples below assume `Rscript` is on your PATH; otherwise use its full executable path.

## Workflow A: generate time-course curves

Start with [the time-course pack](skills/analyze-ros-timecourse/SKILL.md). Its three steps can run together or independently when their inputs are available.

| Step | Instructions | Main output |
| --- | --- | --- |
| 1_ Import and annotate | [Import ROS Plate Data](skills/analyze-ros-timecourse/1_import-ros-plate-data.md) | `ros_data.csv`: one row per well and time, with condition and raw RLU |
| 2_ Calculate plot summaries | [Summarize ROS Time Course](skills/analyze-ros-timecourse/2_summarize-ros-timecourse.md) | `ros_summary.csv`: condition/time means, n, SD, SE and replicate unit |
| 3_ Draw curves | [Plot ROS Time Course](skills/analyze-ros-timecourse/3_plot-ros-timecourse.md) | A figure with time, RLU, condition colours, and labelled uncertainty |

The import instructions cover CSV, TSV/TXT and Excel layouts. The existing executable gp2 examples use CSV input.

### Run the complete pack with an AI assistant

Example request:

```text
Read skills/analyze-ros-timecourse/SKILL.md and follow its three step skills.

Input: gp2/gp2/gp2.csv.
Measurements are every 2 minutes, with cycle 1 at 0 minutes.
Map A to Col-0 + ddH₂O, B to Col-0 + Flagellin22,
C to spe2 + ddH₂O, and D to spe2 + Flagellin22.

Retain all 61 cycles and all wells. Use raw RLU without background correction.
Biological replicate identities within this file are not supplied, so label
the summaries as descriptive well-level means ± SE.

Draw the curves using ggplot2 and ggpubr. Typeset the 2 in ddH₂O as a subscript.
Save only CSV and PDF results in results/timecourse-gp2.
Verify that no measurements were silently omitted and inspect the figure.
```

For `gp2 f1` or `gp2 f2`, change the input path and output folder. Their 31 cycles cover 0–60 minutes. Retain their actual time range rather than forcing a 120-minute axis or copying another experiment's settings.

### Run one step at a time

Use requests such as:

```text
Follow skills/analyze-ros-timecourse/1_import-ros-plate-data.md.
Import gp2/gp2/gp2.csv using the gp2 metadata above.
Save the imported data and applied sample map in results/timecourse-gp2.
```

```text
Follow skills/analyze-ros-timecourse/2_summarize-ros-timecourse.md.
Use results/timecourse-gp2/ros_data.csv and calculate descriptive well-level
means, nonmissing counts, sample SD and SE for each condition and time.
Save the summary CSV in the same folder.
```

```text
Follow skills/analyze-ros-timecourse/3_plot-ros-timecourse.md.
Use results/timecourse-gp2/ros_summary.csv and its recorded replicate definition.
Plot mean ± SE with time on x, RLU on y, and a different colour for each condition.
Use ggplot2 and ggpubr; save the figure PDF in the same folder.
```

The shared measurement fields are `source_file`, `plate_id`, `well`, `condition`, `cycle`, `time_min`, and `RLU`. The summary adds `n`, `mean_RLU`, `sd_RLU`, `se_RLU`, and `replicate_unit`. Some earlier example exports use `n_wells` for the count; the assistant should explicitly map equivalent fields before plotting.

Time-course error bars describe the replicate unit used in that particular analysis. Twelve wells in one file must not automatically be described as 12 independent biological experiments.

### Run the existing time-course R scripts directly

From the repository root, use explicit paths and a new result directory:

```powershell
Rscript "gp2/gp2/output/import_gp2.R" "gp2/gp2/gp2.csv" "results/timecourse-gp2"
Rscript "gp2/gp2/output/summarize_gp2.R" "results/timecourse-gp2/ros_data.csv" "results/timecourse-gp2"
Rscript "gp2/gp2/output/plot_gp2.R" "results/timecourse-gp2/ros_summary.csv" "results/timecourse-gp2"
```

These example scripts also export reproducibility artifacts such as RDS files, PNG previews, settings and validation notes. They do not expose a CSV/PDF-only switch. If you want only CSV and PDF results, specify that constraint when asking the assistant to perform the skills.

The scripts contain gp2-specific settings; use the skills to adapt the analysis to a different experimental design. Historical provenance fields may refer to legacy line-plot scripts that are now ignored by Git; the maintained examples contain their own explicit condition mapping and timing.

Example result: [gp2 time-course PDF](gp2/gp2/output/ros_timecourse.pdf).

## Workflow B: summarize three biological repeats

Start with [the biological-repeat pack](skills/analyze-ros-biological-repeats/SKILL.md). It separates extraction, response quantification, inference, and plotting.

| Step | Instructions | Outputs |
| --- | --- | --- |
| 1_ Extract measurements | [Extract ROS Biological Repeats](skills/analyze-ros-biological-repeats/1_extract-ros-biological-repeats.md) | `1_ros_repeat_data.csv`, `1_repeat_map.csv` |
| 2_ Quantify and summarize | [Summarize ROS Biological Repeats](skills/analyze-ros-biological-repeats/2_summarize-ros-biological-repeats.md) | `2_well_totals.csv`, `2_biological_responses.csv`, `2_biological_summary.csv` |
| 3_ Test conditions | [Compare ROS Biological Repeats](skills/analyze-ros-biological-repeats/3_compare-ros-biological-repeats.md) | `3_anova_results.csv`, `3_posthoc_results.csv`, `3_plot_annotations.csv` |
| 4_ Draw the summary figure | [Plot ROS Biological Summary](skills/analyze-ros-biological-repeats/4_plot-ros-biological-summary.md) | `4_ros_biological_summary.pdf`, `4_plot_data.csv` |

### What is calculated

The default gp2 response is the sum of 31 raw RLU measurements over **0–60 minutes**, including both endpoints. The full imported table retains the additional R1 measurements up to 120 minutes, but those later values are outside the comparison window.

- Sum the selected measurements for each well.
- Average the well totals within each biological repeat and condition.
- Calculate condition means, sample SD and SE from the three repeat-level responses.

The final biological sample size is **n = 3 per condition**, not 36. The figure displays totals divided by 1,000, with the axis labelled as summed luminescence in **10³ RLU**. This discrete sum is different from trapezoidal AUC, which has RLU multiplied by time units.

For the complete current datasets, the expected counts are:

| Stage | Expected size |
| --- | ---: |
| All imported observations | 5,904 |
| Observations in the common 0–60-minute window | 4,464 |
| Well totals | 144 |
| Biological-repeat responses | 12 |
| Condition summaries | 4 |

### ANOVA and post-hoc comparisons

The planned balanced model is:

```r
fit <- stats::aov(
  response_e3 ~ bio_repeat + genotype * elicitor,
  data = biological_responses
)

means <- emmeans::emmeans(fit, ~ genotype * elicitor)
posthoc <- pairs(means, adjust = "tukey")
```

Biological repeat is a categorical blocking factor. The ANOVA tests genotype, elicitor, and their interaction using the 12 repeat-level responses. The post-hoc analysis compares the four genotype–elicitor combinations as one Tukey-adjusted family of six pairs.

The figure shows biological means ± SE and individual repeat points. Its caption reports the ANOVA results; its two default brackets compare Col-0 with spe2 within each elicitor, using adjusted p-values from the full six-comparison family. The complete pairwise results remain in `3_posthoc_results.csv`.

Check the design, residuals and influential observations before interpreting those labels. Three biological repeats provide limited information for assessing assumptions. A nonsignificant comparison does not establish that the conditions are equivalent. The current example results carry a diagnostic caution about an influential observation and possible variance heterogeneity.

### Run the complete biological-repeat pack with an AI assistant

```text
Read skills/analyze-ros-biological-repeats/SKILL.md and follow all four step skills.

Use these biological-repeat labels for this analysis:
R1 = gp2/gp2/gp2.csv
R2 = gp2/gp2 f1/gp2 f1.csv
R3 = gp2/gp2 f2/gp2 f2.csv
These labels override any differently ordered example in the skill text.

Treat wells within each experiment and condition as subsamples. Average their
0–60-minute summed raw RLU responses to obtain one value per biological repeat
and condition. Do not count duplicate exports or pool wells as biological repeats.

Calculate biological means ± SE. Fit the blocked genotype-by-elicitor ANOVA,
inspect diagnostics, and use one Tukey-adjusted family of six comparisons.
If the design or diagnostics do not support the planned model, flag that before
adding inferential labels; do not silently transform data or remove points.

Draw grouped bars with ggplot2 and ggpubr, overlay all biological-repeat points,
and add verified ANOVA labels and the two genotype-within-elicitor Tukey brackets.
Typeset ddH₂O and the 10³ response scale correctly.

Save only the numbered CSV and PDF results in results/biological-summary.
Preserve existing results and verify the data, statistics and final figure.
```

To perform only one stage, reference its step document from the table above and provide the preceding stage's result folder. For example, step 3 needs `2_biological_responses.csv`, `2_biological_summary.csv`, and the established repeat design; step 4 reads the saved statistical tables rather than running a different test inside the plot.

### Run the four biological-summary R scripts directly

The scripts are in [gp2/biological summary](gp2/biological%20summary). From the repository root:

```powershell
Rscript "gp2/biological summary/1_extract_ros_repeats.R" "results/biological-summary"
Rscript "gp2/biological summary/2_summarize_ros_repeats.R" "results/biological-summary"
Rscript "gp2/biological summary/3_compare_ros_repeats.R" "results/biological-summary"
Rscript "gp2/biological summary/4_plot_ros_biological_summary.R" "results/biological-summary"
```

Step 1 accepts an output directory. Steps 2–4 accept an input directory and an optional separate output directory. Their default directory is the script folder, which already contains example results. Existing stage outputs are protected; use a new directory, or add `--overwrite` only when you intend to replace that stage's results.

These four scripts implement the current gp2 design and expected data counts. They are not a general command-line interface for arbitrary assays; adapt them through the skills when inputs, sampling, well maps, or replicate structures change.

Example result: [annotated biological-summary PDF](gp2/biological%20summary/4_ros_biological_summary.pdf).

## Output checks and troubleshooting

- **Missing packages:** Install the required packages in the R library used by `Rscript`. Do not assume another user's local package cache is available.
- **Missing input or metadata:** Check paths, sheet/table selection, sample mapping, time units and repeat identities before calculating results.
- **Unexpected counts or missing values:** Reconcile imported and selected observations. Do not silently truncate cycles, interpolate gaps or calculate an incomplete total as a complete response.
- **Incorrect symbols:** Keep data and source files in UTF-8. The maintained plotting examples use mathematical labels for ddH₂O and 10³, with Cairo PDF rendering where needed.
- **Existing outputs:** Use a distinct result folder. The time-course examples refuse existing outputs; the biological scripts support explicit `--overwrite`.
- **R shutdown issue:** In the development Windows environment, loading plotting/statistical packages has sometimes led to a native shutdown error after exports completed. Check completion messages and validate the saved files. A nonzero exit is not a clean pipeline run; investigate the runtime before relying on unattended execution, and do not dismiss other errors as this known issue.

For a completed analysis, check numerical summaries against their source data, confirm the replicate unit and comparison window, verify figure annotations against the saved model results, and inspect the exported figure for clipping and unreadable labels.

## License

This project uses the [MIT License](LICENSE), copyright © 2020 Huiyan Chen. Retain the copyright and permission notice when distributing copies or substantial portions of the software.
