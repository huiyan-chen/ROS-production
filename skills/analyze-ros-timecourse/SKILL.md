---
name: analyze-ros-timecourse
description: Coordinate importing 96-well ROS luminescence measurements, calculating plot summaries, and drawing publication figures with ggplot2 and ggpubr. Use for a complete reactive oxygen species time-course workflow or to select the appropriate stage.
metadata:
  short-description: Analyze ROS Time Course
---

# Analyze ROS Time Course

Use this skill when the user wants the following reusable outcome:

> Convert plate-reader files into treatment-labelled RLU data, calculate the summaries needed for a figure, and draw reproducible publication figures with time on the x-axis and RLU on the y-axis.

## Skill pack summary

This pack contains three instruction-only skills. Each can be used independently when its inputs are available. They guide an AI in preparing and running R code; they do not bundle executable programs or install dependencies.

| Step | Skill | Input | Output |
| --- | --- | --- | --- |
| 1_ Read and reshape | [Import ROS Plate Data](1_import-ros-plate-data.md) | CSV, TSV/TXT, or Excel measurements and a treatment map | `ros_data`: every well's RLU at every measurement time |
| 2_ Calculate plot summaries, if needed | [Summarize ROS Time Course](2_summarize-ros-timecourse.md) | `ros_data` and replicate definitions | `ros_summary`: mean, n, SD, SE, and requested alternatives |
| 3_ Draw the figure | [Plot ROS Time Course](3_plot-ros-timecourse.md) | Validated summaries or individual-sample data | Coloured treatment curves, PNG/PDF figures, plotting code, and caption |

The shared measurement data frame has one row per plate, well, and measurement time:

| Field | Meaning |
| --- | --- |
| `source_file` | Original measurement file |
| `plate_id` | Identifier distinguishing plates or acquisition runs |
| `well` | Standardized 96-well position, A1-H12 |
| `condition` | Full label distinguishing each plotted group, including genotype and treatment when relevant |
| `cycle` | Ordered acquisition cycle |
| `time_min` | Numeric elapsed time in minutes |
| `RLU` | Numeric luminescence measurement; missing observations remain missing |

Preserve original well identifiers, genotype, treatment, experimental blocks, and biological/technical replicate IDs when supplied. Default to raw RLU. If correction is requested, retain raw values separately and carry the processing definition through the summary and figure.

The shared summary data frame contains `condition`, `time_min`, `n`, `mean_RLU`, `sd_RLU`, `se_RLU`, and `replicate_unit`, plus any grouping blocks or requested uncertainty columns. Record units and processing in the saved settings for both data frames.

## Workflow

### 1_ Establish the requested stage and inspect available files and metadata. Read the corresponding linked skill; for a complete analysis, follow stages 1-3 in order.
### 2_ Use the import skill to produce or validate `ros_data`. Obtain unresolved time conversion and treatment mapping before producing results that depend on them. Do not transfer another experiment's plate map or sampling interval automatically.
### 3_ Use the summary skill when treatment means or uncertainty are needed. Skip recalculation for validated compatible summaries, and skip this stage for individual-sample curves that need no averaging. Do not treat unknown well identities as biological replicates.
### 4_ Use the plot skill for figure generation. Use `ggplot2` and `ggpubr` as requested; an earlier base-R figure is not evidence that this plotting stage has been executed. Keep treatment labels, replicate units, processing, and time units consistent across all stages.
### 5_ Save each executed stage's R code, settings, and outputs in a new analysis folder. Check R and required packages before execution. If a dependency is unavailable, provide prepared code and explain the limitation without claiming execution or substituting a plotting system silently.
### 6_ Verify sample/cycle retention, summary calculations, and saved figure appearance. The existing gp2 CSV run verified 48 wells, 61 cycles, 2,928 measurements, and well-level statistics; it did not validate Excel import or the new ggplot2/ggpubr workflow. Verify those paths when they are actually used.

## Final response

Link the generated data, summaries, figures, code, and settings. State which stages completed, the time range, processing, replicate unit and counts, and uncertainty measure. Separate verified outputs from prepared or proposed work, and identify unresolved metadata or dependencies. Keep the summary concise.
