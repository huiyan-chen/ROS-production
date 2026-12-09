---
name: extract-ros-biological-repeats
description: Import and annotate ROS measurements from separate biological-repeat experiments and identify a common comparison window. Use before calculating repeat-level total responses; prevent duplicate input copies from inflating biological sample size.
metadata:
  short-description: Extract ROS Biological Repeats
---

# Extract ROS Biological Repeats

Use this skill when the user wants the following reusable outcome:

> Combine biological-repeat plate measurements into a traceable table while retaining repeat identity, experimental conditions, original RLU, and a common analysis window.

## Workflow

### 1_ Identify canonical measurement files and their experimental meaning.
   - For gp2, start with R1 = `gp2 f1`, R2 = `gp2 f2`, and R3 = `gp2`. Inspect each source and its documented plate map; do not include `gp2 d2` automatically.
   - Use one copy of each acquisition. Inspect paths, hashes, and metadata for alternate files labelled SPE2 R1/R2/R3_Identical copies must not become additional biological repeats; resolve an apparent duplicate assigned to a different experiment explicitly.
   - Establish whether wells are within-repeat subsamples or separate biological units, and whether experiments independently repeat all four conditions. Preserve the user's stated design and record unresolved structure for the later statistical stage.
### 2_ Read and validate the measurements.
   - Support CSV, TSV/TXT, Excel, or validated long-format exports using an appropriate R reader. Inspect table boundaries, sheets, delimiters, headers, and units rather than assuming one export layout.
   - Preserve all measured wells and cycles. Normalize well identifiers such as A01 to A1 while retaining the originals; validate A1-H12 positions and unique acquisition/well/time keys. Never truncate a file using a hardcoded column range.
   - Distinguish missing measurements, zero, nonnumeric values, and saturation markers. Resolve invalid values and duplicate observations before claiming a valid measurement table.
### 3_ Annotate conditions and times.
   - Assign `bio_repeat`, `plate_id`, `well`, `genotype`, `elicitor`, and a full `condition` label from the supplied design and experiment-specific well map. Require complete, unambiguous mapping.
   - Prefer recorded times. Otherwise obtain the sampling interval and first-cycle time from documented metadata. For the current gp2 files, their scripts document `time_min = cycle * 2 - 2`; do not generalize that interval to other experiments.
   - Retain acquisition identity when a biological repeat spans multiple plates. Do not collapse plate identities or reuse well numbers across acquisitions as if they identified the same sample.
### 4_ Define the comparison window without discarding the original measurements.
   - Default for these gp2 repeats is 0-60 minutes inclusive, with the common grid 0, 2, ..., 60_Set `in_analysis_window` on each observation.
   - Retain R3's later measurements in the combined table, marked outside the window. Never compare a 120-minute total with a 60-minute total.
   - If acquisition intervals or window endpoints differ, flag the mismatch. Discrete sums require a common sampling grid; do not interpolate or substitute AUC silently.
### 5_ Export and verify the extraction.
   - Save `1_ros_repeat_data.csv` with `source_file`, `bio_repeat`, `plate_id`, `well`, `original_well`, `genotype`, `elicitor`, `condition`, `cycle`, `time_min`, `RLU`, and `in_analysis_window`, plus supplied biological metadata.
   - Save `1_repeat_map.csv` with canonical source paths/hashes, repeat/plate identifiers, metadata sources, timing, analysis-window bounds, and `replicate_structure_status`. This status must distinguish confirmed design from an unverified assumption.
   - Check every transformed RLU against its source cell and reconcile repeat, well, cycle, and mapping counts. For the current complete inputs, expect 5,904 imported observations and 4,464 observations within the shared window.
   - Preserve inputs and earlier results. Save only the requested CSV outputs at this stage; retain no persistent code or diagnostic images in a CSV/PDF-only result folder.

## Final response

Link the measurement and repeat-map CSVs. Report canonical repeat files, duplicate copies avoided, treatment mapping, time conversion, full and selected measurement counts, missing or invalid values, and replicate-structure status. Identify any experimental metadata needed before inferential analysis.
