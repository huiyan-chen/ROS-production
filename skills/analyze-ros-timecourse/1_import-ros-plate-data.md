---
name: import-ros-plate-data
description: Read CSV, TSV/TXT, or Excel 96-well ROS plate-reader exports and reshape all RLU measurements into a treatment-labelled long-format data frame. Use for data import and sample annotation before statistics or plotting.
metadata:
  short-description: Import ROS Plate Data
---

# Import ROS Plate Data

Use this skill when the user wants the following reusable outcome:

> Read plate-reader measurements from different file types and create a traceable data frame containing each treatment and every well's RLU at every recorded time.

## Workflow

### 1_ Inspect the actual file structure before selecting a reader.
   - Support CSV, tab-delimited TSV/TXT, and Excel `.xls`/`.xlsx`. Inspect separators, decimal marks, encoding, header rows, metadata sections, Excel sheet names, and table boundaries. TXT files may use delimiters other than tabs.
   - Use a suitable R reader, such as base-R delimited readers or `readxl` for Excel. Check dependencies first. Ask which sheet or table to use when several candidates are plausible; do not silently combine them.
   - Recognize well-by-cycle tables, already-long tables, and repeated 8-row by 12-column plate blocks. Require a cycle or timestamp for each repeated block and establish orientation from row/column labels, not memory order.
### 2_ Establish plate identity and the experimental map.
   - Recognize wells A1-H12, normalize equivalent identifiers such as A01 to A1, and retain the original identifier. Accept partially used plates; do not create measurements for unused wells.
   - Obtain a mapping keyed by plate and well from supplied instructions, a sample sheet, or documented experiment code. Do not infer treatment merely from a well's row letter.
   - Create `condition` as the full plotted group, such as `Col-0 + Water`, so different genotypes receiving the same treatment are not pooled. Preserve genotype, treatment, experimental blocks, and biological/technical replicate IDs when available.
   - Flag unmapped wells and ambiguous or many-to-many mappings. Resolve these before exporting treatment-labelled data; continue a clearly marked import diagnostic if metadata are pending.
### 3_ Establish acquisition times.
   - Prefer recorded elapsed times; convert known units to minutes while retaining original timing information. For timestamps, establish the acquisition origin before calculating elapsed time.
   - Otherwise obtain the interval, cycle numbering, and first measurement time. For consecutive cycles starting at one, use `time_min = first_time_min + (cycle - 1) * interval_min`.
   - Do not assume two-minute sampling or silently invent irregular times. If acquisition cycles are absent from an otherwise ordered export, derive an ordered cycle index and record that choice.
### 4_ Reshape into `ros_data` with one row per plate, well, and measurement time.
   - Include `source_file`, `plate_id`, `well`, `condition`, `cycle`, `time_min`, and `RLU`; preserve available annotations and original well IDs.
   - Detect all measurement cycles and sort them numerically. Retain all observed wells and cycles, including explicit missing measurements; never hardcode a range such as columns 2-32.
   - Retain raw RLU without averaging, subtraction, normalization, smoothing, or interpolation. Preserve missing values and distinguish missing cells from zero; flag nonnumeric values or saturation markers for resolution.
### 5_ Validate the transformation and save reproducible outputs.
   - Check well ranges, unique plate/well/time keys, numeric times, cycle ordering, mapping coverage, and input/output measurement counts. Resolve duplicate records explicitly rather than silently averaging them.
   - For a rectangular acquisition, reconcile rows against observed wells multiplied by cycles. Check representative first/last wells and time points against the original export, including wells A10-A12 and corners of plate blocks.
   - Export `ros_data.csv` without added row-number columns, the applied sample map, executable import code, and settings recording source files, sheets/table ranges, timing, parsing, and unresolved values. Preserve inputs and earlier outputs.
   - Use explicit paths and column references; avoid `attach()`, `detach()`, and machine-specific `setwd()` calls. Hand the validated data frame to the statistics or plotting stage.

## Final response

Link the imported data, sample map, code, and settings. Report source files and selected tables, plate/well/cycle counts, time range and conversion, missing or invalid measurements, and mapping completeness. State what was actually read and verified; identify metadata still needed before analysis.
