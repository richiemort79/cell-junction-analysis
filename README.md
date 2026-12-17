# Cell Junction Analysis

Python pipelines for analysing **epithelial cell movement, cell–cell junction deformation and neighbourhood behaviour** around macrophages, using segmented and tracked time-lapse data exported from **Tissue Analyser** (Fiji/ImageJ).

The analysis finds epithelial cells that make short **bursts** of fast posterior movement. It then measures:

- how those cells move compared with the rest of the tissue (F1–F3)
- how the junctions around a bursting cell lengthen, shorten and rotate (F4, F4a, F5)
- how the burst relates to the movement of neighbours up to six cells away (F6, F7)

Detailed scientific definitions, conventions and units are in [`METHODS_AND_DEFINITIONS.md`](METHODS_AND_DEFINITIONS.md).

---

## Repository layout

```
cell-junction-analysis/
├── CM11_Code/                         # Cell movement + neighbour analysis
│   ├── analysis_config.yaml           # Parameters for CM11
│   ├── original_axis.csv              # Fixed posterior axis per movie (M1–M3)
│   └── src/
│       ├── cell_canonical_geometry.py    # Shared geometry/contact helpers (CM11)
│       ├── generate_cell_kinematics.py   # Step 1: F1–F3, burst roster, movement axes
│       └── generate_neighbour_analysis.py# Step 2: F6/F7 neighbour shells
├── CM12_Code/                         # Junction deformation analysis
│   ├── analysis_config.yaml           # Parameters for CM12
│   └── src/
│       ├── junction_canonical_geometry.py# Junction geometry/eligibility helpers (CM12)
│       └── generate_junction_analysis.py # Step 3: F4 / F4a / F5
├── METHODS_AND_DEFINITIONS.md
├── requirements.txt
├── LICENSE
└── README.md
```

**CM11** produces the cell kinematics, the list of burst events and the movement axis for each movie. **CM12** treats those outputs as fixed ("frozen") inputs, so both analyses use exactly the same bursts and axes.

---

## Requirements

- Python ≥ 3.10 (the code uses `X | None` type hints and `str.removesuffix`)
- Packages pinned in `requirements.txt`:

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

| Package  | Version |
|----------|---------|
| numpy    | 2.3.5   |
| pandas   | 2.2.3   |
| PyYAML   | 6.0.3   |
| openpyxl | 3.1.5   |

The Excel annotation file is read with a small built-in XML reader (`read_simple_xlsx_first_sheet`). `openpyxl` is listed in `requirements.txt` but is not currently imported by any script.

---

## Input data

Raw data is **not** included in this repository (`inputs/` and `results/` are git-ignored). Put the following in an `inputs/` folder:

| File | Description |
|------|-------------|
| `M1_cells.csv`, `M2_cells.csv`, … | Tissue Analyser cell table for each movie (comma- or tab-delimited) |
| `M1_junctions.csv`, `M2_junctions.csv`, … | Tissue Analyser bond/junction table for each movie |
| `macrophage_annotations.xlsx` | Frame-by-frame macrophage annotations (first sheet is read) |

Each movie ID (`M<n>`) needs both a `_cells.csv` file and a matching `_junctions.csv` file.

### Required Tissue Analyser columns

**Cells:** `frame_nb`, `local_id_cells`, `local_id_cells_2`, `track_id_cells`, `center_x_cells`, `center_y_cells`, `area_cells`, `perimeter_length`, `is_border_cell`, `orientation_cells`, `s0/s1/s2_stretch_cells`

**Junctions:** `frame_nb`, `local_id_bonds`, `local_id_bonds_2`, `track_id_bonds`, `bond_size_in_px`, `bond_length_in_px`, `bond_orientation`, `vx_1_x`, `vx_1_y`, `vx_2_x`, `vx_2_y`, `cell_id_around_bond1`, `cell_id_around_bond2`

### Macrophage annotation sheet

Column names are matched case-insensitively:

| Column | Meaning |
|--------|---------|
| `Movie` | Movie ID, e.g. `M1` |
| `Surface` | `Apical` or `Basal`. The scripts use the `Apical` rows (see below) |
| `Frame` | Frame number (matches `frame_nb`) |
| `Local cell ID` | Matches `local_id_cells_2` in the cell table |
| `Macrophage` | `TRUE`/`FALSE` or `1`/`0` (any other value, including `yes` or `1.0`, is read as **false**) |

An annotation applies **only to its own frame**. It is never carried forward or back along a track.

### Movement axis

`CM11_Code/original_axis.csv` gives a fixed posterior direction (unit vector in image coordinates) for each movie:

```csv
Movie,Posterior_X,Posterior_Y
M1,0.0682527341365,0.997668063177
```

`generate_cell_kinematics.py` reads it from the **parent folder of `--inputs`**. With the default layout below, that is `CM11_Code/inputs/../original_axis.csv`.

---

## Running the pipeline

The scripts must be run **in this order**. Run each step from inside its `CM1x_Code` folder so that `analysis_config.yaml` is found.

### Step 1: Cell kinematics and burst detection (CM11)

```bash
cd CM11_Code
python src/generate_cell_kinematics.py \
    --config analysis_config.yaml \
    --inputs inputs \
    --results results
```

The output folder name encodes the settings used, e.g.
`results/BurstTop20p0_valid_intervals_Area1p75/`.

### Step 2: Neighbour shells (CM11, F6/F7)

```bash
python src/generate_neighbour_analysis.py \
    --inputs inputs \
    --cell-results results/BurstTop20p0_valid_intervals_Area1p75 \
    --config analysis_config.yaml \
    --results results/neighbours
```

### Step 3: Junction deformation (CM12, F4/F4a/F5)

```bash
cd ../CM12_Code
python src/generate_junction_analysis.py \
    --inputs ../CM11_Code/inputs \
    --cell-results ../CM11_Code/results/BurstTop20p0_valid_intervals_Area1p75 \
    --config analysis_config.yaml \
    --results results
```

`--movement-axes` defaults to `<cell-results>/MovementAxis.csv` and normally does not need to be set.

Each step writes a JSON manifest that records SHA-256 hashes of every input file and the configuration used, so each run can be traced back to its inputs.

---

## Configuration (`analysis_config.yaml`)

| Key | Default | Meaning |
|-----|---------|---------|
| `analysis.burst_top_percent` | `20` | A cell-frame is a burst if its posterior velocity is in the top *X*% of eligible focal intervals in that frame |
| `analysis.trajectory_before` / `trajectory_after` | `3` / `3` | Frames before/after burst onset in the junction time window (7 frames in total) |
| `calibration.pixels_per_micron` | `4.8177` | Spatial calibration |
| `calibration.minutes_per_frame` | `5.0` | Temporal calibration |
| `movie_metadata` | `{}` | Per-movie overrides, e.g. `M2: {pixels_per_micron: 4.9}` |
| `neighbours.max_shell` | `6` | Deepest neighbour shell explored by the BFS |
| `visualisation.speed_bin_percent` | `5` | Bin width for speed-percentile bins (F2) |
| `track_quality.focal_track_filter` | `valid_intervals` | Which tracks may be burst cells: `valid_intervals`, `minimum_frames` or `complete_or_border_explained` |
| `track_quality.minimum_focal_track_frames` | `8` | Used only with `minimum_frames` |
| `track_quality.preserve_network_connectivity` | `true` | Must be `true`. Track filters never remove cells from the neighbour network |
| `movement_qc.exclude_extreme_area_change` | `true` | Exclude E-E intervals with implausible area jumps (likely segmentation errors) |
| `movement_qc.max_area_fold_change` | `1.75` | Fold-change threshold. The triggering interval **and** the intervals on either side are excluded |

The track-quality and area-QC filters apply **only** to burst selection and burst-centred analyses. They do not change general movement (F1–F3) or network connectivity.

---

## Outputs

### Step 1: `CM11_Code/results/BurstTop…/`

| File | Contents |
|------|----------|
| `Cell_Kinematics_Enriched.csv` | Master cell × frame table: positions, velocities, contact class, eligibility flags, percentiles, burst IDs |
| `BurstEvents_Independent.csv` | One row per burst episode (`M1_B000001`, …): onset, end, duration, peak velocity |
| `MovementAxis.csv` | Posterior/lateral unit vectors per movie. **This is the axis handed to CM12** |
| `F1_cell_intervals.csv`, `F1_summary.csv` | Speed and posterior displacement by contact class (M-E vs E-E) |
| `F2_cell_intervals.csv`, `F2_speed_bins.csv` | Alignment of movement with the posterior axis, binned by speed percentile |
| `F3_cumulative.csv` | Share of total positive posterior displacement contributed by the top *X*% of intervals (X = 0–100) |
| `Burst_Eligible_Intervals.csv` | All eligible E-E intervals with percentiles and burst flags |
| `Internal_QC.csv`, `Geometry_Identity_QC.csv`, `Track_Quality_Sensitivity_Counts.csv`, `Unmatched_Macrophage_Annotations.csv` | QC summaries |
| `analysis_config.yaml`, `run_manifest.json` | Copy of the config used, plus input hashes |

### Step 2: neighbour results

| File | Contents |
|------|----------|
| `Burst_Neighbours_Master.csv` | One row per burst × neighbour: shell, relative position, velocity ratio relative to frame background |
| `Neighbour_Shell_Coverage.csv` | Network and valid-velocity neighbour counts per burst and shell |
| `Neighbour_EventShell_Means_QC.csv`, `Neighbour_MovieShell_Means_QC.csv` | Burst-weighted and movie-level shell means |
| `Frame_Background_QC.csv`, `Junction_Topology_QC.csv`, `run_manifest.json` | QC and provenance |

### Step 3: `CM12_Code/results/`

| File | Contents |
|------|----------|
| `Burst_Junction_Measurements.csv` | Longitudinal record: burst × role × junction × relative frame (−3…+3), with length change and rotation |
| `Junction_Event_RoleSector_Means.csv` | F4: mean/sum signed length change per burst, role (primary/secondary) and onset sector |
| `Junction_Dominance_Events.csv` | F5: dominant junction and dominance fraction per burst × role × sector |
| `Dominant_Junction_Trajectories.csv` | Time course of the dominant junctions |
| `Internal_Junction_QC.csv`, `Ambiguous_Secondary_Sectors.csv` | QC |
| `manifest.json` | Axis source, input hashes, config and conventions |

---

## Known assumptions and limitations

- **Movies:** CM12 requires `MovementAxis.csv` to contain exactly the movies `M1`, `M2` and `M3` (`read_cm11_axes`).
- **Surface:** the analysis was run on the apical surface, but the method applies equally to basal data. To analyse it, change `'Apical'` to `'Basal'` where it is passed in the scripts (`generate_cell_kinematics.py` lines 68, 70, 76; `generate_junction_analysis.py` lines 81, 82).
- **Image size:** the 1-pixel junction-border test in CM12 assumes **1024 × 1024** images.
- **Duplicated helpers:** `cell_canonical_geometry.py` (CM11) and `junction_canonical_geometry.py` (CM12) are intentionally separate. They differ in how a border junction is defined (cell border flag vs 1-pixel image-edge test) and in orientation handling. Keep them separate unless both analyses are rerun.
- **Unused config keys:** `neighbours.include_ME_velocity` and `neighbours.background_population` in `CM12_Code/analysis_config.yaml` are not read by any script.
- `cell_canonical_geometry.py` / `junction_canonical_geometry.py` also contain a stand-alone CLI (`run_dataset`) and a legacy axis calculation. These are **not** used by the main pipeline.

---

## Licence

Released under the [MIT Licence](LICENSE).
