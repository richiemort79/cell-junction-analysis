# Methods and Definitions

This document describes the scientific definitions, conventions and units used by the code. Each definition says what the code **currently does**, with the function or script that implements it. If you change the code, update this file to match.

---

## 1. Terminology

| Term | Meaning |
|------|---------|
| **M** | Macrophage. A cell annotated as a macrophage **in that frame** |
| **E** | Epithelial cell. Any cell not annotated as a macrophage in that frame |
| **M-E contact** | An epithelial cell that shares a junction with a macrophage annotated in the same frame |
| **E-E** | An epithelial cell with no M-E contact in that frame |
| **Interval** | The step from frame *t−1* to frame *t* along one cell track. Velocities belong to the later frame *t* |
| **Burst** | A run of one or more consecutive frames in which a focal epithelial cell's posterior velocity is in the top *X*% (default 20%) of eligible focal intervals in that frame |
| **Focal cell** | The cell whose burst is being analysed |
| **Primary junction** | A junction that directly borders the focal cell |
| **Secondary junction** | A junction that touches a vertex of the focal cell but does not border it (it lies between two neighbouring cells) |
| **Shell *n*** | Neighbours *n* junction steps away from the focal cell in the epithelial contact network |

---

## 2. Units and calibration

| Quantity | Unit |
|----------|------|
| Position, displacement, junction length | µm (pixels ÷ `pixels_per_micron`, default 4.8177) |
| Velocity | µm/min (displacement ÷ `minutes_per_frame`, default 5.0) |
| Acceleration | µm/min² |
| Area | µm² (pixels² ÷ `pixels_per_micron`²) |
| Angles | degrees |
| Percentiles | 0–1 within a frame/track (`(rank − 1)/(n − 1)`, ties averaged); 0–100 for speed bins |

`movie_metadata` in the config can override the calibration for each movie.

---

## 3. Movement axis

- Each movie has a **fixed posterior unit vector** **p** = (`Posterior_X`, `Posterior_Y`), given in `CM11_Code/original_axis.csv`. It is normalised to unit length when loaded.
- The **lateral** axis is **p** rotated by +90°: **l** = (−p_y, p_x).
- Cell centroids and junction vertices are projected onto these axes:
  `Posterior = x·p_x + y·p_y`, `Lateral = x·l_x + y·l_y` (in µm).
- CM11 writes the axes it used to `MovementAxis.csv`. **CM12 uses that file as its only source of axes.** `read_cm11_axes` rejects an axis that is not finite, not unit length, not orthogonal, or not handed in this way.
- `calculate_movement_axis` (which takes the mean net displacement of complete, non-border, non-macrophage tracks) is a legacy helper. The definitive pipeline does not use it.

---

## 4. Cell identity and contact (`build_cells`, `add_me_contact_and_percentiles`)

1. **Macrophage identity is frame-specific.** A positive annotation `(Movie, Surface, Frame, Local cell ID)` marks only that cell-frame. Missing annotations are not imputed.
2. `MacrophageTrackEverAnnotated` records whether a track was annotated in *any* frame. It is used for track QC only and never marks other frames as macrophage.
3. **M-E contact:** for each junction in a frame, if one adjoining cell is annotated as a macrophage in that frame and the other is not, the other cell has M-E contact in that frame.
4. **Contact class** for each cell-frame: `M` if macrophage, else `M-E` if it has M-E contact, else `E-E`.
5. **Eligible epithelial cell-frame:** not a macrophage, not a Tissue Analyser border cell, and no M-E contact.

---

## 5. Movement intervals (`generate_cell_kinematics.py`)

### 5.1 Valid movement interval
An interval at frame *t* is **valid** if **all** of the following hold:
- the previous observation of the track is at frame *t−1* (consecutive frames)
- the cell is not a macrophage and not a border cell at *t* **or** at *t−1*
- the cell's macrophage identity did not change between *t−1* and *t*
- the posterior and lateral velocities are finite
- the interval is not excluded by area QC (§5.3)

### 5.2 Eligible E-E interval
A valid interval where the cell is an eligible epithelial cell-frame (§4.5) at both *t* and *t−1*.

### 5.3 Area-change QC
For eligible E-E intervals only:
- fold change = max(A_t / A_{t−1}, A_{t−1} / A_t)
- if fold change ≥ `max_area_fold_change` (default 1.75), the interval is a **trigger**
- the trigger **and** the eligible E-E intervals immediately before and after it (same track, consecutive frames) are excluded, because a segmentation error at either end of the interval affects both neighbouring intervals

### 5.4 Track-quality filter (focal cells only)
`track_quality.focal_track_filter` decides which tracks can contribute **focal (burst) cells**:

| Option | Track passes if… |
|--------|-------------------|
| `valid_intervals` | always (only interval-level eligibility applies) |
| `minimum_frames` | it is observed in ≥ `minimum_focal_track_frames` frames |
| `complete_or_border_explained` | it has no internal gaps, and each end either reaches the first/last movie frame or occurs at the image border |

These filters never remove cells from the neighbour network or from F1–F3.

---

## 6. Burst detection

1. Within each frame, rank the posterior velocity of all **eligible focal intervals** (eligible E-E intervals on a track that passes the track filter). Percentile = (rank − 1)/(n − 1). If only one interval is eligible, its percentile is 1.
2. A cell-frame **qualifies** if its percentile ≥ 1 − `burst_top_percent`/100.
3. Consecutive qualifying frames on the same track form one **burst episode**. Runs separated by a frame gap are never joined.
4. The **onset** is the first frame of the episode. Event IDs are `<Movie>_B<nnnnnn>`, numbered in order of (track, onset frame).
5. `BurstEvents_Independent.csv` lists onset, end, duration, onset percentile, and the frame and value of the peak posterior velocity.

---

## 7. Cell movement summaries (F1–F3)

| Panel | Population | Measure |
|-------|------------|---------|
| **F1** | All valid intervals, split by contact class | Total speed √(v_post² + v_lat²) and posterior displacement |
| **F2** | Eligible E-E intervals | Alignment cosine = v_post / speed, averaged within speed-percentile bins (`speed_bin_percent`, per movie) |
| **F3** | All eligible E-E intervals (**not** filtered by the focal-track filter) | Percentage of total *positive* posterior displacement contributed by intervals in the top *X*% of posterior velocity, for X = 0…100 |

---

## 8. Junction geometry (`junction_canonical_geometry.build_junctions`)

- **Length:** `bond_length_in_px` ÷ `pixels_per_micron`.
- **ΔLength:** current length − length in the previous frame for the same `track_id_bonds`. It is defined only when that track ID occurs exactly once in **both** frames. Negative = contracting, positive = elongating.
- **Orientation (undirected):** θ = atan2(Δlateral, Δposterior) mod 180°, in the range [0, 180). θ and θ + 180° describe the same junction. It is undefined for zero-length junctions.
- **Acute angle to the posterior axis:** atan2(|Δlat|, |Δpost|), in the range [0, 90].
- **Junction class:** `E-E`, `M-E` or `M-M`, from the frame-specific macrophage status of the two adjoining cells.
- **Border junction (CM12):** any vertex within **1 pixel** of the image edge (≤ 1 or ≥ 1022 on a 1024 × 1024 image). CM12 does **not** use the cell border flag here. CM11's equivalent helper defines a border junction as one where either adjoining cell is a Tissue Analyser border cell.
- **Valid E-E dynamic junction:** uniquely tracked in both frames, finite ΔLength, class E-E in both frames, and not a border junction in either frame.

### 8.1 Sectors (`sector_and_angle`)
A position is classified relative to the focal cell centroid, using its offset (Δpost, Δlat):
- **Posterior** if Δpost > |Δlat|
- **Anterior** if −Δpost > |Δlat|
- **Lateral** otherwise (within 45° of the lateral axis)

Primary junctions are assigned a sector by their **midpoint**. Secondary junctions are assigned a sector by the **shared vertex** that links them to the focal cell.

### 8.2 Primary and secondary junctions
- **Primary:** every junction for which the focal cell is one of the two adjoining cells. It is valid if the focal cell-frame is eligible (§4.5) and the junction is a valid E-E dynamic junction.
- **Secondary:** find vertices with ≥ 3 incident bonds. For a focal cell represented at that vertex with exactly **2** primary bonds, every other bond at the vertex (≥ 1) is a secondary junction. Vertices are identified by exact coordinates (15 significant figures).
- If one physical secondary junction is reached via vertices in **different** sectors in the same frame, its sector is set to missing and listed in `Ambiguous_Secondary_Sectors.csv`.

---

## 9. Burst-centred junction analysis (CM12, F4/F4a/F5)

### 9.1 Roster and time window
- The window runs from `trajectory_before` frames before onset to `trajectory_after` frames after it (default −3…+3).
- A junction is included in the roster if, **at onset (relative frame 0)**, it is a valid primary or secondary junction of the focal cell in the Anterior, Posterior or Lateral sector.
- Role (primary/secondary) and sector are **fixed at onset** and do not change as the cell moves.
- The full burst × junction × relative-frame grid is kept. Frames where the junction is missing or ineligible stay in the grid with a missing `SignedDelta_um`. They are never dropped or set to zero.

### 9.2 F4: deformation
`Junction_Event_RoleSector_Means.csv` gives, for each burst, relative frame, role and onset sector, the mean and sum of `SignedDelta_um` over eligible junctions. Each physical junction carries equal weight within a burst.

### 9.3 F4a: rotation
- **Signed rotation between two undirected orientations:** δ = ((θ₁ − θ₀ + 90) mod 180) − 90, in the range [−90, 90).
- **±90° ambiguity:** at exactly 90° (within 1 × 10⁻⁸°) the direction of rotation cannot be determined. The code always uses **+90°** and sets `RotationStep90Ambiguous` / `RotationFromOnset90Ambiguous`.
- `JunctionRotationStep_deg`: the rotation between consecutive relative frames.
- `JunctionRotationFromOnset_deg`: the direct shortest rotation from the onset orientation.
- `CumulativeRotation_deg`: the sum of step rotations, starting at 0 at onset and accumulated forwards and backwards in time. A missing step **breaks** the cumulative path; it is never filled.
- Orientation is reported for any measured junction, whether or not its length change in that frame is eligible.

### 9.4 F5: dominance
Using onset-frame (relative frame 0) eligible changes only:

| Role | Sector | Motif sign |
|------|--------|-----------|
| Primary | Anterior | −1 (contraction expected) |
| Primary | Posterior | +1 (elongation expected) |
| Secondary | Anterior | +1 |
| Secondary | Posterior | −1 |
| any | Lateral | not a dominance group |

- **Motif contribution** = max(0, SignedDelta × motif sign). Changes in the opposite direction count as zero; they never inflate the denominator.
- **Dominant junction:** the junction with the largest contribution in each burst × role × sector. Exact ties are broken by the smallest junction track ID, and `NTiedLargest` reports how many tied.
- **Dominance fraction** = largest contribution ÷ total motif contribution. It is defined only when the total is > 0 (`DominanceDefined`).
- A dominant junction is chosen **only** from onset data. It is never selected based on what it does afterwards.

---

## 10. Neighbour analysis (F6/F7, `generate_neighbour_analysis.py`)

- **Network:** for each frame, epithelial cells are nodes. Two cells are linked if they share a junction with `bond_length_in_px > 0`. Macrophages annotated in that frame and border cells are left out of the network. Cells with M-E contact **and short or filtered tracks remain in the network**, so connectivity is preserved.
- **Shells:** breadth-first search from the focal cell at burst onset, out to `max_shell` (default 6). Each neighbour is assigned to the shell where it is first reached.
- **Relative position:** the neighbour's posterior/lateral offset from the focal cell, and its angle from the posterior axis (0–360°).
- **Background:** the arithmetic mean posterior velocity of valid, non-border E-E intervals in the same movie and frame.
- **Velocity ratio:** neighbour posterior velocity ÷ background. This is defined only when the neighbour has a valid E-E interval **and** the background is > 0. `FrameBackgroundNearZero` flags frames where the background is ≤ 0.
- **Weighting:** shell means are calculated per burst first. Movie-level values are means over bursts, so each burst carries equal weight. `SD_BetweenBursts` is the standard deviation across bursts.

---

## 11. Reproducibility and provenance

- All CSVs are written with `float_format='%.12g'`. Underlying values are not rounded.
- Each step writes a manifest (`run_manifest.json` / `manifest.json`) containing SHA-256 hashes of every input file, the config, and (for downstream steps) hashes of the CM11 kinematics and burst roster.
- Steps 2 and 3 check that `BurstEvents_Independent.csv` matches the `BurstOnset` flags in `Cell_Kinematics_Enriched.csv`. They stop if the two disagree.
- Internal checks include: unique (movie, frame, track) keys; positive-posterior-displacement fractions summing to 1 in each movie; unique burst × neighbour pairs; shells within 1…`max_shell`; and unique burst × role × junction × frame keys.
