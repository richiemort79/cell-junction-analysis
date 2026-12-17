#!/usr/bin/env python3
"""CM11 canonical CELL geometry and contact-classification helpers.

Purpose
-------
Parse Tissue Analyser cell/junction exports, attach frame-specific macrophage
annotations, establish epithelial contact classes and project geometry onto
the fixed posterior/lateral movement axes.

The junction functions retained here support CM11 contact/kinematics
preprocessing. They are NOT the definitive F4/F4a/F5 junction-deformation
pipeline; CM12 owns those analyses and its own junction geometry module.

Scientific conventions
----------------------
* `Macrophage` is frame-based: a positive annotation applies to that frame.
  `MacrophageTrackEverAnnotated` records annotation history for track QC;
  it does not permanently assign macrophage identity to unannotated frames.
* M-E contact is determined from same-frame macrophage annotation and
  junction adjacency, not inferred from a track's annotation history.
* The CM11 kinematics generator supplies frozen posterior-axis components
  from `original_axis.csv`. The exported `MovementAxis.csv` is the
  authoritative axis handover to CM12.
* Geometry, topology and movement-interval eligibility are distinct concepts.
  CM11's contact/graph use of raw junctions does not imply CM12's 1-pixel
  endpoint-boundary criterion for junction deformation.
* Units and calibration are defined in analysis_config.yaml.
"""

from pathlib import Path
import argparse
import csv
import math
import re
import zipfile
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd


DEFAULT_CELL_COLUMNS = [
    "filename", "frame_nb", "local_id_cells", "center_x_cells", "center_y_cells",
    "s1_stretch_cells", "s2_stretch_cells", "s0_stretch_cells",
    "orientation_cells", "area_cells", "perimeter_length",
    "is_border_cell", "local_id_cells_2", "track_id_cells"
]

DEFAULT_JUNCTION_COLUMNS = [
    "filename", "frame_nb", "local_id_bonds", "local_id_bonds_2",
    "track_id_bonds", "bond_size_in_px", "bond_length_in_px",
    "bond_orientation", "vx_1_x", "vx_1_y", "vx_2_x", "vx_2_y",
    "cell_id_around_bond1", "cell_id_around_bond2"
]


# excel_col_to_index: Convert an Excel-style column reference to a zero-based index.
def excel_col_to_index(cell_ref: str) -> int:
    letters = re.match(r"([A-Z]+)", cell_ref).group(1)
    n = 0
    for ch in letters:
        n = n * 26 + ord(ch) - ord("A") + 1
    return n - 1


def read_simple_xlsx_first_sheet(path: str | Path) -> pd.DataFrame:
    """Read a simple .xlsx first worksheet using only Python stdlib XML parsing.

    This avoids requiring an Excel engine merely for the annotation workbook.
    It supports shared strings, booleans, inline strings and numeric values.
    """
    path = Path(path)
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(path) as zf:
        shared = []
        if "xl/sharedStrings.xml" in zf.namelist():
            root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in root.findall("m:si", ns):
                shared.append("".join(t.text or "" for t in si.iter(
                    "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t"
                )))

        sheet = ET.fromstring(zf.read("xl/worksheets/sheet1.xml"))
        rows = []
        max_col = 0
        for row in sheet.findall(".//m:sheetData/m:row", ns):
            values = {}
            for c in row.findall("m:c", ns):
                ref = c.attrib.get("r")
                idx = excel_col_to_index(ref)
                max_col = max(max_col, idx)
                typ = c.attrib.get("t")
                v = c.find("m:v", ns)
                if typ == "inlineStr":
                    node = c.find("m:is/m:t", ns)
                    value = None if node is None else node.text
                else:
                    raw = None if v is None else v.text
                    if raw is None:
                        value = None
                    elif typ == "s":
                        value = shared[int(raw)]
                    elif typ == "b":
                        value = raw == "1"
                    else:
                        value = raw
                values[idx] = value
            rows.append(values)

    matrix = [[r.get(i) for i in range(max_col + 1)] for r in rows]
    if not matrix:
        return pd.DataFrame()
    headers = matrix[0]
    df = pd.DataFrame(matrix[1:], columns=headers)
    return df


# as_bool_series: Normalise imported Boolean-like annotation values for downstream flags.
def as_bool_series(s: pd.Series) -> pd.Series:
    if s.dtype == bool:
        return s
    return (
        s.astype(str).str.strip().str.lower()
        .map({"true": True, "false": False, "1": True, "0": False})
        .fillna(False)
        .astype(bool)
    )


def percentile_zero_to_one(values: pd.Series) -> pd.Series:
    """0=lowest, 1=highest. Ties use average rank. n<2 -> NaN."""
    out = pd.Series(np.nan, index=values.index, dtype=float)
    valid = values.notna()
    n = int(valid.sum())
    if n < 2:
        return out
    ranks = values.loc[valid].rank(method="average", ascending=True)
    out.loc[valid] = (ranks - 1.0) / (n - 1.0)
    return out


# add_group_percentile: Compute percentile ranks within the specified grouping.
def add_group_percentile(df: pd.DataFrame, value_col: str, group_cols: list[str],
                         eligible_col: str, output_col: str) -> pd.DataFrame:
    result = pd.Series(np.nan, index=df.index, dtype=float)
    eligible_idx = df.index[df[eligible_col].fillna(False) & df[value_col].notna()]
    if len(eligible_idx) == 0:
        df[output_col] = result
        return df

    eligible = df.loc[eligible_idx, group_cols + [value_col]].copy()
    ranked = eligible.groupby(group_cols, dropna=False)[value_col].transform(percentile_zero_to_one)
    result.loc[eligible_idx] = ranked.values
    df[output_col] = result
    return df


# load_annotations: Load frame-specific macrophage annotations without propagating identity across frames.
def load_annotations(path: Path, movie: str, surface: str) -> pd.DataFrame:
    if path.suffix.lower() == ".csv":
        ann = pd.read_csv(path)
    else:
        ann = read_simple_xlsx_first_sheet(path)

    rename = {}
    for c in ann.columns:
        clean = str(c).strip().lower()
        if clean == "frame":
            rename[c] = "frame_nb"
        elif clean == "local cell id":
            rename[c] = "local_id_cells_2"
        elif clean == "macrophage":
            rename[c] = "Macrophage"
        elif clean == "movie":
            rename[c] = "Movie"
        elif clean == "surface":
            rename[c] = "Surface"
    ann = ann.rename(columns=rename)
    required = {"frame_nb", "local_id_cells_2", "Macrophage", "Movie", "Surface"}
    missing = required - set(ann.columns)
    if missing:
        raise ValueError(f"Macrophage annotation file missing columns: {sorted(missing)}")

    ann["frame_nb"] = pd.to_numeric(ann["frame_nb"], errors="coerce").astype("Int64")
    ann["local_id_cells_2"] = pd.to_numeric(ann["local_id_cells_2"], errors="coerce").astype("Int64")
    ann["Macrophage"] = as_bool_series(ann["Macrophage"])
    ann["Movie"] = ann["Movie"].astype(str).str.strip()
    ann["Surface"] = ann["Surface"].astype(str).str.strip()
    ann = ann[(ann["Movie"] == movie) & (ann["Surface"] == surface)].copy()
    return ann[["frame_nb", "local_id_cells_2", "Macrophage"]].drop_duplicates()


# calculate_movement_axis: Derive axis geometry when explicitly requested; CM11 kinematics uses frozen supplied axes.
def calculate_movement_axis(cells: pd.DataFrame, expected_frames: list[int]) -> dict:
    expected_set = set(expected_frames)

    def track_is_axis_eligible(g: pd.DataFrame) -> bool:
        frames = set(g["frame_nb"].dropna().astype(int))
        return (
            expected_set.issubset(frames)
            and not bool(g["Macrophage"].fillna(False).any())
            and not bool(g["is_border_cell"].fillna(False).any())
        )

    eligible_ids = [
        tid for tid, g in cells.groupby("track_id_cells", dropna=True)
        if track_is_axis_eligible(g)
    ]
    axis_cells = cells[cells["track_id_cells"].isin(eligible_ids)]

    start = (
        axis_cells[axis_cells["frame_nb"] == min(expected_frames)]
        [["track_id_cells", "center_x_cells", "center_y_cells"]]
        .rename(columns={"center_x_cells": "Start X", "center_y_cells": "Start Y"})
    )
    end = (
        axis_cells[axis_cells["frame_nb"] == max(expected_frames)]
        [["track_id_cells", "center_x_cells", "center_y_cells"]]
        .rename(columns={"center_x_cells": "End X", "center_y_cells": "End Y"})
    )
    disp = start.merge(end, on="track_id_cells", how="inner")
    disp["dX"] = disp["End X"] - disp["Start X"]
    disp["dY"] = disp["End Y"] - disp["Start Y"]

    mean_dx = disp["dX"].mean()
    mean_dy = disp["dY"].mean()
    norm = math.hypot(mean_dx, mean_dy)
    if not np.isfinite(norm) or norm == 0:
        raise ValueError("Could not calculate a non-zero movement axis.")

    px = mean_dx / norm
    py = mean_dy / norm
    return {
        "Posterior_X": px,
        "Posterior_Y": py,
        "Lateral_X": -py,
        "Lateral_Y": px,
        "Axis_Eligible_Track_Count": len(disp),
        "Mean_Net_dX_px": mean_dx,
        "Mean_Net_dY_px": mean_dy,
    }


# build_cells: Construct per-frame cell geometry and apply frame-based macrophage annotations.
def build_cells(cell_csv: Path, annotations: Path, movie: str, surface: str,
                pixels_per_micron: float, minutes_per_frame: float,
                expected_frames: list[int], posterior_x: float | None = None,
                posterior_y: float | None = None) -> tuple[pd.DataFrame, dict]:
    cells = pd.read_csv(cell_csv, sep="\t" if b"\t" in Path(cell_csv).open("rb").readline() else ",", usecols=lambda c: c in DEFAULT_CELL_COLUMNS)
    cells["Movie"] = movie
    cells["Surface"] = surface

    numeric = [
        "frame_nb", "local_id_cells", "local_id_cells_2", "track_id_cells",
        "center_x_cells", "center_y_cells", "area_cells", "perimeter_length",
        "s1_stretch_cells", "s2_stretch_cells", "s0_stretch_cells", "orientation_cells"
    ]
    for c in numeric:
        if c in cells:
            cells[c] = pd.to_numeric(cells[c], errors="coerce")
    cells["is_border_cell"] = as_bool_series(cells["is_border_cell"])

    ann = load_annotations(annotations, movie, surface)
    ann_keys = ann.loc[ann["Macrophage"], ["frame_nb", "local_id_cells_2"]].drop_duplicates()
    ann_keys["Macrophage"] = True
    cells = cells.merge(ann_keys, on=["frame_nb", "local_id_cells_2"], how="left")
    cells["MacrophageAnnotationAtFrame"] = cells["Macrophage"].fillna(False).astype(bool)
    # Track identity is permanent. Missing frame annotation is not an epithelial assignment.
    # Never stitch separate track IDs even if they belong to the same physical macrophage.
    cells["MacrophageTrackEverAnnotated"] = cells.groupby("track_id_cells", dropna=False)["MacrophageAnnotationAtFrame"].transform("any").astype(bool)
    cells["Macrophage"] = cells["MacrophageAnnotationAtFrame"].astype(bool)

    if (posterior_x is None) != (posterior_y is None):
        raise ValueError("Provide both --posterior-x and --posterior-y, or neither.")

    if posterior_x is not None and posterior_y is not None:
        norm = math.hypot(posterior_x, posterior_y)
        if not np.isfinite(norm) or norm == 0:
            raise ValueError("Supplied posterior axis must be finite and non-zero.")
        px = posterior_x / norm
        py = posterior_y / norm
        axis = {
            "Posterior_X": px,
            "Posterior_Y": py,
            "Lateral_X": -py,
            "Lateral_Y": px,
            "Axis_Eligible_Track_Count": np.nan,
            "Mean_Net_dX_px": np.nan,
            "Mean_Net_dY_px": np.nan,
            "Axis_Source": "Externally supplied",
        }
    else:
        axis = calculate_movement_axis(cells, expected_frames)
        axis["Axis_Source"] = "Calculated from this dataset"

    cells["Center X µm"] = cells["center_x_cells"] / pixels_per_micron
    cells["Center Y µm"] = cells["center_y_cells"] / pixels_per_micron
    cells["Posterior Position µm"] = (
        cells["Center X µm"] * axis["Posterior_X"]
        + cells["Center Y µm"] * axis["Posterior_Y"]
    )
    cells["Lateral Position µm"] = (
        cells["Center X µm"] * axis["Lateral_X"]
        + cells["Center Y µm"] * axis["Lateral_Y"]
    )

    cells = cells.sort_values(["track_id_cells", "frame_nb"], kind="stable").copy()
    grp = cells.groupby("track_id_cells", dropna=False)
    prev_frame = grp["frame_nb"].shift(1)
    consecutive = prev_frame.eq(cells["frame_nb"] - 1)

    prev_post = grp["Posterior Position µm"].shift(1).where(consecutive)
    prev_lat = grp["Lateral Position µm"].shift(1).where(consecutive)
    cells["Previous Posterior Position µm"] = prev_post
    cells["Previous Lateral Position µm"] = prev_lat
    cells["Posterior Displacement µm"] = cells["Posterior Position µm"] - prev_post
    cells["Lateral Displacement µm"] = cells["Lateral Position µm"] - prev_lat
    cells["Posterior Velocity µm/min"] = cells["Posterior Displacement µm"] / minutes_per_frame
    cells["Lateral Velocity µm/min"] = cells["Lateral Displacement µm"] / minutes_per_frame

    prev_vel = grp["Posterior Velocity µm/min"].shift(1).where(consecutive)
    cells["Previous Posterior Velocity µm/min"] = prev_vel
    cells["Posterior Acceleration µm/min²"] = (
        (cells["Posterior Velocity µm/min"] - prev_vel) / minutes_per_frame
    )

    return cells, axis


# map_junction_cells: Resolve raw junction endpoints to cells in the same frame.
def map_junction_cells(junc: pd.DataFrame, cells: pd.DataFrame) -> pd.DataFrame:
    lookup_cols = [
        "Movie", "Surface", "frame_nb", "local_id_cells_2", "track_id_cells",
        "Macrophage", "MacrophageAnnotationAtFrame", "is_border_cell", "Posterior Position µm", "Lateral Position µm",
        "Posterior Velocity µm/min", "Posterior Acceleration µm/min²",
        "Eligible Epithelial Cell-Frame",
        "Posterior Velocity Percentile Within Track",
        "Posterior Velocity Percentile Within Frame",
        "Posterior Acceleration Percentile Within Track",
        "Posterior Acceleration Percentile Within Frame",
        "Has M-E Contact",
    ]
    lookup_cols = [c for c in lookup_cols if c in cells.columns]
    lookup = cells[lookup_cols].drop_duplicates(
        ["Movie", "Surface", "frame_nb", "local_id_cells_2"]
    )

    out = junc.merge(
        lookup.add_prefix("C1_"),
        left_on=["Movie", "Surface", "frame_nb", "cell_id_around_bond1"],
        right_on=["C1_Movie", "C1_Surface", "C1_frame_nb", "C1_local_id_cells_2"],
        how="left",
    )
    out = out.drop(columns=["C1_Movie", "C1_Surface", "C1_frame_nb", "C1_local_id_cells_2"])
    out = out.merge(
        lookup.add_prefix("C2_"),
        left_on=["Movie", "Surface", "frame_nb", "cell_id_around_bond2"],
        right_on=["C2_Movie", "C2_Surface", "C2_frame_nb", "C2_local_id_cells_2"],
        how="left",
    )
    out = out.drop(columns=["C2_Movie", "C2_Surface", "C2_frame_nb", "C2_local_id_cells_2"])
    return out


# add_me_contact_and_percentiles: Classify frame-specific M-E contacts and compute eligible reference percentiles.
def add_me_contact_and_percentiles(cells: pd.DataFrame, junction_csv: Path,
                                   movie: str, surface: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    j = pd.read_csv(junction_csv, sep="\t" if b"\t" in Path(junction_csv).open("rb").readline() else ",", usecols=DEFAULT_JUNCTION_COLUMNS)
    j["Movie"] = movie
    j["Surface"] = surface
    for c in ["frame_nb", "cell_id_around_bond1", "cell_id_around_bond2",
              "track_id_bonds", "local_id_bonds", "local_id_bonds_2"]:
        j[c] = pd.to_numeric(j[c], errors="coerce")

    mapped = map_junction_cells(j, cells)

    # Contact is detected ONLY from positive macrophage annotation in this frame.
    # Track-propagated identity is for permanent cell identity and exclusions,
    # never for inferring contact in an unannotated frame.
    c1_m = mapped["C1_MacrophageAnnotationAtFrame"]
    c2_m = mapped["C2_MacrophageAnnotationAtFrame"]
    epithelial_contact = []
    mask12 = c1_m.eq(True) & mapped["C2_Macrophage"].eq(False)
    e12 = mapped.loc[mask12, ["Movie", "Surface", "frame_nb", "C2_track_id_cells"]].rename(
        columns={"C2_track_id_cells": "track_id_cells"}
    )
    mask21 = c2_m.eq(True) & mapped["C1_Macrophage"].eq(False)
    e21 = mapped.loc[mask21, ["Movie", "Surface", "frame_nb", "C1_track_id_cells"]].rename(
        columns={"C1_track_id_cells": "track_id_cells"}
    )
    me = pd.concat([e12, e21], ignore_index=True).dropna(subset=["track_id_cells"]).drop_duplicates()
    me["Has M-E Contact"] = True

    cells = cells.merge(
        me, on=["Movie", "Surface", "frame_nb", "track_id_cells"], how="left"
    )
    cells["Has M-E Contact"] = cells["Has M-E Contact"].fillna(False).astype(bool)
    cells["Eligible Epithelial Cell-Frame"] = (
        ~cells["Macrophage"].fillna(False)
        & ~cells["is_border_cell"].fillna(False)
        & ~cells["Has M-E Contact"].fillna(False)
    )

    cells = add_group_percentile(
        cells, "Posterior Velocity µm/min",
        ["Movie", "Surface", "track_id_cells"],
        "Eligible Epithelial Cell-Frame",
        "Posterior Velocity Percentile Within Track",
    )
    cells = add_group_percentile(
        cells, "Posterior Velocity µm/min",
        ["Movie", "Surface", "frame_nb"],
        "Eligible Epithelial Cell-Frame",
        "Posterior Velocity Percentile Within Frame",
    )
    cells = add_group_percentile(
        cells, "Posterior Acceleration µm/min²",
        ["Movie", "Surface", "track_id_cells"],
        "Eligible Epithelial Cell-Frame",
        "Posterior Acceleration Percentile Within Track",
    )
    cells = add_group_percentile(
        cells, "Posterior Acceleration µm/min²",
        ["Movie", "Surface", "frame_nb"],
        "Eligible Epithelial Cell-Frame",
        "Posterior Acceleration Percentile Within Frame",
    )
    return cells, j


# build_junctions: Construct junction geometry needed for CM11 cell/contact preprocessing.
def build_junctions(j: pd.DataFrame, cells: pd.DataFrame, axis: dict,
                    pixels_per_micron: float) -> pd.DataFrame:
    for c in DEFAULT_JUNCTION_COLUMNS:
        if c != "filename":
            j[c] = pd.to_numeric(j[c], errors="coerce")

    keys = ["Movie", "Surface", "frame_nb", "track_id_bonds"]
    counts = j.groupby(keys, dropna=False).size().rename("Current Junction Track Count").reset_index()
    j = j.merge(counts, on=keys, how="left")

    j["Junction Length µm"] = j["bond_length_in_px"] / pixels_per_micron

    for v in [1, 2]:
        xum = j[f"vx_{v}_x"] / pixels_per_micron
        yum = j[f"vx_{v}_y"] / pixels_per_micron
        j[f"V{v} Posterior Position µm"] = xum * axis["Posterior_X"] + yum * axis["Posterior_Y"]
        j[f"V{v} Lateral Position µm"] = xum * axis["Lateral_X"] + yum * axis["Lateral_Y"]

    j["Junction Midpoint Posterior µm"] = (
        j["V1 Posterior Position µm"] + j["V2 Posterior Position µm"]
    ) / 2
    j["Junction Midpoint Lateral µm"] = (
        j["V1 Lateral Position µm"] + j["V2 Lateral Position µm"]
    ) / 2
    post_comp = j["V2 Posterior Position µm"] - j["V1 Posterior Position µm"]
    lat_comp = j["V2 Lateral Position µm"] - j["V1 Lateral Position µm"]
    j["Angle to Posterior Axis °"] = np.degrees(np.arctan2(np.abs(lat_comp), np.abs(post_comp)))

    # Previous count, regardless of uniqueness.
    prev_counts = counts.copy()
    prev_counts["frame_nb"] = prev_counts["frame_nb"] + 1
    prev_counts = prev_counts.rename(
        columns={"Current Junction Track Count": "Previous Junction Track Count"}
    )
    j = j.merge(prev_counts, on=keys, how="left")

    # Previous length from uniquely represented tracks only.
    prev_len = j.loc[
        j["Current Junction Track Count"].eq(1),
        keys + ["Junction Length µm"]
    ].copy()
    prev_len["frame_nb"] = prev_len["frame_nb"] + 1
    prev_len = prev_len.rename(columns={"Junction Length µm": "Previous Junction Length µm"})
    j = j.merge(prev_len, on=keys, how="left")

    j["Junction ΔLength µm"] = np.where(
        j["Current Junction Track Count"].eq(1)
        & j["Previous Junction Track Count"].eq(1)
        & j["Previous Junction Length µm"].notna(),
        j["Junction Length µm"] - j["Previous Junction Length µm"],
        np.nan,
    )
    j["Junction Fractional ΔLength"] = np.where(
        j["Previous Junction Length µm"].notna()
        & j["Previous Junction Length µm"].ne(0)
        & j["Junction ΔLength µm"].notna(),
        j["Junction ΔLength µm"] / j["Previous Junction Length µm"],
        np.nan,
    )
    j["Junction Direction"] = np.select(
        [j["Junction ΔLength µm"].lt(0), j["Junction ΔLength µm"].gt(0),
         j["Junction ΔLength µm"].eq(0)],
        ["Contracting", "Elongating", "No change"],
        default=None,
    )

    j["Junction Tracking QC"] = np.select(
        [
            j["Current Junction Track Count"].gt(1),
            j["Previous Junction Track Count"].isna(),
            j["Previous Junction Track Count"].gt(1),
        ],
        [
            "Ambiguous current track",
            "No previous tracked junction",
            "Ambiguous previous track",
        ],
        default="OK",
    )

    # Re-map using fully processed cells.
    j = map_junction_cells(j, cells)

    c1m = j["C1_Macrophage"]
    c2m = j["C2_Macrophage"]
    j["Junction Class"] = np.select(
        [
            c1m.isna() | c2m.isna(),
            c1m.eq(True) & c2m.eq(True),
            c1m.eq(True) ^ c2m.eq(True),
        ],
        [None, "M-M", "M-E"],
        default="E-E",
    )
    j["Junction Border"] = j["C1_is_border_cell"].eq(True) | j["C2_is_border_cell"].eq(True)

    prev_status = j.loc[
        j["Current Junction Track Count"].eq(1),
        keys + ["Junction Class", "Junction Border"]
    ].copy()
    prev_status["frame_nb"] = prev_status["frame_nb"] + 1
    prev_status = prev_status.rename(columns={
        "Junction Class": "Previous Junction Class",
        "Junction Border": "Previous Junction Border",
    })
    j = j.merge(prev_status, on=keys, how="left")

    j["Valid E-E Dynamic Junction"] = (
        j["Current Junction Track Count"].eq(1)
        & j["Previous Junction Track Count"].eq(1)
        & j["Junction ΔLength µm"].notna()
        & j["Junction Class"].eq("E-E")
        & j["Previous Junction Class"].eq("E-E")
        & ~j["Junction Border"].fillna(False)
        & ~j["Previous Junction Border"].fillna(False)
    )
    return j


# sector_and_angle: Express a position or direction relative to the configured movement axes.
def sector_and_angle(rel_post: pd.Series, rel_lat: pd.Series):
    valid = rel_post.notna() & rel_lat.notna()
    sector = pd.Series(None, index=rel_post.index, dtype=object)
    sector.loc[valid & (rel_post > rel_lat.abs())] = "Posterior"
    sector.loc[valid & (-rel_post > rel_lat.abs())] = "Anterior"
    sector.loc[valid & sector.isna()] = "Lateral"
    angle = pd.Series(np.nan, index=rel_post.index, dtype=float)
    angle.loc[valid] = np.degrees(np.arctan2(rel_lat.loc[valid].abs(), rel_post.loc[valid]))
    return sector, angle


# focal_side_table: Construct focal-cell junction adjacency for downstream topology calculations.
def focal_side_table(j: pd.DataFrame, side: int) -> pd.DataFrame:
    other = 2 if side == 1 else 1
    prefix = f"C{side}_"
    cols = {
        f"{prefix}track_id_cells": "Focal Cell Track ID",
        f"C{other}_track_id_cells": "Other Cell Track ID",
        f"{prefix}Macrophage": "Focal Cell Macrophage",
        f"{prefix}is_border_cell": "Focal Cell Border",
        f"{prefix}Has M-E Contact": "Focal Cell Has M-E Contact",
        f"{prefix}Eligible Epithelial Cell-Frame": "Focal Cell Eligible Epithelial Cell-Frame",
        f"{prefix}Posterior Position µm": "Focal Cell Posterior Position µm",
        f"{prefix}Lateral Position µm": "Focal Cell Lateral Position µm",
        f"{prefix}Posterior Velocity µm/min": "Focal Cell Posterior Velocity µm/min",
        f"{prefix}Posterior Acceleration µm/min²": "Focal Cell Posterior Acceleration µm/min²",
        f"{prefix}Posterior Velocity Percentile Within Track": "Focal Cell Velocity Percentile Within Track",
        f"{prefix}Posterior Velocity Percentile Within Frame": "Focal Cell Velocity Percentile Within Frame",
        f"{prefix}Posterior Acceleration Percentile Within Track": "Focal Cell Acceleration Percentile Within Track",
        f"{prefix}Posterior Acceleration Percentile Within Frame": "Focal Cell Acceleration Percentile Within Frame",
    }
    common = [
        "Movie", "Surface", "frame_nb", "track_id_bonds",
        "Junction Class", "Junction Length µm", "Previous Junction Length µm",
        "Junction ΔLength µm", "Junction Fractional ΔLength", "Junction Direction",
        "Junction Midpoint Posterior µm", "Junction Midpoint Lateral µm",
        "Angle to Posterior Axis °", "Current Junction Track Count",
        "Previous Junction Track Count", "Junction Tracking QC",
        "Valid E-E Dynamic Junction"
    ]
    out = j[common + list(cols)].rename(columns=cols).copy()
    out["Focal Junction Side"] = f"Cell {side}"
    return out


# build_primary: Identify junctions directly adjoining the focal cell.
def build_primary(j: pd.DataFrame) -> pd.DataFrame:
    p = pd.concat([focal_side_table(j, 1), focal_side_table(j, 2)], ignore_index=True)
    p = p[p["Focal Cell Track ID"].notna()].copy()
    p["Focal Cell Posterior-Moving"] = np.where(
        p["Focal Cell Posterior Velocity µm/min"].notna(),
        p["Focal Cell Posterior Velocity µm/min"] > 0,
        np.nan,
    )
    p["Junction Relative Posterior µm"] = (
        p["Junction Midpoint Posterior µm"] - p["Focal Cell Posterior Position µm"]
    )
    p["Junction Relative Lateral µm"] = (
        p["Junction Midpoint Lateral µm"] - p["Focal Cell Lateral Position µm"]
    )
    p["Junction Sector"], p["Junction Position Angle from Posterior °"] = sector_and_angle(
        p["Junction Relative Posterior µm"], p["Junction Relative Lateral µm"]
    )
    p["Valid Primary Junction Analysis"] = (
        p["Focal Cell Eligible Epithelial Cell-Frame"].eq(True)
        & p["Valid E-E Dynamic Junction"].eq(True)
    )
    p["Focal Primary Key"] = (
        p["Movie"].astype(str) + "|" + p["Surface"].astype(str) + "|"
        + p["frame_nb"].astype("Int64").astype(str) + "|"
        + p["Focal Cell Track ID"].astype("Int64").astype(str) + "|"
        + p["track_id_bonds"].astype("Int64").astype(str)
    )
    return p


# build_vertex_incidence: Construct vertex-level junction incidence for topology diagnostics.
def build_vertex_incidence(j: pd.DataFrame) -> pd.DataFrame:
    base_cols = [
        "Movie", "Surface", "frame_nb", "track_id_bonds",
        "C1_track_id_cells", "C2_track_id_cells",
        "Junction Class", "Angle to Posterior Axis °",
        "Junction ΔLength µm", "Junction Fractional ΔLength", "Junction Direction",
        "Valid E-E Dynamic Junction",
        "Junction Midpoint Posterior µm", "Junction Midpoint Lateral µm",
        "Current Junction Track Count", "Previous Junction Track Count",
        "Junction Tracking QC",
    ]
    v1 = j[base_cols + ["vx_1_x", "vx_1_y"]].copy()
    v1 = v1.rename(columns={
        "C1_track_id_cells": "Cell 1 Track ID",
        "C2_track_id_cells": "Cell 2 Track ID",
        "vx_1_x": "Vertex X", "vx_1_y": "Vertex Y",
    })
    v1["Endpoint"] = "V1"
    v2 = j[base_cols + ["vx_2_x", "vx_2_y"]].copy()
    v2 = v2.rename(columns={
        "C1_track_id_cells": "Cell 1 Track ID",
        "C2_track_id_cells": "Cell 2 Track ID",
        "vx_2_x": "Vertex X", "vx_2_y": "Vertex Y",
    })
    v2["Endpoint"] = "V2"
    inc = pd.concat([v1, v2], ignore_index=True)
    inc = inc[inc["Vertex X"].notna() & inc["Vertex Y"].notna()].copy()
    inc["Vertex Key"] = (
        inc["Movie"].astype(str) + "|" + inc["Surface"].astype(str) + "|"
        + inc["frame_nb"].astype("Int64").astype(str) + "|"
        + inc["Vertex X"].map(lambda x: format(float(x), ".15g")) + "|"
        + inc["Vertex Y"].map(lambda x: format(float(x), ".15g"))
    )
    count_keys = ["Movie", "Surface", "frame_nb", "Vertex Key"]
    inc["Incident Bond Count"] = inc.groupby(count_keys)["track_id_bonds"].transform("size")
    inc["Vertex Type"] = np.select(
        [
            inc["Incident Bond Count"].eq(2),
            inc["Incident Bond Count"].eq(3),
            inc["Incident Bond Count"].eq(4),
            inc["Incident Bond Count"].gt(4),
        ],
        ["2-bond / incomplete", "Tricellular", "4-bond / higher-order", "Higher-order / rosette"],
        default="Other",
    )
    return inc


# build_secondary: Identify second-order junction topology relative to a focal cell.
def build_secondary(j: pd.DataFrame, cells: pd.DataFrame, axis: dict,
                    pixels_per_micron: float) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Build one row per focal cell x vertex x secondary junction.

    Implemented with vectorised joins rather than Python loops over vertices.
    """
    inc = build_vertex_incidence(j)
    candidates = inc[inc["Incident Bond Count"].ge(3)].copy()

    vertex_id = ["Movie", "Surface", "frame_nb", "Vertex Key"]
    vertex_meta = ["Vertex X", "Vertex Y", "Incident Bond Count", "Vertex Type"]

    # Distinct focal cells represented at every vertex.
    vf1 = candidates[vertex_id + ["Cell 1 Track ID"]].rename(
        columns={"Cell 1 Track ID": "Focal Cell Track ID"}
    )
    vf2 = candidates[vertex_id + ["Cell 2 Track ID"]].rename(
        columns={"Cell 2 Track ID": "Focal Cell Track ID"}
    )
    vertex_focal = (
        pd.concat([vf1, vf2], ignore_index=True)
        .dropna(subset=["Focal Cell Track ID"])
        .drop_duplicates()
    )
    vertex_focal["Focal Cell Count"] = vertex_focal.groupby(vertex_id)[
        "Focal Cell Track ID"
    ].transform("size")

    # Cartesian within each vertex: each bond incidence viewed relative to each
    # focal cell represented at that vertex.
    expanded = candidates.merge(vertex_focal, on=vertex_id, how="inner")
    expanded["Is Primary"] = (
        expanded["Cell 1 Track ID"].eq(expanded["Focal Cell Track ID"])
        | expanded["Cell 2 Track ID"].eq(expanded["Focal Cell Track ID"])
    )

    focal_vertex_keys = vertex_id + ["Focal Cell Track ID"]
    counts = (
        expanded.groupby(focal_vertex_keys, dropna=False)["Is Primary"]
        .agg(Primary_Bond_Count="sum", Total_Bond_Count="size")
        .reset_index()
    )
    counts["Primary Bond Count"] = counts["Primary_Bond_Count"].astype(int)
    counts["Secondary Bond Count"] = (
        counts["Total_Bond_Count"] - counts["Primary_Bond_Count"]
    ).astype(int)
    counts = counts.drop(columns=["Primary_Bond_Count", "Total_Bond_Count"])

    expanded = expanded.merge(counts, on=focal_vertex_keys, how="left")
    sec = expanded[
        expanded["Primary Bond Count"].eq(2)
        & expanded["Secondary Bond Count"].ge(1)
        & ~expanded["Is Primary"]
    ].copy()

    if sec.empty:
        return sec, inc

    sec["Standard Tricellular Topology"] = (
        sec["Incident Bond Count"].eq(3)
        & sec["Focal Cell Count"].eq(3)
        & sec["Primary Bond Count"].eq(2)
        & sec["Secondary Bond Count"].eq(1)
    )
    sec["Higher-Order Secondary Vertex"] = sec["Secondary Bond Count"].gt(1)

    sec = sec.rename(columns={
        "track_id_bonds": "Secondary Bond Track ID",
        "Cell 1 Track ID": "Secondary Cell 1 Track ID",
        "Cell 2 Track ID": "Secondary Cell 2 Track ID",
        "Junction Class": "Secondary Junction Class",
        "Angle to Posterior Axis °": "Secondary Orientation Angle to Posterior °",
        "Junction ΔLength µm": "Secondary Junction ΔLength µm",
        "Junction Fractional ΔLength": "Secondary Junction Fractional ΔLength",
        "Junction Direction": "Secondary Junction Direction",
        "Valid E-E Dynamic Junction": "Secondary Valid E-E Dynamic Junction",
        "Junction Midpoint Posterior µm": "Secondary Junction Midpoint Posterior µm",
        "Junction Midpoint Lateral µm": "Secondary Junction Midpoint Lateral µm",
        "Current Junction Track Count": "Secondary Current Junction Track Count",
        "Previous Junction Track Count": "Secondary Previous Junction Track Count",
        "Junction Tracking QC": "Secondary Junction Tracking QC",
    })

    keep = vertex_id + vertex_meta + [
        "Focal Cell Track ID", "Focal Cell Count", "Primary Bond Count",
        "Secondary Bond Count", "Standard Tricellular Topology",
        "Higher-Order Secondary Vertex", "Secondary Bond Track ID",
        "Secondary Cell 1 Track ID", "Secondary Cell 2 Track ID",
        "Secondary Junction Class", "Secondary Orientation Angle to Posterior °",
        "Secondary Junction ΔLength µm", "Secondary Junction Fractional ΔLength",
        "Secondary Junction Direction", "Secondary Valid E-E Dynamic Junction",
        "Secondary Junction Midpoint Posterior µm",
        "Secondary Junction Midpoint Lateral µm",
        "Secondary Current Junction Track Count",
        "Secondary Previous Junction Track Count",
        "Secondary Junction Tracking QC",
    ]
    sec = sec[keep].copy()

    lookup_cols = [
        "Movie", "Surface", "frame_nb", "track_id_cells",
        "Macrophage", "is_border_cell", "Has M-E Contact",
        "Eligible Epithelial Cell-Frame",
        "Posterior Position µm", "Lateral Position µm",
        "Posterior Velocity µm/min", "Posterior Acceleration µm/min²",
        "Posterior Velocity Percentile Within Track",
        "Posterior Velocity Percentile Within Frame",
        "Posterior Acceleration Percentile Within Track",
        "Posterior Acceleration Percentile Within Frame",
    ]
    lookup = cells[lookup_cols].drop_duplicates(
        ["Movie", "Surface", "frame_nb", "track_id_cells"]
    )
    lookup = lookup.rename(columns={
        "track_id_cells": "Focal Cell Track ID",
        "Macrophage": "Focal Cell Macrophage",
        "is_border_cell": "Focal Cell Border",
        "Has M-E Contact": "Focal Cell Has M-E Contact",
        "Eligible Epithelial Cell-Frame": "Focal Cell Eligible Epithelial Cell-Frame",
        "Posterior Position µm": "Focal Cell Posterior Position µm",
        "Lateral Position µm": "Focal Cell Lateral Position µm",
        "Posterior Velocity µm/min": "Focal Cell Posterior Velocity µm/min",
        "Posterior Acceleration µm/min²": "Focal Cell Posterior Acceleration µm/min²",
        "Posterior Velocity Percentile Within Track": "Focal Cell Velocity Percentile Within Track",
        "Posterior Velocity Percentile Within Frame": "Focal Cell Velocity Percentile Within Frame",
        "Posterior Acceleration Percentile Within Track": "Focal Cell Acceleration Percentile Within Track",
        "Posterior Acceleration Percentile Within Frame": "Focal Cell Acceleration Percentile Within Frame",
    })
    sec = sec.merge(
        lookup, on=["Movie", "Surface", "frame_nb", "Focal Cell Track ID"], how="left"
    )

    xum = sec["Vertex X"] / pixels_per_micron
    yum = sec["Vertex Y"] / pixels_per_micron
    sec["Vertex Posterior Position µm"] = xum * axis["Posterior_X"] + yum * axis["Posterior_Y"]
    sec["Vertex Lateral Position µm"] = xum * axis["Lateral_X"] + yum * axis["Lateral_Y"]
    sec["Vertex Relative Posterior µm"] = sec["Vertex Posterior Position µm"] - sec["Focal Cell Posterior Position µm"]
    sec["Vertex Relative Lateral µm"] = sec["Vertex Lateral Position µm"] - sec["Focal Cell Lateral Position µm"]
    sec["Vertex Sector"], sec["Vertex Angle from Posterior °"] = sector_and_angle(
        sec["Vertex Relative Posterior µm"], sec["Vertex Relative Lateral µm"]
    )

    sec["Secondary Relative Posterior µm"] = (
        sec["Secondary Junction Midpoint Posterior µm"] - sec["Focal Cell Posterior Position µm"]
    )
    sec["Secondary Relative Lateral µm"] = (
        sec["Secondary Junction Midpoint Lateral µm"] - sec["Focal Cell Lateral Position µm"]
    )
    sec["Secondary Midpoint Sector"], sec["Secondary Midpoint Angle from Posterior °"] = sector_and_angle(
        sec["Secondary Relative Posterior µm"], sec["Secondary Relative Lateral µm"]
    )

    sec["Valid Secondary Junction Analysis"] = (
        sec["Focal Cell Eligible Epithelial Cell-Frame"].eq(True)
        & sec["Primary Bond Count"].eq(2)
        & sec["Secondary Bond Count"].ge(1)
        & sec["Secondary Valid E-E Dynamic Junction"].eq(True)
    )
    sec["Focal Secondary Key"] = (
        sec["Movie"].astype(str) + "|" + sec["Surface"].astype(str) + "|"
        + sec["frame_nb"].astype("Int64").astype(str) + "|"
        + sec["Focal Cell Track ID"].astype("Int64").astype(str) + "|"
        + sec["Vertex Key"].astype(str) + "|"
        + sec["Secondary Bond Track ID"].astype("Int64").astype(str)
    )
    return sec, inc

# contraction_summary: Summarise junction changes for legacy diagnostics; definitive F4/F5 is in CM12.
def contraction_summary(g: pd.DataFrame, delta_col: str, frac_col: str) -> pd.Series:
    deltas = g[delta_col].dropna().astype(float)
    fracs = g[frac_col].dropna().astype(float)
    n = len(deltas)
    if n == 0:
        return pd.Series(dtype=float)

    contracting = deltas[deltas < 0]
    elongating = deltas[deltas > 0]
    magnitudes = (-contracting).sort_values(ascending=False)

    total_mag = magnitudes.sum()
    if total_mag > 0:
        shares = magnitudes / total_mag
        largest_share = shares.iloc[0]
        effective_n = 1.0 / float((shares ** 2).sum())
        cumulative = shares.cumsum()
        n50 = int(np.searchsorted(cumulative.values, 0.50, side="left") + 1)
        n80 = int(np.searchsorted(cumulative.values, 0.80, side="left") + 1)
        largest_mag = magnitudes.iloc[0]
    else:
        largest_share = np.nan
        effective_n = np.nan
        n50 = np.nan
        n80 = np.nan
        largest_mag = np.nan

    return pd.Series({
        "N Valid Junctions": n,
        "N Contracting": len(contracting),
        "Fraction Contracting": len(contracting) / n,
        "N Elongating": len(elongating),
        "Fraction Elongating": len(elongating) / n,
        "N No Change": int((deltas == 0).sum()),
        "Mean ΔLength µm": deltas.mean(),
        "Median ΔLength µm": deltas.median(),
        "Total ΔLength µm": deltas.sum(),
        "Mean Fractional ΔLength": fracs.mean() if len(fracs) else np.nan,
        "Median Fractional ΔLength": fracs.median() if len(fracs) else np.nan,
        "Total Contraction Magnitude µm": total_mag,
        "Largest Contraction Magnitude µm": largest_mag,
        "Largest Junction Contraction Fraction": largest_share,
        "Effective N Contracting Junctions": effective_n,
        "N Junctions for 50% Contraction": n50,
        "N Junctions for 80% Contraction": n80,
    })


def build_domain_summary(primary_valid: pd.DataFrame, secondary_valid: pd.DataFrame) -> pd.DataFrame:
    """Cell-frame-domain summary with vectorised contraction dominance metrics."""
    movement_cols = [
        "Focal Cell Posterior Velocity µm/min",
        "Focal Cell Posterior Acceleration µm/min²",
        "Focal Cell Velocity Percentile Within Track",
        "Focal Cell Velocity Percentile Within Frame",
        "Focal Cell Acceleration Percentile Within Track",
        "Focal Cell Acceleration Percentile Within Frame",
    ]

    p = primary_valid[
        ["Movie", "Surface", "frame_nb", "Focal Cell Track ID", "track_id_bonds",
         "Junction Sector", "Junction ΔLength µm", "Junction Fractional ΔLength"]
        + movement_cols
    ].copy()
    p = p.rename(columns={
        "track_id_bonds": "Junction Track ID",
        "Junction Sector": "Sector",
        "Junction ΔLength µm": "ΔLength µm",
        "Junction Fractional ΔLength": "Fractional ΔLength",
    })
    p["Junction Role"] = "Primary"

    s = secondary_valid[
        ["Movie", "Surface", "frame_nb", "Focal Cell Track ID", "Secondary Bond Track ID",
         "Vertex Sector", "Secondary Junction ΔLength µm",
         "Secondary Junction Fractional ΔLength"]
        + movement_cols
    ].copy()
    s = s.rename(columns={
        "Secondary Bond Track ID": "Junction Track ID",
        "Vertex Sector": "Sector",
        "Secondary Junction ΔLength µm": "ΔLength µm",
        "Secondary Junction Fractional ΔLength": "Fractional ΔLength",
    })
    s["Junction Role"] = "Secondary"

    long = pd.concat([p, s], ignore_index=True)
    long = long[long["Sector"].isin(["Anterior", "Lateral", "Posterior"])].copy()
    long["Domain"] = long["Sector"] + " " + long["Junction Role"]

    # Avoid counting an identical physical junction more than once within the
    # same focal-cell/frame/domain (relevant to unusual higher-order topology).
    long = long.drop_duplicates(
        ["Movie", "Surface", "frame_nb", "Focal Cell Track ID", "Domain", "Junction Track ID"]
    )

    keys = ["Movie", "Surface", "frame_nb", "Focal Cell Track ID", "Domain"]
    long["Is Contracting"] = long["ΔLength µm"].lt(0).astype(int)
    long["Is Elongating"] = long["ΔLength µm"].gt(0).astype(int)
    long["Is No Change"] = long["ΔLength µm"].eq(0).astype(int)
    long["Contraction Magnitude µm"] = (-long["ΔLength µm"]).clip(lower=0)
    long["Contraction Magnitude Squared"] = long["Contraction Magnitude µm"] ** 2

    named_aggs = {
        "N Valid Junctions": ("ΔLength µm", "count"),
        "N Contracting": ("Is Contracting", "sum"),
        "N Elongating": ("Is Elongating", "sum"),
        "N No Change": ("Is No Change", "sum"),
        "Mean ΔLength µm": ("ΔLength µm", "mean"),
        "Median ΔLength µm": ("ΔLength µm", "median"),
        "Total ΔLength µm": ("ΔLength µm", "sum"),
        "Mean Fractional ΔLength": ("Fractional ΔLength", "mean"),
        "Median Fractional ΔLength": ("Fractional ΔLength", "median"),
        "Total Contraction Magnitude µm": ("Contraction Magnitude µm", "sum"),
        "Largest Contraction Magnitude µm": ("Contraction Magnitude µm", "max"),
        "Contraction Magnitude Squared Sum": ("Contraction Magnitude Squared", "sum"),
    }
    for c in movement_cols:
        named_aggs[c] = (c, "first")

    summary = long.groupby(keys, dropna=False, sort=False).agg(**named_aggs).reset_index()
    summary["Fraction Contracting"] = summary["N Contracting"] / summary["N Valid Junctions"]
    summary["Fraction Elongating"] = summary["N Elongating"] / summary["N Valid Junctions"]

    total = summary["Total Contraction Magnitude µm"]
    summary["Largest Junction Contraction Fraction"] = np.where(
        total.gt(0), summary["Largest Contraction Magnitude µm"] / total, np.nan
    )
    summary["Effective N Contracting Junctions"] = np.where(
        total.gt(0) & summary["Contraction Magnitude Squared Sum"].gt(0),
        total ** 2 / summary["Contraction Magnitude Squared Sum"],
        np.nan,
    )

    # Number of strongest contracting junctions required to reach 50% / 80%
    # of the total contraction magnitude in the domain.
    contractions = long[long["Contraction Magnitude µm"].gt(0)].copy()
    if not contractions.empty:
        contractions = contractions.sort_values(
            keys + ["Contraction Magnitude µm"],
            ascending=[True] * len(keys) + [False],
            kind="stable",
        )
        contractions["TotalContract"] = contractions.groupby(keys)[
            "Contraction Magnitude µm"
        ].transform("sum")
        contractions["CumContract"] = contractions.groupby(keys)[
            "Contraction Magnitude µm"
        ].cumsum()
        contractions["CumShare"] = contractions["CumContract"] / contractions["TotalContract"]
        contractions["Contraction Rank"] = contractions.groupby(keys).cumcount() + 1

        n50 = (
            contractions[contractions["CumShare"].ge(0.50)]
            .groupby(keys, sort=False)["Contraction Rank"].min()
            .rename("N Junctions for 50% Contraction")
            .reset_index()
        )
        n80 = (
            contractions[contractions["CumShare"].ge(0.80)]
            .groupby(keys, sort=False)["Contraction Rank"].min()
            .rename("N Junctions for 80% Contraction")
            .reset_index()
        )
        summary = summary.merge(n50, on=keys, how="left").merge(n80, on=keys, how="left")
    else:
        summary["N Junctions for 50% Contraction"] = np.nan
        summary["N Junctions for 80% Contraction"] = np.nan

    summary = summary.drop(columns=["Contraction Magnitude Squared Sum"])
    return summary

# save_csv: Write an analysis output CSV without modifying its scientific values.
def save_csv(df: pd.DataFrame, path: Path):
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False)


# run_dataset: Run CM11 geometry preprocessing for one dataset.
def run_dataset(cell_csv: Path, junction_csv: Path, macrophage_file: Path,
                output_dir: Path, movie: str, surface: str,
                pixels_per_micron: float, minutes_per_frame: float,
                expected_frames: list[int], posterior_x: float | None = None,
                posterior_y: float | None = None) -> dict:
    output_dir.mkdir(parents=True, exist_ok=True)

    cells, axis = build_cells(
        cell_csv, macrophage_file, movie, surface,
        pixels_per_micron, minutes_per_frame, expected_frames, posterior_x, posterior_y
    )
    cells, jraw = add_me_contact_and_percentiles(cells, junction_csv, movie, surface)
    junctions = build_junctions(jraw, cells, axis, pixels_per_micron)
    primary = build_primary(junctions)
    secondary, vertex_incidence = build_secondary(junctions, cells, axis, pixels_per_micron)

    primary_valid = primary[primary["Valid Primary Junction Analysis"]].copy()
    if secondary.empty:
        secondary_valid = secondary.copy()
    else:
        secondary_valid = secondary[secondary["Valid Secondary Junction Analysis"]].copy()

    domain = build_domain_summary(primary_valid, secondary_valid) if not secondary_valid.empty else pd.DataFrame()

    # QC outputs
    ambiguous = junctions[
        junctions["Current Junction Track Count"].gt(1)
        | junctions["Previous Junction Track Count"].gt(1)
    ].copy()

    vertex_qc = (
        vertex_incidence.groupby(["Incident Bond Count", "Vertex Type"], dropna=False)
        .size().rename("Endpoint Row Count").reset_index()
    )

    exclusion = pd.DataFrame([
        ["Cell-frames", "Total", len(cells)],
        ["Cell-frames", "Macrophage", int(cells["Macrophage"].sum())],
        ["Cell-frames", "Border", int(cells["is_border_cell"].sum())],
        ["Cell-frames", "Has M-E Contact", int(cells["Has M-E Contact"].sum())],
        ["Cell-frames", "Eligible Epithelial Cell-Frame", int(cells["Eligible Epithelial Cell-Frame"].sum())],
        ["Junction rows", "Total", len(junctions)],
        ["Junction rows", "Ambiguous current track", int(junctions["Current Junction Track Count"].gt(1).sum())],
        ["Junction rows", "Ambiguous previous track", int(junctions["Previous Junction Track Count"].gt(1).sum())],
        ["Junction rows", "Valid E-E Dynamic Junction", int(junctions["Valid E-E Dynamic Junction"].sum())],
        ["Primary observations", "Total focal-side rows", len(primary)],
        ["Primary observations", "Valid", len(primary_valid)],
        ["Secondary observations", "Total topology rows", len(secondary)],
        ["Secondary observations", "Valid", len(secondary_valid)],
    ], columns=["Level", "Criterion", "Count"])

    axis_df = pd.DataFrame([{
        "Movie": movie, "Surface": surface, **axis,
        "PixelsPerMicron": pixels_per_micron,
        "MicronsPerPixel": 1.0 / pixels_per_micron,
        "MinutesPerFrame": minutes_per_frame,
        "FirstFrame": min(expected_frames),
        "LastFrame": max(expected_frames),
    }])

    save_csv(cells, output_dir / "Cells_Kinematics.csv")
    save_csv(junctions, output_dir / "Junctions_Dynamics.csv")
    save_csv(primary_valid, output_dir / "FocalPrimaryJunctions_Valid.csv")
    save_csv(secondary_valid, output_dir / "FocalSecondaryJunctions_Valid.csv")
    save_csv(domain, output_dir / "FocalCell_DomainSummary.csv")
    save_csv(ambiguous, output_dir / "QC_AmbiguousJunctionTracks.csv")
    save_csv(vertex_qc, output_dir / "QC_VertexTopology.csv")
    save_csv(exclusion, output_dir / "QC_ExclusionSummary.csv")
    save_csv(axis_df, output_dir / "MovementAxis.csv")

    return {
        "axis": axis,
        "cells": len(cells),
        "junctions": len(junctions),
        "primary_valid": len(primary_valid),
        "secondary_valid": len(secondary_valid),
        "domain_rows": len(domain),
    }


# main: Parse command-line arguments and run the geometry pipeline.
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cells", required=True)
    ap.add_argument("--junctions", required=True)
    ap.add_argument("--macrophages", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--movie", required=True)
    ap.add_argument("--surface", required=True)
    ap.add_argument("--pixels-per-micron", type=float, default=4.8177)
    ap.add_argument("--minutes-per-frame", type=float, default=5.0)
    ap.add_argument("--first-frame", type=int, default=0)
    ap.add_argument("--last-frame", type=int, default=12)
    ap.add_argument("--posterior-x", type=float, default=None,
                    help="Optional fixed posterior-axis X component. Supply with --posterior-y.")
    ap.add_argument("--posterior-y", type=float, default=None,
                    help="Optional fixed posterior-axis Y component. Supply with --posterior-x.")
    args = ap.parse_args()

    summary = run_dataset(
        Path(args.cells), Path(args.junctions), Path(args.macrophages),
        Path(args.output), args.movie, args.surface,
        args.pixels_per_micron, args.minutes_per_frame,
        list(range(args.first_frame, args.last_frame + 1)),
        args.posterior_x, args.posterior_y,
    )
    print(summary)


if __name__ == "__main__":
    main()
