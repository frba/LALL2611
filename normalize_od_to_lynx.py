#!/usr/bin/env python3
"""
Parse an EnSight or Growth Profiler OD CSV file (24-well, 96-well, or 384-well),
extract well measurements, and generate a normalized Sample dispense volume CSV
file for a Lynx liquid dispenser.
"""

import argparse
import csv
import re
import sys
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch


WELL_HEADER_RE = re.compile(r"^[A-H](?:1[0-2]|[1-9])$")
DEFAULT_WINDOWS_OUTPUT_DIR = Path(r"W:\INSTRUMENTS\LYNX\LALL2611")
# Costar 200 uL well path length is 0.56 cm vs. standard 1 cm cuvette (OD_real = OD_raw * 1 / 0.56)
DEFAULT_PATH_LENGTH_CM = 0.56
# 96-well measurement plate: all 4 wells per 24-well sample (2x2 block) are diluted 1/10
DEFAULT_DILUTION = 10.0
# EnSight reliable raw OD range after blank subtraction: [0.1, 1.0]
ENSIGHT_MIN_ACCEPTABLE_OD = 0.1
ENSIGHT_MAX_RELIABLE_OD = 1.0
# Broken Lynx dispenser tip(s) to avoid when possible (without exceeding 300 uL/tip)
AVOID_LYNX_TIPS = {"B3"}
PREFERRED_MAX_TIP_VOLUME = 250.0


def get_executable_dir() -> Path:
    """Return the directory containing the frozen .exe or Python script."""
    if getattr(sys, "frozen", False):
        return Path(sys.executable).resolve().parent
    return Path(__file__).resolve().parent


def resolve_default_output_dir() -> Path:
    """Use the Windows Lynx folder if it exists; otherwise fall back to the executable folder."""
    if DEFAULT_WINDOWS_OUTPUT_DIR.is_dir():
        return DEFAULT_WINDOWS_OUTPUT_DIR
    return get_executable_dir()


def parse_gp_od_csv(filepath: str | Path) -> dict:
    """
    Parse a Growth Profiler OD CSV file.

    Extracts plate metadata from the header section, locates the data table header
    starting with 'Time (min)', and finds the last valid data row containing a numeric
    time (in minutes) in the first column and OD measurements for each well.

    :param filepath: Path to the input Growth Profiler OD CSV file.
    :return: Dictionary with metadata, well labels, last time point, and well OD values.
    """
    metadata = {}
    well_columns = []  # List of (column_index, well_label)
    header_found = False
    last_time_min = None
    last_od_values = None

    with open(filepath, mode="r", encoding="utf-8-sig") as f:
        reader = csv.reader(f)
        for row in reader:
            if not row or all(cell.strip() == "" for cell in row):
                continue

            first_col = row[0].strip()

            if not header_found:
                candidate_wells = [
                    (idx, col_name.strip().upper())
                    for idx, col_name in enumerate(row[1:], start=1)
                    if WELL_HEADER_RE.match(col_name.strip().upper())
                ]
                if first_col.lower().startswith("time") and candidate_wells:
                    header_found = True
                    well_columns = candidate_wells
                else:
                    if len(row) >= 2:
                        metadata[first_col] = row[1].strip()
            else:
                # Check if the row starts with a valid numeric time (in minutes)
                try:
                    time_val = float(first_col)
                except ValueError:
                    continue

                # Extract OD values for all detected well columns
                row_ods = []
                valid_row = True
                for col_idx, well_label in well_columns:
                    if col_idx < len(row) and row[col_idx].strip() != "":
                        row_ods.append(row[col_idx].strip())
                    else:
                        valid_row = False
                        break

                if valid_row and row_ods:
                    last_time_min = time_val
                    last_od_values = row_ods

    if not header_found or not well_columns:
        raise ValueError(f"Could not find a valid 'Time (min)' header with well columns in {filepath}")

    if last_od_values is None:
        raise ValueError(f"Could not find any valid data rows with time and OD measurements in {filepath}")

    num_wells = len(well_columns)
    if num_wells not in (24, 96):
        raise ValueError(f"Expected 24 or 96 wells, but found {num_wells} wells in {filepath}")

    # Determine plate dimensions
    if num_wells == 24:
        num_rows, num_columns = 4, 6
    else:
        num_rows, num_columns = 8, 12

    # Determine a clean plate ID from Plate-ID metadata, MTP metadata, or filename
    plate_id = metadata.get("Plate-ID", "").strip()
    if not plate_id:
        mtp_num = metadata.get("MTP", "").strip()
        if mtp_num:
            plate_id = f"MTP{int(mtp_num):02d}" if mtp_num.isdigit() else mtp_num
        else:
            plate_id = Path(filepath).stem.split("_")[0]

    return {
        "plate_id": plate_id,
        "mtp_type": metadata.get("MTP_Type", f"{num_wells}Wells"),
        "num_rows": num_rows,
        "num_columns": num_columns,
        "num_wells": num_wells,
        "well_labels": [w[1] for w in well_columns],
        "last_time_min": last_time_min,
        "wells_growth": last_od_values,
        "metadata": metadata,
    }


def parse_ensight_od_csv(
    filepath: str | Path,
    replicate_tolerance: float = 0.15,
    dilution: float = DEFAULT_DILUTION,
    path_length_cm: float = DEFAULT_PATH_LENGTH_CM,
) -> dict:
    """
    Parse an EnSight CSV export (24-well, 96-well, or 384-well).

    Expected layout:
      - Line 10 (index 9), column 2+: numeric column headers (1, 2, ..., 24)
      - Lines 11-26 (index 10+), column 1: row headers (A, B, ..., P)
      - Lines 11-26 (index 10+), column 2+: measurement values
    """
    with open(filepath, mode="r", encoding="utf-8-sig") as f:
        rows = list(csv.reader(f))

    if len(rows) < 11:
        raise ValueError(f"EnSight file {filepath} has fewer than 11 rows.")

    metadata = {}
    for row in rows[:9]:
        if len(row) >= 2 and row[0].strip():
            metadata[row[0].strip()] = row[1].strip()

    barcode = ""
    if len(rows) >= 8 and rows[6] and rows[6][0].strip().lower() == "barcode" and rows[7]:
        barcode = rows[7][0].strip()
        metadata["Barcode"] = barcode

    header_row = rows[9]
    col_headers = [
        (idx, cell.strip())
        for idx, cell in enumerate(header_row[1:], start=1)
        if cell.strip().isdigit()
    ]
    if not col_headers:
        raise ValueError(f"Could not find column headers on line 10 in {filepath}")

    well_labels = []
    wells_growth = []
    num_rows = 0

    for row in rows[10:26]:
        if not row or not row[0].strip():
            break
        row_label = row[0].strip().upper()
        if not re.match(r"^[A-P]$", row_label):
            break
        num_rows += 1
        for col_idx, col_num in col_headers:
            val = row[col_idx].strip() if col_idx < len(row) else ""
            well_labels.append(f"{row_label}{col_num}")
            wells_growth.append(val)

    num_columns = len(col_headers)
    num_wells = len(well_labels)
    if num_wells not in (24, 96, 384):
        raise ValueError(f"Expected 24, 96, or 384 wells, but found {num_wells} wells in {filepath}")

    raw_id = barcode or metadata.get("Protocol Name", "").strip() or Path(filepath).stem.split("_")[0]
    plate_id = re.sub(r"[^A-Za-z0-9.-]+", "-", raw_id).strip("-")

    parsed = {
        "plate_id": plate_id,
        "mtp_type": f"{num_wells}Wells",
        "num_rows": num_rows,
        "num_columns": num_columns,
        "num_wells": num_wells,
        "well_labels": well_labels,
        "last_time_min": None,
        "wells_growth": wells_growth,
        "metadata": metadata,
    }
    if num_wells == 96:
        return convert_96_to_24(
            parsed,
            replicate_tolerance=replicate_tolerance,
            dilution=dilution,
            path_length_cm=path_length_cm,
        )
    return parsed


def _average_blank(values: list[str]) -> float:
    """Compute the average of non-empty blank wells (returns 0.0 if all are empty)."""
    nums = [float(str(s).strip()) for s in values if str(s).strip() != ""]
    return sum(nums) / len(nums) if nums else 0.0


def convert_96_to_24(
    parsed: dict,
    replicate_tolerance: float = 0.15,
    dilution: float = DEFAULT_DILUTION,
    path_length_cm: float = DEFAULT_PATH_LENGTH_CM,
) -> dict:
    """
    Map a 96-well EnSight measurement plate (3 replicates per sample at 1/10 dilution)
    back to its 24-well source plate (A1..D6).

    - Uses 3 wells per 24-well sample (ignoring bottom-left well of each 2x2 block,
      e.g., B1, B3, B5... to avoid broken B3):
        * Sample 1 (A1): A1, A2, B2
        * Sample 2 (A2): A3, A4, B4
        * Sample 3 (A3): A5, A6, B6  ...and so on.
    - Blank is the average of A11, A12, B12 and is subtracted from all sample readings.
    - Column 6 (A6 blank + B6-D6) is always ignored (0.00 uL dispense).
    - For each of the 20 sample wells (A1-D5):
        1. Subtract blank (clamped at >= 0.0).
        2. Check that all 3 readings are inside EnSight's reliable range [0.1, 1.0].
        3. Check that all 3 readings are within `replicate_tolerance` (15%) of their average.
        4. Multiply average by dilution factor (10) and (1 / path_length_cm) (1 / 0.56).
    """
    wells_96 = parsed["wells_growth"]
    od_factor = 1.0 / path_length_cm if path_length_cm > 0 else 1.0
    dil_label = f"1/{int(dilution)}" if dilution == int(dilution) else f"1/{dilution:g}"

    # Blank average from A11, A12, B12 (same 3-well pattern, ignoring B11)
    blank = _average_blank([wells_96[10], wells_96[11], wells_96[12 + 11]])

    well_labels_24 = []
    wells_24 = []
    selected_sources = []
    duplicate_errors = []
    out_of_range_warnings = []

    for r in range(4):
        row_top_label = chr(65 + r * 2)
        row_bot_label = chr(65 + r * 2 + 1)
        row_24_label = chr(65 + r)
        for c in range(6):
            well_24 = f"{row_24_label}{c + 1}"
            well_labels_24.append(well_24)

            # Column 6: A6 is blank (A11/A12/B12), B6-D6 are empty/noise — always ignore
            if c == 5:
                wells_24.append("")
                selected_sources.append("BLANK" if well_24 == "A6" else "-")
                continue

            col1, col2 = c * 2, c * 2 + 1
            coords = [
                f"{row_top_label}{col1 + 1}",
                f"{row_top_label}{col2 + 1}",
                f"{row_bot_label}{col2 + 1}",
            ]
            raw_strs = [
                str(wells_96[(r * 2) * 12 + col1]).strip(),
                str(wells_96[(r * 2) * 12 + col2]).strip(),
                str(wells_96[(r * 2 + 1) * 12 + col2]).strip(),
            ]

            present_vals = [max(0.0, float(s) - blank) for s in raw_strs if s != ""]
            if not present_vals:
                wells_24.append("")
                selected_sources.append("-")
                continue

            if len(present_vals) < 3:
                avg_raw = sum(present_vals) / len(present_vals)
                wells_24.append(str(avg_raw * dilution * od_factor))
                selected_sources.append(f"{dil_label}*")
                missing_coords = [coord for coord, s in zip(coords, raw_strs) if s == ""]
                duplicate_errors.append({
                    "well_24": well_24,
                    "error_type": "missing",
                    "coords": coords,
                    "values": [s if s != "" else "EMPTY" for s in raw_strs],
                    "avg": None,
                    "pct_diff": None,
                    "source": dil_label,
                    "reason": f"[{dil_label}] Missing replicate(s): {', '.join(missing_coords)}",
                })
                continue

            avg_raw = sum(present_vals) / 3.0
            od_1cm = avg_raw * dilution * od_factor
            wells_24.append(str(od_1cm))

            in_range = all(
                ENSIGHT_MIN_ACCEPTABLE_OD <= v <= ENSIGHT_MAX_RELIABLE_OD
                for v in present_vals
            )
            max_dev = max(abs(v - avg_raw) for v in present_vals)
            pct_diff = (max_dev / abs(avg_raw)) if avg_raw != 0 else (1.0 if max_dev > 0 else 0.0)

            if not in_range:
                selected_sources.append(f"{dil_label}*")
                out_of_range_warnings.append(f"{well_24} ({dil_label} min={min(present_vals):.2f}, max={max(present_vals):.2f})")
                duplicate_errors.append({
                    "well_24": well_24,
                    "error_type": "out_of_range",
                    "coords": coords,
                    "values": present_vals,
                    "avg": avg_raw,
                    "pct_diff": pct_diff,
                    "source": "out_of_range",
                    "reason": (
                        f"[{dil_label}] Reading(s) outside [{ENSIGHT_MIN_ACCEPTABLE_OD:g}, {ENSIGHT_MAX_RELIABLE_OD:g}] "
                        f"({', '.join(f'{c_id}={v:.2f}' for c_id, v in zip(coords, present_vals))})"
                    ),
                })
            elif pct_diff > replicate_tolerance:
                selected_sources.append(dil_label)
                duplicate_errors.append({
                    "well_24": well_24,
                    "error_type": "replicate",
                    "coords": coords,
                    "values": present_vals,
                    "avg": avg_raw,
                    "pct_diff": pct_diff,
                    "source": dil_label,
                    "reason": (
                        f"[{dil_label}] Replicates ({', '.join(f'{c_id}={v:.2f}' for c_id, v in zip(coords, present_vals))}) "
                        f"| Avg: {avg_raw:.3f} | Diff: ±{pct_diff * 100:.1f}% (limit: {replicate_tolerance * 100:.1f}%)"
                    ),
                })
            else:
                selected_sources.append(dil_label)

    return {
        **parsed,
        "mtp_type": f"24Wells (from 96Wells {dil_label} x3)",
        "num_rows": 4,
        "num_columns": 6,
        "num_wells": 24,
        "well_labels": well_labels_24,
        "wells_growth": wells_24,
        "selected_sources": selected_sources,
        "blank": blank,
        "path_length_applied": True,
        "has_duplicates": True,
        "duplicate_errors": duplicate_errors,
        "out_of_range_warnings": out_of_range_warnings,
    }


def format_plate_error_visualization(parsed: dict, replicate_tolerance: float = 0.15) -> str:
    """Render an ASCII plate layout visualization highlighting wells with replicate OD errors."""
    errors = parsed.get("duplicate_errors", [])
    error_map = {err["well_24"]: err for err in errors}
    wells_growth = parsed["wells_growth"]
    tol_pct = replicate_tolerance * 100.0

    lines = [
        "=" * 72,
        f"ERROR: OD validation failed (>{tol_pct:.1f}% diff or outside [0.1, 1.0] range)!",
        "=" * 72,
        "",
        f"24-Well Plate Layout ([!ERR!] = >{tol_pct:.1f}% diff, [!OOR!] = out of [0.1, 1.0], [ OK ] = valid, [ -- ] = empty):",
        "         " + "        ".join(str(c) for c in range(1, 7)),
    ]

    for r in range(4):
        row_label = chr(65 + r)
        cells = []
        for c in range(6):
            well = f"{row_label}{c + 1}"
            val = str(wells_growth[r * 6 + c]).strip()
            if well in error_map:
                tag = "[!OOR!]" if error_map[well].get("error_type") == "out_of_range" else "[!ERR!]"
                cells.append(tag)
            elif val == "":
                cells.append("[ -- ] ")
            else:
                cells.append("[ OK ] ")
        lines.append(f"  {row_label}   " + "  ".join(cells))

    lines.append("")
    lines.append("Flagged Wells:")
    for err in errors:
        lines.append(f"  - 24-well {err['well_24']} | {err['reason']}")
    lines.append("=" * 72)
    return "\n".join(lines)


def show_plate_error_plot(
    parsed: dict,
    input_csv: str | Path,
    replicate_tolerance: float = 0.15,
    save_path: str | Path | None = None,
) -> None:
    """
    Display a matplotlib 24-well plate layout popup highlighting wells whose
    duplicate OD measurements exceed replicate_tolerance (default 15%).
    """
    errors = parsed.get("duplicate_errors", [])
    error_map = {err["well_24"]: err for err in errors}
    wells_growth = parsed["wells_growth"]
    tol_pct = replicate_tolerance * 100.0

    fig, ax = plt.subplots(figsize=(10.5, 6.8))
    fig.patch.set_facecolor("#FFFFFF")
    ax.set_facecolor("#F8F9FA")

    num_rows, num_cols = 4, 6

    # Outer plate frame
    plate_frame = FancyBboxPatch(
        (-0.55, -0.55),
        num_cols + 0.1,
        num_rows + 0.1,
        boxstyle="round,pad=0.05,rounding_size=0.15",
        linewidth=1.5,
        edgecolor="#7F8C8D",
        facecolor="#FFFFFF",
    )
    ax.add_patch(plate_frame)

    for r in range(num_rows):
        row_label = chr(65 + r)
        y = (num_rows - 1) - r
        for c in range(num_cols):
            well = f"{row_label}{c + 1}"
            val_str = str(wells_growth[r * num_cols + c]).strip()

            if well in error_map:
                err = error_map[well]
                vals = err.get("values", [])
                if err.get("error_type") == "out_of_range":
                    facecolor = "#E67E22"
                    edgecolor = "#A04000"
                    text_color = "#FFFFFF"
                    detail = (
                        f"min: {min(vals):.2f} | max: {max(vals):.2f}\n"
                        f"OUT OF RANGE [0.1-1.0]"
                    )
                elif err.get("error_type") == "missing":
                    facecolor = "#E74C3C"
                    edgecolor = "#922B21"
                    text_color = "#FFFFFF"
                    detail = "MISSING REPLICATE(S)"
                else:
                    facecolor = "#E74C3C"
                    edgecolor = "#922B21"
                    text_color = "#FFFFFF"
                    vals_str = ", ".join(f"{v:.2f}" for v in vals)
                    detail = (
                        f"{vals_str}\n"
                        f"Avg: {err['avg']:.2f} (±{err['pct_diff'] * 100:.1f}%)"
                    )
                label_text = f"{well}\n{detail}"
                fontsize = 7.0
            elif val_str == "":
                facecolor = "#EBF5FB" if well == "A6" else "#F2F3F4"
                edgecolor = "#85C1E9" if well == "A6" else "#BDC3C7"
                text_color = "#2874A6" if well == "A6" else "#7F8C8D"
                label_text = f"{well}\nBLANK" if well == "A6" else f"{well}\n--"
                fontsize = 8.5 if well == "A6" else 9
            else:
                facecolor = "#D5F5E3"
                edgecolor = "#1E8449"
                text_color = "#145A32"
                label_text = f"{well}\nAvg: {float(val_str):.2f}"
                fontsize = 8.5

            box = FancyBboxPatch(
                (c - 0.43, y - 0.40),
                0.86,
                0.80,
                boxstyle="round,pad=0.02,rounding_size=0.12",
                linewidth=1.8 if well in error_map else 1.2,
                edgecolor=edgecolor,
                facecolor=facecolor,
            )
            ax.add_patch(box)
            ax.text(
                c,
                y,
                label_text,
                ha="center",
                va="center",
                color=text_color,
                fontsize=fontsize,
                fontweight="bold" if well in error_map else "normal",
                linespacing=1.25,
            )

    ax.set_xlim(-0.7, num_cols - 0.3)
    ax.set_ylim(-0.7, num_rows - 0.3)
    ax.set_xticks(range(num_cols))
    ax.set_xticklabels([str(c + 1) for c in range(num_cols)], fontsize=11, fontweight="bold")
    ax.xaxis.tick_top()
    ax.set_yticks(range(num_rows))
    ax.set_yticklabels([chr(65 + (num_rows - 1 - r)) for r in range(num_rows)], fontsize=11, fontweight="bold")
    ax.tick_params(length=0, pad=8)
    for spine in ax.spines.values():
        spine.set_visible(False)

    flagged_list = ", ".join(err["well_24"] for err in errors)
    ax.set_title(
        f"OD Validation Error (>{tol_pct:.0f}% diff or outside [0.1, 1.0] range)\n"
        f"File: {Path(input_csv).name}  |  Flagged 24-well(s): {flagged_list}",
        fontsize=11.5,
        fontweight="bold",
        color="#922B21",
        pad=24,
    )

    legend_handles = [
        FancyBboxPatch((0, 0), 1, 1, facecolor="#E74C3C", edgecolor="#922B21", label=f"Replicate/Dilution Error (>{tol_pct:.0f}%)"),
        FancyBboxPatch((0, 0), 1, 1, facecolor="#E67E22", edgecolor="#A04000", label="Out of Range ([0.1, 1.0])"),
        FancyBboxPatch((0, 0), 1, 1, facecolor="#D5F5E3", edgecolor="#1E8449", label="Valid"),
        FancyBboxPatch((0, 0), 1, 1, facecolor="#EBF5FB", edgecolor="#85C1E9", label="Blank"),
        FancyBboxPatch((0, 0), 1, 1, facecolor="#F2F3F4", edgecolor="#BDC3C7", label="Empty"),
    ]
    ax.legend(handles=legend_handles, loc="lower center", bbox_to_anchor=(0.5, -0.11), ncol=5, frameon=False, fontsize=9)

    if fig.canvas.manager is not None:
        fig.canvas.manager.set_window_title(f"OD Replicate Error - {Path(input_csv).name}")

    plt.tight_layout()
    if save_path is not None:
        fig.savefig(save_path, dpi=150, bbox_inches="tight")
        plt.close(fig)
    else:
        plt.show()


def parse_od_csv(
    filepath: str | Path,
    replicate_tolerance: float = 0.15,
    path_length_cm: float = DEFAULT_PATH_LENGTH_CM,
) -> dict:
    """Auto-detect EnSight vs Growth Profiler CSV format and parse well measurements."""
    with open(filepath, mode="r", encoding="utf-8-sig") as f:
        first_line = f.readline().strip().lower()

    if first_line.startswith("ensight"):
        return parse_ensight_od_csv(
            filepath,
            replicate_tolerance=replicate_tolerance,
            path_length_cm=path_length_cm,
        )
    return parse_gp_od_csv(filepath)


def compute_auto_target_volume(
    wells_growth: list[str | float],
    target_od: float,
    max_dispense_volume: float = 300.0,
    path_length_cm: float = DEFAULT_PATH_LENGTH_CM,
) -> float:
    """
    Automatically compute target_volume so that every well on the plate can achieve
    the same normalized cell count without exceeding max_dispense_volume.

    Applies path-length correction (1 / path_length_cm) before computing min OD.
    If target_od <= min_positive_od, target_volume = max_dispense_volume (so final OD = target_od).
    If target_od > min_positive_od, target_volume is scaled to max_dispense_volume * (min_positive_od / target_od)
    so the lowest-OD well receives max_dispense_volume and all other wells match its cell count.
    """
    od_factor = 1.0 / path_length_cm if path_length_cm > 0 else 1.0
    positive_ods = []
    for od in wells_growth:
        try:
            val = float(od) * od_factor
            if val > 0:
                positive_ods.append(val)
        except ValueError:
            continue

    if not positive_ods or target_od <= 0:
        return max_dispense_volume

    min_od = min(positive_ods)
    return min(max_dispense_volume, max_dispense_volume * (min_od / target_od))


def calculate_lynx_volumes(
    wells_growth: list[str | float],
    target_od: float = 1.0,
    target_volume: float | None = 1000.0,
    min_dispense_volume: float = 10.0,
    max_dispense_volume: float = 1200.0,
    path_length_cm: float = DEFAULT_PATH_LENGTH_CM,
) -> tuple[list[float], float]:
    """
    Calculate sample dispense volumes for each well to normalize to target_od,
    clamping sample volumes between min_dispense_volume and max_dispense_volume.
    If target_volume is None, it is calculated automatically from the plate's minimum OD.

    Formula:
        od_real       = od_raw * (1 / path_length_cm)
        sample_volume = (target_volume / od_real) * target_od
        sample_volume = clamp(sample_volume, min_dispense_volume, max_dispense_volume)
    """
    if target_volume is None:
        target_volume = compute_auto_target_volume(
            wells_growth=wells_growth,
            target_od=target_od,
            max_dispense_volume=max_dispense_volume,
            path_length_cm=path_length_cm,
        )

    od_factor = 1.0 / path_length_cm if path_length_cm > 0 else 1.0
    dispense_volumes_sample = []

    for od in wells_growth:
        if str(od).strip() == "":
            dispense_volumes_sample.append(0.0)
            continue
        try:
            od_value = float(od) * od_factor
            if od_value <= 0:
                sample_volume = 0.0
            else:
                sample_volume = (target_volume / od_value) * target_od
                sample_volume = max(min(sample_volume, max_dispense_volume), min_dispense_volume)

            dispense_volumes_sample.append(sample_volume)
        except ValueError:
            dispense_volumes_sample.append(0.0)

    return dispense_volumes_sample, target_volume


def split_volume_across_4_tips(
    total_vol: float,
    min_tip_volume: float = 10.0,
    max_tip_volume: float = 300.0,
    avoid_tip_indices: tuple[int, ...] = (),
) -> tuple[float, float, float, float]:
    """
    Split a 24-well total volume across its 4 corresponding tips in a 96-well head
    (top-left, top-right, bottom-left, bottom-right; e.g. A1, A2, B1, B2 for 24-well A1),
    respecting min_tip_volume and max_tip_volume.

    When `avoid_tip_indices` is set (e.g. `(2,)` to avoid B3 in well A2):
      - If total_vol fits in the remaining working tips without exceeding max_tip_volume
        (300 uL/tip, i.e. <= 900 uL across 3 tips), distributes only across those working
        tips and sets the avoided tip to 0.00 uL.
      - Otherwise (> 900 uL, up to 1200 uL = 4 x 300 uL max), falls back to all 4 tips
        so no tip exceeds max_tip_volume (300 uL/tip), keeping the avoided tip's volume
        in the CSV for manual addition.
    """
    total_vol = max(0.0, min(total_vol, 4.0 * max_tip_volume))
    if total_vol <= 0.0:
        return (0.0, 0.0, 0.0, 0.0)

    working = [i for i in range(4) if i not in avoid_tip_indices]
    if working and total_vol <= len(working) * max_tip_volume:
        active_pool = working
    else:
        active_pool = [0, 1, 2, 3]

    if min_tip_volume > 0:
        num_tips = max(1, min(len(active_pool), int(total_vol // min_tip_volume)))
    else:
        num_tips = len(active_pool)

    total_cents = round(total_vol * 100)
    base_cents, remainder = divmod(total_cents, num_tips)
    result = [0.0, 0.0, 0.0, 0.0]
    for i, tip_idx in enumerate(active_pool[:num_tips]):
        result[tip_idx] = (base_cents + (1 if i < remainder else 0)) / 100.0
    return (result[0], result[1], result[2], result[3])


def build_lynx_grid(
    volumes: list[float],
    num_wells: int,
    min_tip_volume: float = 10.0,
    max_tip_volume: float = 300.0,
    avoid_tips: set[str] | None = None,
) -> list[list[str]]:
    """
    Format well volumes into the Lynx CSV grid format:
      - `VI;12;8` for 24-well plates dispensed with a 96-well head (each 24-well
        position maps to its 2x2 block of 4 tips, e.g. A1 -> A1, A2, B1, B2)
      - `VI;12;8` for 96-well (A1..H12)
      - `VI;24;16` for 384-well (A1..P24)
    """
    if avoid_tips is None:
        avoid_tips = AVOID_LYNX_TIPS

    if num_wells == 384:
        lynx_rows, lynx_cols = 16, 24
    else:
        lynx_rows, lynx_cols = 8, 12

    header = [f"VI;{lynx_cols};{lynx_rows}"] + [str(i) for i in range(1, lynx_cols + 1)]
    grid = [header]

    if num_wells == 24:
        grid_vals = [[0.0 for _ in range(12)] for _ in range(8)]
        for r in range(4):
            for c in range(6):
                block_coords = [
                    f"{chr(65 + 2 * r)}{2 * c + 1}",
                    f"{chr(65 + 2 * r)}{2 * c + 2}",
                    f"{chr(65 + 2 * r + 1)}{2 * c + 1}",
                    f"{chr(65 + 2 * r + 1)}{2 * c + 2}",
                ]
                avoid_indices = tuple(i for i, coord in enumerate(block_coords) if coord in avoid_tips)
                t0, t1, t2, t3 = split_volume_across_4_tips(
                    volumes[r * 6 + c],
                    min_tip_volume=min_tip_volume,
                    max_tip_volume=max_tip_volume,
                    avoid_tip_indices=avoid_indices,
                )
                grid_vals[2 * r][2 * c] = t0
                grid_vals[2 * r][2 * c + 1] = t1
                grid_vals[2 * r + 1][2 * c] = t2
                grid_vals[2 * r + 1][2 * c + 1] = t3

        for row_index in range(8):
            row_label = chr(65 + row_index)
            grid.append([row_label] + [f"{v:.2f}" for v in grid_vals[row_index]])
        return grid

    for row_index in range(lynx_rows):
        row_label = chr(65 + row_index)
        row_data = [row_label]
        for col in range(lynx_cols):
            vol = volumes[row_index * lynx_cols + col]
            row_data.append(f"{vol:.2f}")
        grid.append(row_data)

    return grid


def create_lynx_csvs(
    input_csv: str | Path,
    output_dir: str | Path | None = None,
    target_od: float = 1.0,
    target_volume: float | None = 1000.0,
    min_dispense_volume: float = 10.0,
    max_dispense_volume: float = 1200.0,
    final_plate_volume: float = 1000.0,
    path_length_cm: float = DEFAULT_PATH_LENGTH_CM,
    replicate_tolerance: float = 0.15,
    ignore_replicate_errors: bool = False,
) -> dict:
    """
    End-to-end processing of an OD CSV file into Lynx Sample and Saline CSV files.
    """
    parsed = parse_od_csv(
        input_csv,
        replicate_tolerance=replicate_tolerance,
        path_length_cm=path_length_cm,
    )
    duplicate_errors = parsed.get("duplicate_errors", [])
    if duplicate_errors and not ignore_replicate_errors:
        return {
            "parsed": parsed,
            "target_volume": target_volume,
            "final_plate_volume": final_plate_volume,
            "sample_volumes": [],
            "saline_volumes": [],
            "sample_csv": None,
            "saline_csv": None,
            "od_csv": None,
            "duplicate_errors": duplicate_errors,
        }

    num_wells = parsed["num_wells"]
    wells_growth = parsed["wells_growth"]
    calc_path_length = 1.0 if parsed.get("path_length_applied") else path_length_cm

    sample_vols, used_target_volume = calculate_lynx_volumes(
        wells_growth=wells_growth,
        target_od=target_od,
        target_volume=target_volume,
        min_dispense_volume=min_dispense_volume,
        max_dispense_volume=max_dispense_volume,
        path_length_cm=calc_path_length,
    )
    saline_vols = [max(0.0, final_plate_volume - s_vol) if s_vol > 0 else 0.0 for s_vol in sample_vols]

    if output_dir is None:
        output_dir = resolve_default_output_dir()
    else:
        output_dir = Path(output_dir)
        output_dir.mkdir(parents=True, exist_ok=True)

    original_name = Path(input_csv).name
    output_filename_sample = f"Sample_{original_name}"
    output_filename_saline = f"Saline_{original_name}"
    output_filename_od = f"OD_{original_name}"
    output_filepath_sample = output_dir / output_filename_sample
    output_filepath_saline = output_dir / output_filename_saline
    output_filepath_od = output_dir / output_filename_od

    max_tip_volume = max_dispense_volume / 4.0 if num_wells == 24 else max_dispense_volume
    lynx_data_sample = build_lynx_grid(
        sample_vols,
        num_wells,
        min_tip_volume=min_dispense_volume,
        max_tip_volume=max_tip_volume,
    )
    lynx_data_saline = build_lynx_grid(
        saline_vols,
        num_wells,
        min_tip_volume=min_dispense_volume,
        max_tip_volume=max_tip_volume,
    )

    with open(output_filepath_sample, mode="w", newline="") as file:
        writer = csv.writer(file)
        writer.writerows(lynx_data_sample)

    with open(output_filepath_saline, mode="w", newline="") as file:
        writer = csv.writer(file)
        writer.writerows(lynx_data_saline)

    od_scale = 1.0 if parsed.get("path_length_applied") else (1.0 / path_length_cm if path_length_cm > 0 else 1.0)
    with open(output_filepath_od, mode="w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["Well", "OD_1cm", "Sample_uL", "Saline_uL", "Final_OD"])
        for well, od_str, s_vol, sal_vol in zip(
            parsed["well_labels"],
            wells_growth,
            sample_vols,
            saline_vols,
        ):
            if str(od_str).strip() == "":
                writer.writerow([well, "", f"{s_vol:.2f}", f"{sal_vol:.2f}", "0.000"])
            else:
                od_1cm = float(od_str) * od_scale
                final_od = (od_1cm * s_vol / used_target_volume) if used_target_volume > 0 else 0.0
                writer.writerow([well, f"{od_1cm:.3f}", f"{s_vol:.2f}", f"{sal_vol:.2f}", f"{final_od:.3f}"])

    manual_dispense_warnings = []
    if num_wells == 24:
        for tip_label in sorted(AVOID_LYNX_TIPS):
            r_idx = ord(tip_label[0]) - 65 + 1  # +1 for header row
            c_idx = int(tip_label[1:])          # col 1..12 matches CSV index 1..12
            well_24 = f"{chr(65 + (r_idx - 1) // 2)}{(c_idx - 1) // 2 + 1}"
            s_tip = float(lynx_data_sample[r_idx][c_idx])
            sal_tip = float(lynx_data_saline[r_idx][c_idx])
            if s_tip > 0:
                manual_dispense_warnings.append(f"Sample {tip_label} ({s_tip:.2f} µL -> add manually to 24-well {well_24})")
            if sal_tip > 0:
                manual_dispense_warnings.append(f"Saline {tip_label} ({sal_tip:.2f} µL -> add manually to 24-well {well_24})")

    return {
        "parsed": parsed,
        "target_volume": used_target_volume,
        "final_plate_volume": final_plate_volume,
        "sample_volumes": sample_vols,
        "saline_volumes": saline_vols,
        "sample_csv": output_filepath_sample,
        "saline_csv": output_filepath_saline,
        "od_csv": output_filepath_od,
        "duplicate_errors": duplicate_errors,
        "manual_dispense_warnings": manual_dispense_warnings,
    }


def main():
    parser = argparse.ArgumentParser(
        description="Normalize last-row OD measurements from a 24- or 96-well Growth Profiler CSV and generate Lynx dispenser CSV files."
    )
    parser.add_argument(
        "input_csv",
        help="Path to the input Growth Profiler OD CSV file.",
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        default=None,
        help="Directory to save the generated Lynx CSV file (default: W:\\INSTRUMENTS\\LYNX\\LALL2611 if found, else executable folder).",
    )
    parser.add_argument(
        "--target-od",
        type=float,
        default=1.0,
        help="Target OD after resuspension (default: 1.0).",
    )
    parser.add_argument(
        "--resuspension-volume",
        "--target-volume",
        dest="target_volume",
        type=float,
        default=None,
        help="Target volume in µL used to reach --target-od (default: matches --final-volume = 1000.0 µL).",
    )
    parser.add_argument(
        "--auto-volume",
        action="store_true",
        help="Automatically calculate resuspension volume so all wells fit within --max-volume.",
    )
    parser.add_argument(
        "--min-volume",
        type=float,
        default=10.0,
        help="Minimum dispense volume in µL (default: 10.0).",
    )
    parser.add_argument(
        "--max-volume",
        type=float,
        default=1200.0,
        help="Maximum total dispense volume per well in µL (default: 1200.0 = 4 x 300 µL tips for 24-well).",
    )
    parser.add_argument(
        "--final-volume",
        type=float,
        default=1000.0,
        help="Total final volume per well (sample + saline) in µL (default: 1000.0).",
    )
    parser.add_argument(
        "--path-length",
        type=float,
        default=DEFAULT_PATH_LENGTH_CM,
        help="Optical path length in cm for well-to-1cm-cuvette OD correction (default: 0.56 for Costar 200 µL).",
    )
    parser.add_argument(
        "--replicate-tolerance",
        type=float,
        default=0.15,
        help="Maximum allowed relative deviation of replicate OD readings from their average (default: 0.15 = 15%%).",
    )
    parser.add_argument(
        "--ignore-replicate-errors",
        action="store_true",
        help="Generate Lynx CSVs even if duplicate OD measurements exceed --replicate-tolerance.",
    )
    parser.add_argument(
        "--no-plot",
        action="store_true",
        help="Suppress the matplotlib popup window on replicate OD errors.",
    )

    args = parser.parse_args()
    requested_volume = None if args.auto_volume else (args.target_volume if args.target_volume is not None else args.final_volume)

    result = create_lynx_csvs(
        input_csv=args.input_csv,
        output_dir=args.output_dir,
        target_od=args.target_od,
        target_volume=requested_volume,
        min_dispense_volume=args.min_volume,
        max_dispense_volume=args.max_volume,
        final_plate_volume=args.final_volume,
        path_length_cm=args.path_length,
        replicate_tolerance=args.replicate_tolerance,
        ignore_replicate_errors=args.ignore_replicate_errors,
    )

    parsed = result["parsed"]
    duplicate_errors = result.get("duplicate_errors", [])
    if duplicate_errors:
        print(format_plate_error_visualization(parsed, replicate_tolerance=args.replicate_tolerance))
        if not args.no_plot:
            show_plate_error_plot(parsed, input_csv=args.input_csv, replicate_tolerance=args.replicate_tolerance)
        if not args.ignore_replicate_errors:
            print("Aborting: Lynx CSV files were NOT created. Re-run with --ignore-replicate-errors to override.")
            sys.exit(1)
    resuspension_vol = result["target_volume"]
    od_factor = 1.0 / args.path_length if args.path_length > 0 else 1.0
    display_od_factor = 1.0 if parsed.get("path_length_applied") else od_factor
    vol_mode = "auto" if args.auto_volume else "manual"
    print(f"Input File          : {args.input_csv}")
    print(f"Plate ID / Type     : {parsed['plate_id']} ({parsed['num_wells']}-well plate, {parsed['num_rows']}x{parsed['num_columns']})")
    if parsed["last_time_min"] is not None:
        print(f"Last Time (min)     : {parsed['last_time_min']} min")
    elif "Measurement Date" in parsed["metadata"]:
        print(f"Measurement Date    : {parsed['metadata']['Measurement Date']}")
    print(f"Target OD           : {args.target_od} | Path Length: {args.path_length} cm (OD factor: {od_factor:.4f}x)")
    if "blank" in parsed:
        print(f"Blank Subtracted    : 1/10 (A11/A12/B12) = {parsed['blank']:.3f}")
    print(f"Resuspension Volume : {resuspension_vol:.2f} µL ({vol_mode}) | Final Plate Volume: {args.final_volume:.2f} µL | Min: {args.min_volume:.2f} µL, Max: {args.max_volume:.2f} µL")
    print("-" * 80)
    print(f"{'Well':<6} {'Source':<10} {'OD (1cm)':>10} {'Sample (µL)':>15} {'Saline (µL)':>15} {'Final OD':>12}")
    print("-" * 80)
    clamped_wells = []
    sources = parsed.get("selected_sources", ["-"] * len(parsed["well_labels"]))
    for well, src, od, s_vol, sal_vol in zip(
        parsed["well_labels"],
        sources,
        parsed["wells_growth"],
        result["sample_volumes"],
        result["saline_volumes"],
    ):
        if str(od).strip() == "":
            print(f"{well:<6} {src:<10} {'-':>10} {s_vol:>15.2f} {sal_vol:>15.2f} {0.0:>12.3f}")
            continue
        od_val = float(od) * display_od_factor
        raw_vol = (resuspension_vol / od_val) * args.target_od if od_val > 0 else 0.0
        if od_val > 0 and raw_vol < args.min_volume:
            clamped_wells.append(f"{well} (min {args.min_volume:.0f} µL)")
        elif od_val > 0 and raw_vol > args.max_volume:
            clamped_wells.append(f"{well} (max {args.max_volume:.0f} µL)")
        final_od = (od_val * s_vol / resuspension_vol) if resuspension_vol > 0 else 0.0
        print(f"{well:<6} {src:<10} {od_val:>10.3f} {s_vol:>15.2f} {sal_vol:>15.2f} {final_od:>12.3f}")
    print("-" * 80)
    if parsed.get("out_of_range_warnings"):
        print(f"Warning: raw OD outside EnSight [0.1, 1.0] range (*): {', '.join(parsed['out_of_range_warnings'])}")
    if clamped_wells:
        print(f"Warning: clamped to dispense limits on: {', '.join(clamped_wells)}")
    if result.get("manual_dispense_warnings"):
        print(f"Warning: broken tip could not be avoided (add manually): {'; '.join(result['manual_dispense_warnings'])}")
    print(f"Lynx Sample CSV created at: {result['sample_csv']}")
    print(f"Lynx Saline CSV created at: {result['saline_csv']}")
    print(f"OD Summary CSV created at : {result['od_csv']}")
    sys.exit(0)


if __name__ == "__main__":
    main()
