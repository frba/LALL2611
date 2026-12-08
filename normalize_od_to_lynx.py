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


WELL_HEADER_RE = re.compile(r"^[A-H](?:1[0-2]|[1-9])$")
DEFAULT_WINDOWS_OUTPUT_DIR = Path(r"W:\INSTRUMENTS\LYNX\LALL2611")
# Costar 200 uL well path length is 0.55 cm vs. standard 1 cm cuvette (OD_real = OD_raw * 1 / 0.55)
DEFAULT_PATH_LENGTH_CM = 0.55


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


def parse_ensight_od_csv(filepath: str | Path) -> dict:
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
    if num_wells == 96 and is_24_in_96_layout(wells_growth):
        return convert_96_to_24(parsed)
    return parsed


def is_24_in_96_layout(wells_growth: list[str | float]) -> bool:
    """Return True if a 96-well plate only has data in the 24-well mapped positions (A1, A3..G11)."""
    if len(wells_growth) != 96:
        return False
    has_24_data = False
    for r in range(8):
        for c in range(12):
            val = str(wells_growth[r * 12 + c]).strip()
            if r % 2 == 0 and c % 2 == 0:
                if val != "":
                    has_24_data = True
            elif val != "":
                return False
    return has_24_data


def convert_96_to_24(parsed: dict) -> dict:
    """
    Map a 96-well measurement plate (with samples at A1, A3..A11, C1..G11)
    back to its 24-well source plate (A1..D6).
    """
    wells_96 = parsed["wells_growth"]
    well_labels_24 = [f"{chr(65 + r)}{c + 1}" for r in range(4) for c in range(6)]
    wells_24 = [wells_96[(r * 2) * 12 + (c * 2)] for r in range(4) for c in range(6)]
    return {
        **parsed,
        "mtp_type": "24Wells (from 96Wells)",
        "num_rows": 4,
        "num_columns": 6,
        "num_wells": 24,
        "well_labels": well_labels_24,
        "wells_growth": wells_24,
    }


def parse_od_csv(filepath: str | Path) -> dict:
    """Auto-detect EnSight vs Growth Profiler CSV format and parse well measurements."""
    with open(filepath, mode="r", encoding="utf-8-sig") as f:
        first_line = f.readline().strip().lower()

    if first_line.startswith("ensight"):
        return parse_ensight_od_csv(filepath)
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
    target_volume: float | None = 300.0,
    min_dispense_volume: float = 10.0,
    max_dispense_volume: float = 1250.0,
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


def build_lynx_grid(volumes: list[float], num_wells: int) -> list[list[str]]:
    """
    Format well volumes into the Lynx CSV grid format:
      - `VI;6;4` for 24-well (A1..D6)
      - `VI;12;8` for 96-well (A1..H12)
      - `VI;24;16` for 384-well (A1..P24)
    """
    if num_wells == 384:
        lynx_rows, lynx_cols = 16, 24
    elif num_wells == 24:
        lynx_rows, lynx_cols = 4, 6
    else:
        lynx_rows, lynx_cols = 8, 12
    header = [f"VI;{lynx_cols};{lynx_rows}"] + [str(i) for i in range(1, lynx_cols + 1)]
    grid = [header]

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
    target_volume: float | None = 300.0,
    min_dispense_volume: float = 10.0,
    max_dispense_volume: float = 1250.0,
    final_plate_volume: float = 1000.0,
    path_length_cm: float = DEFAULT_PATH_LENGTH_CM,
) -> dict:
    """
    End-to-end processing of an OD CSV file into Lynx Sample and Saline CSV files.
    """
    parsed = parse_od_csv(input_csv)
    num_wells = parsed["num_wells"]
    wells_growth = parsed["wells_growth"]

    sample_vols, used_target_volume = calculate_lynx_volumes(
        wells_growth=wells_growth,
        target_od=target_od,
        target_volume=target_volume,
        min_dispense_volume=min_dispense_volume,
        max_dispense_volume=max_dispense_volume,
        path_length_cm=path_length_cm,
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
    output_filepath_sample = output_dir / output_filename_sample
    output_filepath_saline = output_dir / output_filename_saline

    lynx_data_sample = build_lynx_grid(sample_vols, num_wells)
    lynx_data_saline = build_lynx_grid(saline_vols, num_wells)

    with open(output_filepath_sample, mode="w", newline="") as file:
        writer = csv.writer(file)
        writer.writerows(lynx_data_sample)

    with open(output_filepath_saline, mode="w", newline="") as file:
        writer = csv.writer(file)
        writer.writerows(lynx_data_saline)

    return {
        "parsed": parsed,
        "target_volume": used_target_volume,
        "final_plate_volume": final_plate_volume,
        "sample_volumes": sample_vols,
        "saline_volumes": saline_vols,
        "sample_csv": output_filepath_sample,
        "saline_csv": output_filepath_saline,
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
        default=200.0,
        help="Resuspension volume in µL after spinning down (default: 200.0).",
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
        default=1250.0,
        help="Maximum dispense volume in µL (default: 1250.0).",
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
        help="Optical path length in cm for well-to-1cm-cuvette OD correction (default: 0.55 for Costar 200 µL).",
    )

    args = parser.parse_args()
    requested_volume = None if args.auto_volume else args.target_volume

    result = create_lynx_csvs(
        input_csv=args.input_csv,
        output_dir=args.output_dir,
        target_od=args.target_od,
        target_volume=requested_volume,
        min_dispense_volume=args.min_volume,
        max_dispense_volume=args.max_volume,
        final_plate_volume=args.final_volume,
        path_length_cm=args.path_length,
    )

    parsed = result["parsed"]
    resuspension_vol = result["target_volume"]
    od_factor = 1.0 / args.path_length if args.path_length > 0 else 1.0
    vol_mode = "auto" if args.auto_volume else "manual"
    print(f"Input File          : {args.input_csv}")
    print(f"Plate ID / Type     : {parsed['plate_id']} ({parsed['num_wells']}-well plate, {parsed['num_rows']}x{parsed['num_columns']})")
    if parsed["last_time_min"] is not None:
        print(f"Last Time (min)     : {parsed['last_time_min']} min")
    elif "Measurement Date" in parsed["metadata"]:
        print(f"Measurement Date    : {parsed['metadata']['Measurement Date']}")
    print(f"Target OD           : {args.target_od} | Path Length: {args.path_length} cm (OD factor: {od_factor:.4f}x)")
    print(f"Resuspension Volume : {resuspension_vol:.2f} µL ({vol_mode}) | Final Plate Volume: {args.final_volume:.2f} µL | Min: {args.min_volume:.2f} µL, Max: {args.max_volume:.2f} µL")
    print("-" * 68)
    print(f"{'Well':<6} {'OD (1cm)':>10} {'Sample (µL)':>15} {'Saline (µL)':>15} {'Final OD':>12}")
    print("-" * 68)
    clamped_wells = []
    for well, od, s_vol, sal_vol in zip(
        parsed["well_labels"],
        parsed["wells_growth"],
        result["sample_volumes"],
        result["saline_volumes"],
    ):
        if str(od).strip() == "":
            print(f"{well:<6} {'-':>10} {s_vol:>15.2f} {sal_vol:>15.2f} {0.0:>12.3f}")
            continue
        od_val = float(od) * od_factor
        raw_vol = (resuspension_vol / od_val) * args.target_od if od_val > 0 else 0.0
        if od_val > 0 and raw_vol < args.min_volume:
            clamped_wells.append(f"{well} (min {args.min_volume:.0f} µL)")
        elif od_val > 0 and raw_vol > args.max_volume:
            clamped_wells.append(f"{well} (max {args.max_volume:.0f} µL)")
        final_od = (od_val * s_vol / resuspension_vol) if resuspension_vol > 0 else 0.0
        print(f"{well:<6} {od_val:>10.3f} {s_vol:>15.2f} {sal_vol:>15.2f} {final_od:>12.3f}")
    print("-" * 68)
    if clamped_wells:
        print(f"Warning: clamped to dispense limits on: {', '.join(clamped_wells)}")
    print(f"Lynx Sample CSV created at: {result['sample_csv']}")
    print(f"Lynx Saline CSV created at: {result['saline_csv']}")


if __name__ == "__main__":
    main()
