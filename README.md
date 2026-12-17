# OD Normalization to Lynx Dispenser (`normalize_od_to_lynx.py`)

Automates OD600 normalization from **EnSight** (or Growth Profiler) plate-reader CSV exports into **Lynx** liquid-dispenser worklists:
- `Sample_<original_filename>` — sample dispense volumes (µL) to normalize all wells to the same cell amount.
- `Saline_<original_filename>` — saline dispense volumes (µL) so each well reaches a total volume of **1 mL (`1000 µL`)**.

---

## Workflow Overview

![OD Normalization Plate Mapping Workflow](docs/workflow_plate_mapping.png)

1. **24-Well Source Plate (`A1–D5` + Blank `A6`):**
   - Holds up to **20 samples** (`A1–A5`, `B1–B5`, `C1–C5`, `D1–D5`).
   - Column 6 (`A6` blank at 96-well `A11/A12`, plus empty wells `B6–D6`) is ignored (`0.00 µL` dispensed).

2. **96-Well EnSight Measurement Plate (3 replicates per sample, all `1/10` diluted):**
   - Each 24-well sample uses **3 wells** of its 2×2 block on the 96-well plate (ignoring the bottom-left well `B1, B3, B5...` to avoid broken tip `B3`):
     - Sample 1 (`A1`): `A1, A2, B2`
     - Sample 2 (`A2`): `A3, A4, B4`
     - Sample 3 (`A3`): `A5, A6, B6` (and so on across rows `A/B, C/D, E/F, G/H`)
   - **Blank subtraction:** The average of **`A11, A12, B12`** is subtracted from all sample readings (clamped at `≥ 0.0`).
   - **Validation (before path-length correction):**
     1. **EnSight range `[0.1, 1.0]`**: All 3 blank-subtracted replicates must fall inside `[0.1, 1.0]`; otherwise the well is flagged in **orange** (`Out of Range`).
     2. **Replicate agreement (`≤ 15%`)**: All 3 replicates must be within `15%` of their average (`--replicate-tolerance 0.15`); otherwise the well is flagged in **red**.

3. **Path-Length Correction & Volume Calculation:**
   - **1 cm cuvette correction:** Costar 200 µL wells have a `0.56 cm` optical path length (vs. `1.0 cm` in a cuvette). After blank subtraction and EnSight `[0.1, 1.0]` range selection, each OD is multiplied by `1 / 0.56` (along with its dilution factor):
     $$\text{OD}_{1\text{cm}} = (\text{OD}_{\text{raw}} - \text{OD}_{\text{blank}}) \times \text{dilution} \times \frac{1}{0.56}$$
   - **Sample volume:**
     $$V_{\text{sample}} = \frac{\text{Resuspension Volume} \times \text{OD}_{\text{target}}}{\text{OD}_{1\text{cm}}}$$
     Clamped between `--min-volume` (**10.0 µL**) and `--max-volume` (**1200.0 µL** = `4 × 300 µL` tips).
   - **Saline volume:**
     $$V_{\text{saline}} = \max(0,\ V_{\text{final}} - V_{\text{sample}})$$
     Defaults to `V_final = 1000.0 µL` (`1 mL`), so `Sample + Saline = 1000 µL`. Empty/blank wells output `0.00 µL` for both.

4. **96-Well Lynx 4-Tip Output (`VI;12;8`) & Avoiding Broken Tip `B3`:**
   - Each 24-well total volume is split across its **4 corresponding tips** (e.g., `A1, A2, B1, B2` for 24-well `A1`), with each tip capped at `300 µL` (`1200 µL` total per well).
   - **Avoiding `B3` (24-well `A2`):** Whenever `A2`'s total volume is `≤ 900 µL` (`3 × 300 µL`), the volume is split across the 3 working tips (`A3, A4, B4`) and **`B3` is set to `0.00 µL`** (`≤ 250 µL/tip` when total `≤ 750 µL`). If total volume is `> 900 µL` (up to `1200 µL` = `4 × 300 µL` max), all 4 tips are used (`≤ 300 µL/tip`) so `B3`'s volume remains in the CSV for manual addition, and a warning is printed.
   - When a total volume is `< 40 µL` (so `V / 4 < 10 µL`), the script uses `1–3` active tips (`≥ 10 µL` each) and sets the remaining tips to `0.00 µL`. Rounding remainders (`0.01 µL`) are distributed so the tips sum **exactly** to the well total.

---

## Error Validation & Plate Popup (Momentum-Friendly)

When running from Momentum (where console output is hidden), any validation failure automatically opens a `matplotlib` 24-well plate layout popup and aborts CSV creation with exit code `1` (normal completion exits with code `0`):

![OD Validation Error Popup Example](docs/error_popup_example.png)

- **Red (`Replicate/Dilution Error >15%`)**: Replicate reads differ by more than `15%` of their average, or one or more replicates are missing.
- **Orange (`Out of Range [0.1, 1.0]`)**: Neither `1/5` nor `1/10` fell within EnSight's `[0.1, 1.0]` reliable range.
- **Green (`Valid`)**: Passed validation; shows the undiluted average OD.
- **Light Blue (`Blank`) / Gray (`Empty`)**: `A6` blank and empty column 6 wells (`0.00 µL`).

---

## Output Files & Save Location

- **Filenames:** `Sample_<original_filename>`, `Saline_<original_filename>`, and `OD_<original_filename>` (exact input filename preserved, no timestamp). `OD_<original_filename>` lists `Well, OD_1cm, Sample_uL, Saline_uL, Final_OD` for each well.
- **Output Directory:**
  1. Uses `-o` / `--output-dir` if specified.
  2. Otherwise saves to `W:\INSTRUMENTS\LYNX\LALL2611` if that folder exists.
  3. If `W:\INSTRUMENTS\LYNX\LALL2611` is not found, saves in the same folder as the `.exe` (or Python script).

---

## Usage

### Python
```bash
python normalize_od_to_lynx.py path/to/OD600-96.csv
```

### Windows Executable (Momentum / CLI)
```cmd
normalize_od_to_lynx.exe path\to\OD600-96.csv
```

### CLI Options
| Option | Default | Description |
| --- | --- | --- |
| `input_csv` | *(required)* | Path to the EnSight or Growth Profiler CSV file |
| `-o`, `--output-dir` | `W:\INSTRUMENTS\LYNX\LALL2611` (or exe folder) | Output directory for generated CSVs |
| `--target-od` | `1.0` | Target OD after resuspension |
| `--resuspension-volume`, `--target-volume` | `1000.0` (matches `--final-volume`) | Target volume (µL) used to reach `--target-od` |
| `--auto-volume` | `false` | Auto-scale resuspension volume to fit `--max-volume` |
| `--min-volume` | `10.0` | Minimum dispense volume per active tip (µL) |
| `--max-volume` | `1200.0` | Maximum total dispense volume per well (µL; `4 × 300 µL` tips) |
| `--final-volume` | `1000.0` | Total final plate volume per well, Sample + Saline (µL) |
| `--path-length` | `0.56` | Optical path length in cm (`OD_1cm = OD_blank_sub * dilution * 1 / path_length`) |
| `--replicate-tolerance` | `0.15` | Max allowed relative deviation from average (`15%`) |
| `--ignore-replicate-errors` | `false` | Write Lynx CSVs even if validation errors are flagged |
| `--no-plot` | `false` | Suppress the `matplotlib` popup window on validation errors |

---

## Building the Windows `.exe`

Every push to the repository triggers [.github/workflows/build.exe.yml](.github/workflows/build.exe.yml), which installs `pyinstaller` and `matplotlib` on `windows-latest`, builds `normalize_od_to_lynx.exe`, and publishes it to GitHub Releases.
