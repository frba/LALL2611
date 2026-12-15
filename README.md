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

2. **96-Well EnSight Measurement Plate (4 reads per sample):**
   - Each 24-well sample maps to a **2×2 block** on the 96-well plate (for example, 24-well `A1` → 96-well `A1, A2, B1, B2`):
     - **Even rows (`A, C, E, G`)**: **1/5 dilution** duplicate pair (×5).
     - **Odd rows (`B, D, F, H`)**: **1/10 dilution** duplicate pair (×10).
   - **Blank subtraction (per dilution):**
     - The average of **`A11` & `A12`** (1/5 blank) is subtracted from all sample readings in rows **`A, C, E, G`**.
     - The average of **`B11` & `B12`** (1/10 blank) is subtracted from all sample readings in rows **`B, D, F, H`**.
   - **EnSight precision selection:** After blank subtraction, the script selects the most reliable measurement in priority order (since EnSight loses linearity above `1.0` and below `0.1`):
     1. **Preferred range `[0.2, 1.0]`**: Uses whichever dilution has both replicates inside `[0.2, 1.0]`. If both `1/5` and `1/10` are in range and valid, it checks that their undiluted estimates agree within **10%** and averages both.
     2. **Acceptable range `[0.1, 1.0]`**: Used if neither dilution falls in `[0.2, 1.0]`.
     3. **Out of range**: If **neither** dilution falls inside `[0.1, 1.0]`, the well is flagged as an error.

3. **Path-Length Correction & Volume Calculation:**
   - **1 cm cuvette correction:** Costar 200 µL wells have a `0.55 cm` optical path length (vs. `1.0 cm` in a cuvette), so the undiluted OD is corrected by:
     $$\text{OD}_{1\text{cm}} = \text{OD}_{\text{undiluted}} \times \frac{1}{0.55}$$
   - **Sample volume:**
     $$V_{\text{sample}} = \frac{\text{Resuspension Volume} \times \text{OD}_{\text{target}}}{\text{OD}_{1\text{cm}}}$$
     Clamped between `--min-volume` (**10.0 µL**) and `--max-volume` (**1200.0 µL** = `4 × 300 µL` tips).
   - **Saline volume:**
     $$V_{\text{saline}} = \max(0,\ V_{\text{final}} - V_{\text{sample}})$$
     Defaults to `V_final = 1000.0 µL` (`1 mL`), so `Sample + Saline = 1000 µL`. Empty/blank wells output `0.00 µL` for both.

4. **96-Well Lynx 4-Tip Output (`VI;12;8`):**
   - Each 24-well total volume is split across its **4 corresponding tips** (e.g., `A1, A2, B1, B2` for 24-well `A1`), with each tip capped at `300 µL` (`1200 µL` total per well).
   - When a total volume is `< 40 µL` (so `V / 4 < 10 µL`), the script uses `1–3` active tips (`≥ 10 µL` each) and sets the remaining tips to `0.00 µL`. Rounding remainders (`0.01 µL`) are distributed so the 4 tips sum **exactly** to the well total.

---

## Error Validation & Plate Popup (Momentum-Friendly)

When running from Momentum (where console output is hidden), any validation failure automatically opens a `matplotlib` 24-well plate layout popup and aborts CSV creation with exit code `1` (normal completion exits with code `0`):

![OD Validation Error Popup Example](docs/error_popup_example.png)

- **Red (`Replicate/Dilution Error >10%`)**: Duplicate reads (or valid `1/5` vs `1/10` undiluted estimates) differ by more than `10%` of their average, or one replicate is missing.
- **Orange (`Out of Range [0.1, 1.0]`)**: Neither `1/5` nor `1/10` fell within EnSight's `[0.1, 1.0]` reliable range.
- **Green (`Valid`)**: Passed validation; shows the undiluted average OD.
- **Light Blue (`Blank`) / Gray (`Empty`)**: `A6` blank and empty column 6 wells (`0.00 µL`).

---

## Output Files & Save Location

- **Filenames:** `Sample_<original_filename>` and `Saline_<original_filename>` (exact input filename preserved, no timestamp).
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
| `--resuspension-volume`, `--target-volume` | `200.0` | Resuspension volume (µL) after spinning down |
| `--auto-volume` | `false` | Auto-scale resuspension volume to fit `--max-volume` |
| `--min-volume` | `10.0` | Minimum dispense volume per active tip (µL) |
| `--max-volume` | `1200.0` | Maximum total dispense volume per well (µL; `4 × 300 µL` tips) |
| `--final-volume` | `1000.0` | Total final plate volume per well, Sample + Saline (µL) |
| `--path-length` | `0.55` | Optical path length in cm (`OD_1cm = OD_undiluted * 1 / path_length`) |
| `--replicate-tolerance` | `0.10` | Max allowed relative deviation from average (`10%`) |
| `--ignore-replicate-errors` | `false` | Write Lynx CSVs even if validation errors are flagged |
| `--no-plot` | `false` | Suppress the `matplotlib` popup window on validation errors |

---

## Building the Windows `.exe`

Every push to the repository triggers [.github/workflows/build.exe.yml](.github/workflows/build.exe.yml), which installs `pyinstaller` and `matplotlib` on `windows-latest`, builds `normalize_od_to_lynx.exe`, and publishes it to GitHub Releases.
