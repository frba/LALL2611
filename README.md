# OD Normalization to Lynx Dispenser (`normalize_od_to_lynx.py`)

Parses plate reader OD CSV files (EnSight or Growth Profiler) and generates two Lynx liquid-dispenser worklists:
- `Sample_<original_filename>` — sample volume (µL) to dispense per well to normalize cell amounts to a target OD.
- `Saline_<original_filename>` — saline volume (µL) per well (`final_volume - sample_volume`, defaulting to `1000 µL` / `1 mL` total).

---

## How the Calculation Works

### 1. Path-Length OD Correction (1 cm Cuvette Equivalent)
Because Costar 200 µL wells have an optical path length of **0.55 cm** (compared to **1.0 cm** in a standard cuvette), raw OD readings from the input file are first corrected to 1 cm cuvette equivalents before any volume calculation:

$$\text{OD}_{1\text{cm}} = \text{OD}_{\text{raw}} \times \frac{1}{0.55}$$

You can override the path length with `--path-length` (e.g., `--path-length 1.0` if your input is already 1 cm-corrected).

### 2. Sample & Saline Volumes
For each well:

$$V_{\text{sample}} = \frac{\text{Resuspension Volume} \times \text{OD}_{\text{target}}}{\text{OD}_{1\text{cm}}}$$

- $V_{\text{sample}}$ is clamped between `--min-volume` (**10.0 µL**, the dispenser minimum per tip) and `--max-volume` (**1200.0 µL**, i.e., `4 × 300 µL` tips dispensing into the same 24-well position). Any clamped well is flagged with a warning in the console output.
- $V_{\text{saline}} = \max(0,\ V_{\text{final}} - V_{\text{sample}})$, where $V_{\text{final}}$ defaults to **1000.0 µL (1 mL)** so that $\text{Sample} + \text{Saline} = 1\text{ mL}$. Empty wells output `0.00 µL` for both Sample and Saline.

*(Optional `--auto-volume`: automatically scales the resuspension volume to `max_volume * (min_OD_1cm / target_od)` so the lowest-OD well uses `--max-volume`.)*

---

## Supported Input Formats

The script auto-detects the input file format:
- **EnSight CSV** (24-, 96-, or 384-well): expects column headers (`1`–`24`) on line 10 starting at column 2, and row headers (`A`–`P`) with values starting on line 11, column 2.
  - **24-well dual-dilution on a 96-well plate (4 reads/sample):** Column 6 (`A6` blank at `A11/A12`, plus `B6–D6`) is ignored (`0.00 µL` dispensed). Each of the 20 sample wells (`A1–D5`) uses its 2×2 block on the 96-well plate:
    - **Even rows (`A, C, E, G`)**: `1/5` dilution duplicate pair (e.g., `A1 & A2` for 24-well `A1`).
    - **Odd rows (`B, D, F, H`)**: `1/10` dilution duplicate pair (e.g., `B1 & B2` for 24-well `A1`).
    - **EnSight precision selection:** Prefers raw readings in **`[0.2, 1.0]`** (falling back to **`[0.1, 1.0]`**), multiplies by the dilution factor (`5` or `10`), and averages both dilutions if both fall in the reliable range and agree within **10%**. If **neither** dilution falls in `[0.1, 1.0]` (highlighted in **orange**), or if replicates / valid `1/5` vs `1/10` undiluted estimates differ by `> 10%` (highlighted in **red**, `--replicate-tolerance 0.10`), the script opens a `matplotlib` 24-well plate layout popup and aborts without writing CSVs (use `--ignore-replicate-errors` to override, or `--no-plot` to suppress the popup).
- **Growth Profiler CSV** (24- or 96-well): extracts the last valid `Time (min)` row.

---

## Output Files & Save Location

- **Filenames:** `Sample_<original_filename>` and `Saline_<original_filename>` (preserving the exact input filename with no timestamp added).
- **Grid Format:** Lynx `VI;12;8` for 24- and 96-well plates, or `VI;24;16` for 384-well plates. For 24-well plates (including 24-well samples measured on a skipped-well 96-well plate), each 24-well total volume is split across its 2×2 block of 4 tips in the 96-well grid (e.g., 24-well `A1` → `A1, A2, B1, B2`), keeping each active tip between `--min-volume` (`10 µL`) and `300 µL` while summing exactly to the well total.
- **Output Directory:**
  1. If `-o` / `--output-dir` is provided, saves there.
  2. Otherwise, saves to `W:\INSTRUMENTS\LYNX\LALL2611` if that folder exists.
  3. If `W:\INSTRUMENTS\LYNX\LALL2611` is not found, saves in the same folder as the `.exe` (or Python script).

---

## Usage

### Running with Python
```bash
python normalize_od_to_lynx.py path/to/input.csv
```

### Running the Windows Executable
```cmd
normalize_od_to_lynx.exe path\to\input.csv
```

### CLI Options
| Option | Default | Description |
| --- | --- | --- |
| `input_csv` | *(required)* | Path to the EnSight or Growth Profiler CSV file |
| `-o`, `--output-dir` | `W:\INSTRUMENTS\LYNX\LALL2611` (or exe folder) | Output directory for generated CSVs |
| `--target-od` | `1.0` | Target OD after resuspension |
| `--resuspension-volume`, `--target-volume` | `200.0` | Resuspension volume (µL) |
| `--auto-volume` | `false` | Auto-scale resuspension volume to fit `--max-volume` |
| `--min-volume` | `10.0` | Minimum dispenser volume (µL) |
| `--max-volume` | `1200.0` | Maximum total dispense volume per well (µL; `4 × 300 µL` tips for 24-well) |
| `--final-volume` | `1000.0` | Total final plate volume per well, Sample + Saline (µL) |
| `--path-length` | `0.55` | Optical path length in cm (`OD_1cm = OD_raw * 1 / path_length`) |
| `--replicate-tolerance` | `0.10` | Max allowed relative deviation of duplicate OD readings from their average (`10%`) |
| `--ignore-replicate-errors` | `false` | Write Lynx CSVs even if duplicate measurements exceed `--replicate-tolerance` |
| `--no-plot` | `false` | Suppress the `matplotlib` popup window on replicate OD errors |

---

## Building the Windows `.exe`

Every push to the repository triggers [.github/workflows/build.exe.yml](.github/workflows/build.exe.yml), which packages `normalize_od_to_lynx.py` with PyInstaller on `windows-latest` and attaches `normalize_od_to_lynx.exe` to a GitHub Release.
