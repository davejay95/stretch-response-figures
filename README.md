# Stretch-response calcium imaging figures

`stretch_response_figures.py` turns three Nikon `.nd2` calcium-imaging recordings of the same field into labeled figures and a data workbook. The three recordings are baseline (unstretched), held stretch and post release. The script:

- finds active neurons;
- detects calcium transients;
- picks the neuron that responds most to stretch;
- follows that neuron's site across all three recordings, even if the field was rotated or shifted between them.

It was developed for proprioceptive sensory neuron (pSN) cultures on the PRISM (Proprioceptive Integrated Smart Myobots) platform in the Cullen Laboratory, Department of Neurosurgery, University of Pennsylvania. It works for any single-channel calcium-imaging time series recorded under these three conditions.

## Outputs

For each sample, these files are written to the folder of its baseline recording (a sample named `02` gets the prefix `S02`):

| File | Content |
|---|---|
| `S02_Fig1_raster.svg` / `.png` | Raster of detected transients for every neuron in all three recordings |
| `S02_Fig2_active_neuron_overlay.svg` / `.png` | ΔF/F₀ of the stretch-activated neuron's site in all three recordings |
| `S02_Fig3_active_roi_location.svg` / `.png` | Where the active neuron was found and where its site maps in the other recordings |
| `S02_all_figures.pdf` | All three figures in one PDF |
| `S02_figure_data.xlsx` | The data behind every figure (a `S02_figure_data/` folder of CSV files if openpyxl is not installed) |
| `stretch_samples.csv` | In the first sample's folder: the files used, plus results and warnings for every sample in the run; can be reused with `--manifest` |
| `cache/<recording>_proc.npz` | Preprocessing cache, next to each `.nd2` file |

SVG text stays editable in Illustrator or Inkscape. PNGs are saved at 300 dpi.

## Installation

Requires Python 3.9 or newer.

```bash
pip install -r requirements.txt
```

The file pickers use tkinter. It ships with the python.org installers for Windows and macOS. On Linux, install it with `sudo apt install python3-tk`; on macOS with Homebrew Python, use `brew install python-tk`. Without tkinter, the script asks for the files in the terminal.

`tqdm` (progress bars) and `openpyxl` (Excel export) are optional. They are listed in `requirements.txt`, and the script falls back to a simple progress bar and CSV files if they are missing.

Tested with Python 3.13, nd2 0.12, NumPy 2.5, SciPy 1.18, scikit-image 0.26, Matplotlib 3.11, openpyxl 3.1 and tqdm 4.70.

### Memory

Each recording is read into memory in full. For a 512 × 512, 16-bit recording of 2 min at 30 Hz (about 1.8 GB), expect a peak of about 5–6 GB of RAM. To use less, lower `CH` (frames per processing chunk) near the top of the script; halving it saves roughly 1.5 GB at that image size.

## Input data

- **Nikon `.nd2` files** holding a single-channel time series (T × Y × X): no Z-stacks, no extra channels, no multiple positions.
- **All three recordings must have the same image size.**
- **The frame interval is read from the file's time-loop metadata.** ND acquisitions with several time phases are not supported.
- **Pixel size** is read from the metadata. If it is missing, scale bars and distances in µm are left out.
- **Length:** figures show the first 120 s. The photobleaching fit uses frames after 60 s, so recordings of at least about 70 s work best. Shorter recordings are fitted over their whole length, and the script prints a note.
- **File names can be anything.** You assign each file its role (baseline, held stretch, post).

## Usage

### File pickers (default)

```bash
python stretch_response_figures.py
```

For each sample, a file picker asks for the **baseline**, then the **held stretch**, then the **post stretch** recording. You then name the sample; a suggestion based on the file names is filled in. You can add more samples to the same run. The script rejects a file that is already chosen for another role or that is not a usable ND2 time series.

### Terminal

```bash
python stretch_response_figures.py --no-gui
```

The same questions are asked in the terminal. You can drag a file into the terminal window instead of typing its path. Type `q` to stop adding samples.

### One sample from the command line

```bash
python stretch_response_figures.py --baseline A.nd2 --stretch B.nd2 --post C.nd2 --name 02
```

### Several samples unattended (manifest)

```bash
python stretch_response_figures.py --manifest runs.csv
```

A manifest is a CSV file with one sample per row:

```csv
name,baseline,stretch,post
02,dish2/base.nd2,dish2/stretch.nd2,dish2/post.nd2
03,D:/data/dish3_a.nd2,D:/data/dish3_b.nd2,D:/data/dish3_c.nd2
```

Paths can be absolute or relative to the manifest's folder. `name` is optional. Rows with missing or unusable files are skipped and reported. Every run writes `stretch_samples.csv`, which is itself a valid manifest, so you can repeat a run with `--manifest stretch_samples.csv`.

### Options

| Option | Meaning |
|---|---|
| `--baseline`, `--stretch`, `--post` | The three ND2 files of one sample (give all three) |
| `--name` | Sample name used in file names and titles |
| `--manifest` | CSV file listing samples (columns `name`, `baseline`, `stretch`, `post`) |
| `--force` | Reprocess from the ND2 files even if the cache is current |
| `--no-gui` | Ask in the terminal instead of using file pickers |

The script exits with status 0 when every sample finished, and 1 if any sample failed or was skipped. A failed sample does not stop the others.

## Method

### 1. Preprocessing (cached)

1. **Drift.** Rigid shifts relative to frame 0 are estimated by phase correlation on every 10th frame, interpolated to all frames, and corrected in whole pixels.
2. **Photobleaching.** A single exponential is fitted to the log of each frame's median intensity for t > 60 s and normalized to 1 at t = 0. Every frame is divided by this curve.
3. **Activity map.** A per-pixel F₀ is taken as the 20th percentile of every 3rd frame. The map is the temporal standard deviation of ΔF/F₀ = (F − F₀)/F₀, smoothed with a Gaussian (σ = 1 px).
4. **Segmentation.** The activity map is thresholded with Otsu's method, and connected regions of 30–2000 px² are kept as ROIs. If Otsu's method marks more than 10% of the image, or no region is in the size range, the 99.2nd percentile is used as the threshold instead.
5. **Traces.** Each ROI's trace is the mean drift- and bleach-corrected fluorescence of its pixels in every frame.

### 2. Transient detection

Each trace minus its 3-s rolling median is divided by a robust noise estimate (1.4826 × median absolute deviation). Frames with z > 4 are supra-threshold. Supra-threshold frames no more than 2 frames apart are merged into one event, timed at the middle of the run.

### 3. Choice of the active neuron

The active neuron is the held-stretch ROI with the most events in the first 50 s; ties go to the ROI with the most events overall. You can pin a different ROI with `ACTIVE_ROI_OVERRIDE` (see [Customizing](#customizing)).

### 4. Registration and site mapping

The held-stretch and post-release mean ΔF/F₀ images are each registered to the baseline image. Every rotation from −90° to +90° in 3° steps is tried, with translation found by phase correlation, and the alignment with the highest normalized cross-correlation (NCC) is kept. The active neuron's centroid is mapped from held stretch to baseline, and from baseline to post release. A registration with NCC below 0.30 is flagged as uncertain in the figures, the workbook and `stretch_samples.csv`.

### 5. Site traces and display

- **Held stretch:** the trace comes from the active ROI itself.
- **Baseline and post release:** the trace is the mean of an 8-px-radius disc at the mapped site, drift- and bleach-corrected. This shows the response at the same place whether or not a neuron was segmented there. Fig. 3 and the `Fig3_sites` sheet say whether a segmented ROI overlaps the site.
- **Fig. 2 ΔF/F₀** uses a rolling 20th-percentile F₀ over 15 s and is smoothed over 90 frames (about 3 s at 30 Hz).

## Settings

All settings are at the top of the script.

| Setting | Default | Meaning |
|---|---|---|
| `EVENT_Z` | `4.0` | Transient threshold (z, in MAD units) |
| `REFRACTORY_FRAMES` | `2` | Supra-threshold frames this close are merged into one event |
| `DETREND_S` | `3.0` | Rolling-median window for event detection (s) |
| `BURST_S` | `50.0` | Early held-stretch window used to pick the active neuron and count the burst (s) |
| `RASTER_S` | `120.0` | Time shown in the figures (s) |
| `DISC_R` | `8` | Radius of the site disc (px) |
| `F0_WIN_S` | `15.0` | Rolling F₀ window for displayed ΔF/F₀ (s) |
| `SMOOTH_FRAMES` | `90` | Smoothing of displayed ΔF/F₀ (frames) |
| `REG_MIN_NCC` | `0.30` | Registrations below this NCC are flagged as uncertain |
| `PNG_DPI` | `300` | PNG resolution |
| `BLEACH_FIT_START_S` | `60.0` | Bleach fit uses frames after this time (s) |
| `MIN_FIT_S` | `10.0` | If less than this remains after `BLEACH_FIT_START_S`, the whole recording is fitted (s) |
| `DRIFT_EVERY` | `10` | Drift is estimated on every Nth frame |
| `F0_PERCENTILE`, `F0_SUBSAMPLE` | `20`, `3` | Per-pixel F₀ for the activity map |
| `ACT_SIGMA` | `1.0` | Activity-map smoothing (px) |
| `ROI_SIZE` | `(30, 2000)` | Accepted ROI area (px²) |
| `FALLBACK_PCTL`, `FALLBACK_MAX_FRAC` | `99.2`, `0.10` | Segmentation fallback threshold and when to use it |
| `CH` | `1200` | Frames processed at a time; lower it to reduce memory use |

The settings from `BLEACH_FIT_START_S` to `FALLBACK_MAX_FRAC` change the cached preprocessing. Changing any of them reprocesses affected recordings automatically on the next run.

## Customizing

**Pin the active neuron.** To keep ROI 3 for the sample named `02`:

```python
ACTIVE_ROI_OVERRIDE = {'02': 3}
```

**Add your interpretation to a sample's raster.** `SAMPLE_NOTES` is empty by default, so figures carry only computed labels. After you have reviewed a sample, you can add a title suffix, a label for the burst window, a note on the baseline panel, and a shaded span with a note on the post-release panel. A commented example is in the script.

The raster title reads "pSN calcium transient raster". To use the script for other cell types, edit the title in `fig_raster`.

## Excel workbook

| Sheet | Content |
|---|---|
| `About` | Files, recording details, active-neuron choice, registration results, warnings and settings |
| `Fig1_ROI_summary` | One row per ROI and recording: area, centroid, event counts and rate |
| `Fig1_event_times` | Every detected transient |
| `Fig2_overlay_traces` | The three Fig. 2 traces, raw and smoothed ΔF/F₀ (%) |
| `Fig3_sites` | The active neuron's site in each recording, how it was mapped, and the nearest ROI |
| `ROI_traces_baseline`, `_stretch`, `_post` | Bleach-corrected fluorescence of every ROI in every frame |

## Cache and file handling

- Preprocessing results are cached in a `cache` folder next to each ND2 file. The cache is rebuilt automatically when a preprocessing setting, the ND2 file's size or its modification time changes. Use `--force` to rebuild it anyway.
- Writes retry for up to about 15 s, so files in Dropbox or OneDrive folders that are briefly locked by syncing still save.
- If an output file is open in another program (for example, the workbook in Excel), the new file is saved beside it with `(new HHMMSS)` added to the name, and a warning is printed.

## Limitations

- Drift correction is rigid and in whole pixels; there is no non-rigid or sub-pixel correction.
- Registration searches rotations in 3° steps. Check Fig. 3 by eye, especially when it is flagged as uncertain.
- Only neurons whose fluorescence varies during a recording are segmented. Silent neurons are not found.
- Baseline and post-release traces come from a fixed disc. If no neuron sits at the mapped site, the trace reflects background or neuropil.

## Repository contents

| File | Purpose |
|---|---|
| `stretch_response_figures.py` | The analysis script |
| `requirements.txt` | Python packages |
| `CHANGELOG.md` | Changes between versions |
| `CITATION.cff` | Citation metadata (GitHub shows a "Cite this repository" button) |
| `LICENSE` | MIT License |

## Citation

If you use this code, please cite it using the metadata in [`CITATION.cff`](CITATION.cff).

## License

MIT License. See [`LICENSE`](LICENSE).
