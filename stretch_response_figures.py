#!/usr/bin/env python3
"""
Stretch-response calcium-imaging figures from Nikon .nd2 recordings
(baseline -> held stretch -> post stretch), for one sample or several.

For every sample, the script:
  1. reads the three ND2 recordings you chose;
  2. corrects drift and photobleaching (exponential fit to t > 60 s),
     segments active neurons and extracts their traces (cached);
  3. detects calcium transients and picks the stretch-activated neuron
     automatically (most events in the first 50 s of held stretch);
  4. registers the three recordings and follows that neuron's site;
  5. writes labeled figures (SVG + PNG + one combined PDF) and an Excel
     workbook with the data behind every figure, next to the baseline file.

Choosing the files (any file names, any folders)
  A file picker asks for each recording in turn: BASELINE, then HELD STRETCH,
  then POST STRETCH. You then name the sample (a suggestion is filled in) and
  can add another sample to the same run. Without a GUI the same questions
  are asked in the terminal (you can drag files into the window).

  Every run saves the files it used in stretch_samples.csv (next to the first
  sample's outputs). Give that file back with --manifest to rerun unattended.
  You can also write such a CSV yourself: columns name, baseline, stretch, post
  (one sample per row; paths absolute or relative to the CSV).

Outputs per sample, in the folder of its baseline file (sample name '02' -> S02):
  S02_Fig1_raster.svg / .png
  S02_Fig2_active_neuron_overlay.svg / .png
  S02_Fig3_active_roi_location.svg / .png
  S02_all_figures.pdf
  S02_figure_data.xlsx           (a CSV folder instead if openpyxl is missing)
  stretch_samples.csv            (files used + results; reusable with --manifest)
  cache/<recording>_proc.npz     (next to each ND2 file; rebuilt automatically
                                  when settings or the file change)

Requires: numpy scipy scikit-image nd2 matplotlib
Optional: tqdm (progress bars), openpyxl (Excel export), tkinter (file pickers)
          pip install -r requirements.txt     (installs all of the above but tkinter)

See README.md for the method, settings and outputs.

Run:  python stretch_response_figures.py                       # file pickers
      python stretch_response_figures.py --manifest runs.csv   # unattended batch
      python stretch_response_figures.py --baseline A.nd2 --stretch B.nd2 --post C.nd2 --name 02
      python stretch_response_figures.py --force               # reprocess even if cache is current
      python stretch_response_figures.py --no-gui              # ask in the terminal, no pickers
"""
import argparse
import csv
import hashlib
import json
import os
import re
import sys
import time
import traceback
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from skimage.registration import phase_cross_correlation
from skimage.transform import rotate as imrotate
from skimage.filters import threshold_otsu
import nd2
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.backends.backend_pdf import PdfPages

try:
    from tqdm import tqdm as _tqdm
except ImportError:             # a simple built-in bar is used instead
    _tqdm = None
try:
    import openpyxl
    from openpyxl.cell import WriteOnlyCell
    from openpyxl.styles import Font
    from openpyxl.utils import get_column_letter
except ImportError:             # CSV files are written instead
    openpyxl = None

SCRIPT_NAME = 'stretch_response_figures.py'
SCRIPT_VERSION = '2.1 (2026-12-01)'

# ----------------------------------------------------------------------------
# 0. Settings
# ----------------------------------------------------------------------------
CONDS = ('baseline', 'stretch', 'post')
COND_TITLE = {'baseline': 'Baseline, unstretched', 'stretch': 'Held stretch',
              'post': 'Post release'}
COL = {'baseline': '#555555', 'stretch': '#C1272D', 'post': '#0279EE'}

# Analysis (computed fresh on every run)
DISC_R = 8              # px, site-trace extraction radius
EVENT_Z = 4.0           # transient detection threshold (z, MAD units)
REFRACTORY_FRAMES = 2   # ~66 ms at 30.1 Hz
DETREND_S = 3.0         # rolling-median window for event detection
F0_WIN_S = 15.0         # rolling 20th-percentile window for display dF/F0
SMOOTH_FRAMES = 90      # display smoothing (3 s at 30.1 Hz)
BURST_S = 50.0          # "first 50 s" window: active-neuron pick + burst counts
RASTER_S = 120.0        # time window shown in the figures
REG_MIN_NCC = 0.30      # registrations below this correlation are flagged as uncertain
PNG_DPI = 300

# Preprocessing (cached; changing any of these re-processes automatically)
BLEACH_FIT_START_S = 60.0   # bleach fit uses t > 60 s only
MIN_FIT_S = 10.0            # if less than this remains after 60 s, fit everything
DRIFT_EVERY = 10            # estimate drift on every 10th frame
F0_PERCENTILE = 20          # per-pixel F0 percentile for the activity map
F0_SUBSAMPLE = 3            # ... computed on every 3rd frame
ACT_SIGMA = 1.0             # gaussian smoothing of the activity map (px)
ROI_SIZE = (30, 2000)       # px^2 somatic ROI filter
FALLBACK_PCTL = 99.2        # segmentation fallback threshold (percentile)
FALLBACK_MAX_FRAC = 0.10    # use the fallback if Otsu marks >10% of the image
PIPELINE_VERSION = 2        # bump when the preprocessing code itself changes

# The active neuron is picked from the data. To pin it for a sample, add the
# sample's name here, e.g. {'02': 3} keeps ROI 3 for the sample named 02.
ACTIVE_ROI_OVERRIDE = {}

# Hand-written interpretation shown on a named sample's raster (none by default).
# Add an entry only after you have looked at that sample's data, for example:
#     SAMPLE_NOTES = {
#         '02': dict(title_suffix=' — activity due to stretch',
#                    burst_label='stretch-evoked burst ({k}/{n} neurons, first {s:.0f} s)',
#                    baseline_note='sparse, unclustered — no organized response',
#                    post_span=(70, 110), post_note='late activity cluster'),
#     }
# Keys you leave out fall back to DEFAULT_NOTES below.
SAMPLE_NOTES = {}
DEFAULT_NOTES = dict(title_suffix='',
                     burst_label='{k}/{n} neurons active in first {s:.0f} s',
                     baseline_note=None, post_span=None, post_note=None)

CH = 1200                                   # frames per processing chunk (lower it to use less memory)
ANGLES = np.arange(-90, 90.1, 3.0)          # rotation search grid (deg)


# ----------------------------------------------------------------------------
# 0b. Progress bars and messages
# ----------------------------------------------------------------------------
def _fmt_t(sec):
    sec = int(max(sec, 0))
    if sec >= 3600:
        return f'{sec // 3600}:{sec % 3600 // 60:02d}:{sec % 60:02d}'
    return f'{sec // 60:02d}:{sec % 60:02d}'


class _SimpleBar:
    """Small stand-in for tqdm, used only when tqdm is not installed."""

    def __init__(self, total=None, desc='', unit='it', **_):
        self.total, self.desc, self.unit = total, desc, unit
        self.n, self.t0, self._last, self._len = 0, time.time(), 0.0, 0
        self._draw(True)

    def set_description(self, desc, refresh=True):
        self.desc = desc
        self._draw(True)

    def update(self, n=1):
        self.n += n
        self._draw(False)

    def _draw(self, force):
        now = time.time()
        if not force and now - self._last < 0.25:
            return
        self._last = now
        el = now - self.t0
        if self.total:
            frac = min(self.n / self.total, 1.0)
            fill = int(frac * 28)
            eta = el / frac - el if frac > 0 else 0
            msg = (f'{self.desc}: {frac * 100:3.0f}%|{"#" * fill}{"-" * (28 - fill)}| '
                   f'{self.n}/{self.total} {self.unit} [{_fmt_t(el)}<{_fmt_t(eta)}]')
        else:
            msg = f'{self.desc}: {self.n} {self.unit} [{_fmt_t(el)}]'
        sys.stderr.write('\r' + msg + ' ' * max(0, self._len - len(msg)))
        sys.stderr.flush()
        self._len = len(msg)

    def close(self):
        self._draw(True)
        sys.stderr.write('\n')
        sys.stderr.flush()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


def progress(total, desc, unit='frames'):
    if _tqdm is not None:
        return _tqdm(total=total, desc=desc, unit=unit, dynamic_ncols=True,
                     leave=True, mininterval=0.25)
    return _SimpleBar(total=total, desc=desc, unit=unit)


def log(msg=''):
    if _tqdm is not None:
        _tqdm.write(str(msg))
    else:
        print(msg, flush=True)


# ----------------------------------------------------------------------------
# 0c. Writing files safely in Dropbox / OneDrive folders on Windows
# ----------------------------------------------------------------------------
def _retry(fn, tries=12, wait=0.25):
    """Run fn, waiting out short locks (Dropbox/OneDrive syncing a new file,
    antivirus scanning it): up to ~15 s by default."""
    for k in range(tries):
        try:
            return fn()
        except PermissionError:
            if k == tries - 1:
                raise
            time.sleep(wait * min(k + 1, 8))


def _out_path(p):
    """p, or a new name beside it if p is open in another program (an Excel
    or PDF viewer from the last run), so the run still finishes."""
    if not p.exists():
        return p
    try:
        _retry(lambda: open(p, 'r+b').close(), tries=6)
        return p
    except PermissionError:
        alt = p.with_name(f'{p.stem} (new {datetime.now():%H%M%S}){p.suffix}')
        log(f'  WARNING: {p.name} is open in another program; saved {alt.name} '
            'instead (close it and rerun to replace the original).')
        return alt


# ----------------------------------------------------------------------------
# 1. Choosing the recordings (any file names, any folders)
# ----------------------------------------------------------------------------
ROLE_PROMPT = {'baseline': 'BASELINE (unstretched)', 'stretch': 'HELD STRETCH',
               'post': 'POST STRETCH (after release)'}
_ACQ = re.compile(r'_(\d+)_(\d*)$')     # ..._01_002 or ..._01_ : suggests a name
RUN_FILE = 'stretch_samples.csv'
RUN_COLS = ['name', 'baseline', 'stretch', 'post', 'status', 'active_roi',
            'active_roi_rule', 'rois_baseline_stretch_post', 'warnings',
            'minutes', 'last_run', 'outputs']


@dataclass
class Sample:
    name: str                       # free text, e.g. '02' or 'dish3 day2'
    files: dict                     # condition -> ND2 path
    source: str = 'file picker'     # how the files were chosen

    @property
    def label(self):                # prefix of every output file
        if self.name.isdigit():
            return f'S{self.name}'
        return re.sub(r'[^\w.-]+', '_', self.name).strip('_') or 'sample'

    @property
    def title(self):
        return f'Sample {self.name}'

    @property
    def folder(self):               # outputs go next to the baseline recording
        return self.files['baseline'].parent

    def out(self, name):
        return self.folder / f'{self.label}_{name}'


def _clean(p):
    p = str(p).strip().strip('"').strip("'")
    q = Path(p).expanduser()
    if not q.exists() and '\\ ' in p:          # macOS terminal drag-and-drop
        q = Path(p.replace('\\ ', ' ')).expanduser()
    return q.resolve()


def probe_nd2(path):
    """Duration (s) of a single-channel ND2 time series; raises if unusable."""
    with nd2.ND2File(str(path)) as nd:
        if len(nd.shape) != 3:
            raise ValueError('expected a single-channel time series (T x Y x X); '
                             f'this file has dimensions {dict(nd.sizes)}')
        return nd.shape[0] * _frame_period_ms(nd) / 1000


def check_file(path, chosen):
    """None if the file can be used for a new role in this sample, else why not."""
    if not path.is_file():
        return f'File not found: {path}'
    for c, p in chosen.items():
        if p == path:
            return f'{path.name} is already chosen as the {COND_TITLE[c].lower()} recording.'
    try:
        probe_nd2(path)
    except Exception as e:
        return f'{path.name} cannot be used: {e}'
    return None


def _unique(name, folder, samples):
    """Avoid two samples writing the same output files in one folder."""
    taken = {s.name for s in samples if s.folder == folder}
    base, k = name, 2
    while name in taken:
        name, k = f'{base}_{k}', k + 1
    return name


def default_name(files, samples):
    """Suggest a name (you can always type another):
    - the sample number if all three files carry the same one
      (..._01_.nd2, ..._01_001.nd2, ..._01_002.nd2 -> '01');
    - else the start the file names share, if it contains a number ('dish3');
    - else the baseline file's folder name."""
    stems = [files[c].stem for c in CONDS]
    found = [_ACQ.search(st) for st in stems]
    nums = {m.group(1) for m in found if m}
    if all(found) and len(nums) == 1:
        name = nums.pop()
    else:
        common = re.sub(r'[\s_.\-]+$', '', os.path.commonprefix(stems))
        name = (common if len(common) >= 3 and re.search(r'\d', common)
                else files['baseline'].parent.name)
    return _unique(name, files['baseline'].parent, samples)


def describe(s):
    lines = [f'{s.title}   (outputs -> {s.folder})']
    for c in CONDS:
        try:
            dur = f'{probe_nd2(s.files[c]):.0f} s'
        except Exception:
            dur = '?'
        lines.append(f'  {COND_TITLE[c]:<22} {s.files[c].name}  ({dur})')
    return '\n'.join(lines)


def pick_samples_gui():
    """File pickers: baseline, held stretch, post stretch, then a name, per
    sample. Returns the list of samples, or None if no GUI is available."""
    try:
        import tkinter as tk
        from tkinter import filedialog, messagebox, simpledialog
        root = tk.Tk()
    except Exception:
        return None
    root.withdraw()
    try:
        root.attributes('-topmost', True)
        root.update()
    except Exception:
        pass
    samples, initialdir = [], None
    try:
        while True:
            k = len(samples) + 1
            files = {}
            for c in CONDS:
                while c not in files:
                    p = filedialog.askopenfilename(
                        parent=root, initialdir=initialdir,
                        title=f'Sample {k}: select the {ROLE_PROMPT[c]} recording',
                        filetypes=[('Nikon ND2 files', '*.nd2'), ('All files', '*.*')])
                    if not p:                           # cancelled
                        break
                    p = _clean(p)
                    err = check_file(p, files)
                    if err:
                        messagebox.showerror('Cannot use this file', err, parent=root)
                        continue
                    files[c] = p
                    initialdir = str(p.parent)
                if c not in files:
                    break
            if len(files) < len(CONDS):
                if files:
                    log(f'Sample {k} was not completed, so it is left out.')
                break
            suggestion = default_name(files, samples)
            name = simpledialog.askstring(
                'Sample name', 'Name for this sample (used in the output file '
                'names and figure titles):', initialvalue=suggestion, parent=root)
            name = (name or '').strip()
            s = Sample(_unique(name, files['baseline'].parent, samples) if name
                       else suggestion, files, 'file picker')
            samples.append(s)
            log('Added ' + describe(s))
            if not messagebox.askyesno('Add another sample?', describe(s) +
                                       '\n\nAdd another sample to this run?',
                                       parent=root):
                break
    finally:
        root.destroy()
    return samples


def pick_samples_terminal():
    """Same questions as the pickers, typed (or dragged) into the terminal."""
    samples = []
    log('Enter the path of each ND2 file (you can drag a file into this window). '
        'Type q to stop.')
    while True:
        k = len(samples) + 1
        log(f'\nSample {k}')
        files = {}
        for c in CONDS:
            while c not in files:
                try:
                    raw = input(f'  {ROLE_PROMPT[c]} file: ')
                except EOFError:
                    raw = 'q'
                if raw.strip().lower() in ('q', 'quit', 'exit'):
                    if files:
                        log(f'Sample {k} was not completed, so it is left out.')
                    return samples
                if not raw.strip():
                    log('    Please enter a file path (or q to stop).')
                    continue
                p = _clean(raw)
                err = check_file(p, files)
                if err:
                    log('    ' + err)
                    continue
                files[c] = p
        suggestion = default_name(files, samples)
        try:
            name = input(f'  Sample name [{suggestion}]: ').strip()
        except EOFError:
            name = ''
        s = Sample(_unique(name, files['baseline'].parent, samples) if name
                   else suggestion, files, 'terminal')
        samples.append(s)
        log('Added ' + describe(s))
        try:
            more = input('Add another sample? [y/N]: ').strip().lower().startswith('y')
        except EOFError:
            more = False
        if not more:
            return samples


_MANIFEST_COLS = {
    'name': ('name', 'sample', 'sample name'),
    'baseline': ('baseline', 'baseline file', 'unstretched'),
    'stretch': ('stretch', 'held stretch', 'stretch file'),
    'post': ('post', 'post stretch', 'post_stretch', 'post release', 'post file')}


def read_manifest(path):
    """Samples from a CSV with columns name, baseline, stretch, post."""
    path = _clean(path)
    if not path.is_file():
        sys.exit(f'Manifest not found: {path}')
    with open(path, newline='', encoding='utf-8-sig') as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        sys.exit(f'{path.name} has no rows.')
    col = {}
    for h in rows[0]:
        for key, aliases in _MANIFEST_COLS.items():
            if (h or '').strip().lower() in aliases:
                col[key] = h
    missing = [c for c in CONDS if c not in col]
    if missing:
        sys.exit(f'{path.name} needs the columns {", ".join(missing)} '
                 '(and optionally name).')
    samples, skipped = [], []
    for i, r in enumerate(rows, 2):
        if not any((v or '').strip() for v in r.values() if isinstance(v, str)):
            continue
        name = (r.get(col['name']) or '').strip() if 'name' in col else ''
        files, errs = {}, []
        for c in CONDS:
            p = Path((r.get(col[c]) or '').strip()).expanduser()
            if not p.is_absolute():
                p = path.parent / p
            err = check_file(p.resolve(), files)
            if err:
                errs.append(f'{COND_TITLE[c]}: {err}')
            else:
                files[c] = p.resolve()
        if errs:
            skipped.append((name or f'row {i}', '; '.join(errs)))
            continue
        name = (_unique(name, files['baseline'].parent, samples) if name
                else default_name(files, samples))
        samples.append(Sample(name, files, f'manifest {path.name}'))
    return samples, skipped


def save_run_record(results):
    """Add this run's samples to stretch_samples.csv next to the first sample's
    outputs (rows with the same name are replaced). Reusable with --manifest."""
    p = Path(results[0]['baseline']).parent / RUN_FILE
    old = []
    if p.is_file():
        try:
            with open(p, newline='', encoding='utf-8-sig') as fh:
                old = list(csv.DictReader(fh))
        except Exception:
            old = []
    names = {r['name'] for r in results}
    rows = [r for r in old if r.get('name') not in names] + results

    def _write():
        with open(p, 'w', newline='', encoding='utf-8-sig') as fh:
            w = csv.DictWriter(fh, fieldnames=RUN_COLS, extrasaction='ignore')
            w.writeheader()
            w.writerows(rows)
    _retry(_write)
    return p

# ----------------------------------------------------------------------------
# 2. Preprocessing: drift + bleach correction, segmentation, traces (cached)
# ----------------------------------------------------------------------------
def preproc_settings():
    return dict(pipeline_version=PIPELINE_VERSION,
                bleach_fit_start_s=BLEACH_FIT_START_S, min_fit_s=MIN_FIT_S,
                drift_every=DRIFT_EVERY, f0_percentile=F0_PERCENTILE,
                f0_subsample=F0_SUBSAMPLE, activity_sigma=ACT_SIGMA,
                roi_size=list(ROI_SIZE), fallback_percentile=FALLBACK_PCTL,
                fallback_max_fraction=FALLBACK_MAX_FRAC)


def cache_fingerprint(path):
    """Changes when a preprocessing setting or the ND2 file itself changes."""
    st = path.stat()
    blob = json.dumps(dict(settings=preproc_settings(), size=st.st_size,
                           mtime=int(st.st_mtime)), sort_keys=True)
    return hashlib.sha1(blob.encode()).hexdigest()


def _frame_period_ms(nd):
    """Mean frame interval (ms) from the ND2 time-loop metadata."""
    for loop in nd.experiment:
        prm = getattr(loop, 'parameters', None)
        pdiff = getattr(prm, 'periodDiff', None)
        if pdiff is not None and getattr(pdiff, 'avg', 0):
            return float(pdiff.avg)
        if getattr(prm, 'periodMs', 0):
            return float(prm.periodMs)
    raise ValueError('Could not read the frame interval from the ND2 metadata.')


def _um_per_px(nd):
    try:
        x = float(nd.voxel_size().x)
        return x if x > 0 else np.nan
    except Exception:
        return np.nan


def _iter_frames(nd):
    """Yield T frames of shape (Y, X), one at a time."""
    T, H, W = nd.shape
    if hasattr(nd, 'read_frame'):               # nd2 >= 0.8
        for i in range(T):
            yield np.reshape(nd.read_frame(i), (H, W))
    else:
        yield from nd.asarray()


def bleach_curve(frame_med, frame_ms, warn=False):
    """Single exponential fitted to log(frame median) for t > BLEACH_FIT_START_S,
    normalized to 1 at t = 0. Traces are F(t) / curve(t)."""
    tt = np.arange(len(frame_med)) * frame_ms / 1000
    fit = tt > BLEACH_FIT_START_S
    if fit.sum() < MIN_FIT_S * 1000 / frame_ms:
        if warn:
            log(f'    note: only {tt[-1]:.0f} s recorded, so the bleach fit uses '
                'the whole recording')
        fit = np.ones_like(tt, bool)
    p = np.polyfit(tt[fit], np.log(frame_med[fit]), 1)
    curve = np.exp(np.polyval(p, tt))
    return curve / curve[0]


def preprocess(path, desc):
    """nd2 -> drift-corrected, bleach-corrected per-ROI traces + ROI masks."""
    bar = None
    try:
        with nd2.ND2File(str(path)) as nd:
            frame_ms, um_px = _frame_period_ms(nd), _um_per_px(nd)
            if len(nd.shape) != 3:
                raise ValueError(f'{path.name}: expected a single-channel T x Y x X '
                                 f'movie, got dimensions {dict(nd.sizes)}')
            T, H, W = nd.shape
            n_est = len(range(0, T, DRIFT_EVERY))
            n_sub = len(range(0, T, F0_SUBSAMPLE))
            bar = progress(4 * T + n_est + n_sub, f'{desc} | reading')
            raw = np.empty((T, H, W), nd.dtype)
            for i, fr in enumerate(_iter_frames(nd)):
                raw[i] = fr
                bar.update(1)

        def frame(i):
            return raw[i].astype(np.float32)

        # -- rigid drift: phase correlation vs frame 0
        bar.set_description(f'{desc} | drift')
        ref = frame(0)
        est = np.arange(0, T, DRIFT_EVERY)
        sh_est = np.empty((len(est), 2))
        for k, i in enumerate(est):
            sh_est[k] = phase_cross_correlation(ref, frame(i), upsample_factor=1,
                                                normalization=None)[0]
            bar.update(1)
        shifts = np.zeros((T, 2))
        for c in range(2):
            shifts[:, c] = np.interp(np.arange(T), est, sh_est[:, c])

        def aligned(i):                                 # drift-corrected frame i
            return np.roll(frame(i), (-int(round(shifts[i, 0])),
                                      -int(round(shifts[i, 1]))), axis=(0, 1))

        # -- bleaching: exponential fit to log(frame median), t > 60 s
        bar.set_description(f'{desc} | bleaching')
        meds = []
        for s in range(0, T, CH):
            meds.append(np.median(raw[s:s + CH].reshape(-1, H * W)
                                  .astype(np.float32), axis=1))
            bar.update(len(meds[-1]))
        frame_med = np.concatenate(meds)
        curve = bleach_curve(frame_med, frame_ms, warn=True)

        # -- per-pixel F0 (20th percentile on a 1-in-3 frame subsample)
        bar.set_description(f'{desc} | F0')
        sub = np.empty((n_sub, H, W), np.float32)
        for k, i in enumerate(range(0, T, F0_SUBSAMPLE)):
            sub[k] = aligned(i) / curve[i]
            bar.update(1)
        F0 = np.percentile(sub, F0_PERCENTILE, axis=0)
        del sub

        # -- activity map: temporal SD of dF/F, gaussian smoothed
        bar.set_description(f'{desc} | activity map')
        acc = np.zeros((H, W), np.float64)
        acc2 = np.zeros((H, W), np.float64)
        for s in range(0, T, CH):
            e = min(s + CH, T)
            blk = np.empty((e - s, H, W), np.float32)
            for k, i in enumerate(range(s, e)):
                blk[k] = aligned(i)
                bar.update(1)
            blk /= curve[s:e][:, None, None]
            dff = (blk - F0) / (F0 + 1e-6)
            acc += dff.sum(0)
            acc2 += (dff ** 2).sum(0)
            del blk, dff
        mean_map = (acc / T).astype(np.float32)     # mean dF/F (stored as mean_img)
        var_map = (acc2 / T - mean_map.astype(np.float64) ** 2).astype(np.float32)
        act = ndi.gaussian_filter(np.sqrt(np.maximum(var_map, 0)), ACT_SIGMA)

        # -- segmentation
        lbl = segment(act)
        n = int(lbl.max())
        masks = [lbl == r for r in range(1, n + 1)]
        areas = np.array([m.sum() for m in masks], float)

        # -- per-ROI traces (bleach-normalized relative fluorescence)
        bar.set_description(f'{desc} | traces')
        traces = np.full((n, T), np.nan, np.float32)
        for s in range(0, T, CH):
            e = min(s + CH, T)
            blk = np.empty((e - s, H, W), np.float32)
            for k, i in enumerate(range(s, e)):
                blk[k] = aligned(i)
                bar.update(1)
            blk /= curve[s:e][:, None, None]
            for j, m_ in enumerate(masks):
                traces[j, s:e] = blk[:, m_].mean(axis=1)
            del blk
        bar.set_description(f'{desc} | done, {n} ROIs')

        return dict(labels=lbl.astype(np.uint16), traces=traces, areas=areas,
                    frame_med=frame_med, shifts=shifts, frame_ms=frame_ms,
                    um_per_px=um_px, mean_img=mean_map.astype(np.float16))
    finally:
        if bar is not None:
            bar.close()


def segment(act):
    thr = threshold_otsu(act)
    mask = act > thr
    lbl, _ = ndi.label(mask)
    sizes = np.bincount(lbl.ravel())
    keep = np.where((sizes[1:] >= ROI_SIZE[0]) &
                    (sizes[1:] <= ROI_SIZE[1]))[0] + 1
    if len(keep) == 0 or mask.mean() > FALLBACK_MAX_FRAC:     # fallback
        thr = np.percentile(act, FALLBACK_PCTL)
        mask = act > thr
        lbl, _ = ndi.label(mask)
        sizes = np.bincount(lbl.ravel())
        keep = np.where((sizes[1:] >= ROI_SIZE[0]) &
                        (sizes[1:] <= ROI_SIZE[1]))[0] + 1
    lbl = np.isin(lbl, keep) * lbl
    return relabel(lbl)


def relabel(lbl):
    """Sequential ROI index = position in sorted label-value order.
    Traces row j belongs to sequential ROI j+1."""
    vals = np.unique(lbl)
    vals = vals[vals > 0]
    new = np.zeros_like(lbl)
    for k, v in enumerate(vals, 1):
        new[lbl == v] = k
    return new


def load_recording(s, cond, force=False):
    """Cached preprocessing; redone when settings or the ND2 file changed."""
    path = s.files[cond]
    cache_dir = path.parent / 'cache'                 # next to the ND2 file
    f = cache_dir / (path.stem + '_proc.npz')
    fp = cache_fingerprint(path)
    reason = None
    if force:
        reason = '--force'
    elif not f.exists():
        reason = 'no cache yet'
    else:
        try:
            with np.load(f) as z:
                old = str(z['fingerprint']) if 'fingerprint' in z.files else None
        except Exception:
            old = None
        if old != fp:
            reason = 'settings or ND2 file changed since the cache was made'
    if reason:
        log(f'  {COND_TITLE[cond]}: processing {path.name}  ({reason})')
        d = preprocess(path, f'{s.label} {cond}')
        d['fingerprint'] = np.array(fp)
        # Written in place (no temp-file rename, which Dropbox can block on
        # Windows). A half-written cache fails to load next time and is simply
        # rebuilt, so this is safe. Failing to cache never stops the analysis.
        try:
            cache_dir.mkdir(parents=True, exist_ok=True)
            _retry(lambda: np.savez_compressed(f, **d))
        except OSError as e:
            log(f'  WARNING: could not save the cache for {path.name} ({e}). '
                'Continuing; this recording will be reprocessed next run.')
        stale = f.with_suffix('.tmp.npz')           # left by an earlier version
        if stale.exists():
            try:
                stale.unlink()
            except OSError:
                pass
    else:
        log(f'  {COND_TITLE[cond]}: cache is current ({f.name})')
        with np.load(f) as z:
            d = {k: z[k] for k in z.files}
    d['frame_ms'] = float(d['frame_ms'])
    d['um_per_px'] = float(d['um_per_px'])
    return d


# ----------------------------------------------------------------------------
# 3. Event detection and choice of the active neuron
# ----------------------------------------------------------------------------
def detect_events(trace, frame_ms):
    """z > EVENT_Z on MAD noise of the 3-s-rolling-median-detrended trace;
    refractory REFRACTORY_FRAMES; returns event times in seconds."""
    win = int(round(DETREND_S * 1000 / frame_ms)) | 1
    base = ndi.median_filter(trace, size=win, mode='nearest')
    resid = trace - base
    sd = 1.4826 * np.nanmedian(np.abs(resid - np.nanmedian(resid)))
    z = resid / (sd + 1e-9)
    above = np.where(z > EVENT_Z)[0]
    ev = []
    if len(above):
        s = p = above[0]
        for i in above[1:]:
            if i - p <= REFRACTORY_FRAMES:
                p = i
            else:
                ev.append((s + p) // 2)
                s = p = i
        ev.append((s + p) // 2)
    return np.asarray(ev) * frame_ms / 1000


def pick_active_roi(s, ev_stretch):
    """ROI with the most events in the first BURST_S s of held stretch
    (ties: most events overall), unless pinned in ACTIVE_ROI_OVERRIDE."""
    n = len(ev_stretch)
    if n == 0:
        raise ValueError('no neurons were segmented in the held-stretch recording')
    score = [(int((e <= BURST_S).sum()), len(e)) for e in ev_stretch]
    order = sorted(range(n), key=lambda j: score[j], reverse=True)
    ranking = ', '.join(f'ROI {j + 1}: {score[j][0]}' for j in order[:4])
    if s.name in ACTIVE_ROI_OVERRIDE:
        roi = int(ACTIVE_ROI_OVERRIDE[s.name])
        if not 1 <= roi <= n:
            raise ValueError(f'ACTIVE_ROI_OVERRIDE sets ROI {roi}, but held stretch '
                             f'has {n} ROIs')
        return roi, 'set by hand in ACTIVE_ROI_OVERRIDE', ranking
    rule = f'most events in the first {BURST_S:.0f} s of held stretch'
    if score[order[0]][0] == 0:
        rule += ' (none fired then; most events overall)'
    return order[0] + 1, rule, ranking


# ----------------------------------------------------------------------------
# 4. Cross-recording registration (rotation search + synthetic-dot mapping)
# ----------------------------------------------------------------------------
def ncc(a, b):
    va, vb = a.std(), b.std()
    return float(((a - a.mean()) * (b - b.mean())).mean() / (va * vb))


def rot_search(img_src, img_ref, bar=None):
    """Best (ncc, angle, shift, sign) aligning src onto ref by brute rotation
    search in 3-deg steps with phase-correlation translation."""
    best = None
    for ang in ANGLES:
        rot = imrotate(img_src, ang, order=1)
        sh = phase_cross_correlation(img_ref, rot, normalization=None)[0]
        for sgn in (1, -1):
            r = ndi.shift(rot, sgn * sh, order=1)
            cc = ncc(img_ref, r)
            if best is None or cc > best[0]:
                best = (cc, ang, sh, sgn)
        if bar is not None:
            bar.update(1)
    return best   # align: ref ~ ndi.shift(imrotate(src, ang), sgn*sh)


def map_point(p_yx, ang, sh, sgn, shape, inverse=False):
    """Map a point with the SAME image ops rot_search used (calibrated with a
    synthetic dot; avoids sign-convention errors).

    inverse=False: src -> ref, ops shift(rotate(dot, ang), sgn*sh)
    inverse=True:  ref -> src, the exact inverse: rotate(shift(dot, -sgn*sh), -ang)
    """
    H, W = shape
    dot = np.zeros((H, W), np.float32)
    yi, xi = int(round(p_yx[0])), int(round(p_yx[1]))
    dot[max(0, yi - 1):yi + 2, max(0, xi - 1):xi + 2] = 1
    if inverse:
        out = imrotate(ndi.shift(dot, -sgn * sh, order=1), -ang, order=1)
    else:
        out = ndi.shift(imrotate(dot, ang, order=1), sgn * sh, order=1)
    out[:12] = out[-12:] = 0          # remove border-wrapped mass
    out[:, :12] = out[:, -12:] = 0
    if out.max() <= 0:
        raise ValueError(f'point (y={p_yx[0]:.0f}, x={p_yx[1]:.0f}) maps outside '
                         'the field of view')
    return np.array(np.unravel_index(np.argmax(out), out.shape), float)


def site_context(lbl, site_yx):
    """Nearest ROI (by centroid distance) and ROIs overlapping the site disc."""
    n = int(lbl.max())
    H, W = lbl.shape
    yy, xx = np.mgrid[0:H, 0:W]
    disc = (yy - site_yx[0]) ** 2 + (xx - site_yx[1]) ** 2 <= DISC_R ** 2
    hit = np.unique(lbl[disc])
    hit = hit[hit > 0]
    if n == 0:
        return dict(nearest_px=np.nan, nearest_roi=0, overlap=[])
    cents = np.array(ndi.center_of_mass(np.ones_like(lbl), lbl, range(1, n + 1)))
    dist = np.hypot(cents[:, 0] - site_yx[0], cents[:, 1] - site_yx[1])
    return dict(nearest_px=float(dist.min()), nearest_roi=int(dist.argmin() + 1),
                overlap=[int(h) for h in hit])


def site_note(ctx, um_px=np.nan, sep='; '):
    if ctx is None:
        return 'site maps outside the field of view'
    if ctx['overlap']:
        return 'overlaps ROI ' + ', '.join(map(str, ctx['overlap']))
    d = ctx['nearest_px']
    if not np.isfinite(d):
        return 'no neurons segmented in this recording'
    dist = f'{d:.0f} px' + (f' ({d * um_px:.0f} µm)' if np.isfinite(um_px) else '')
    return f'no neuron segmented here{sep}nearest ROI {dist} away'


def locate_sites(D, roi, bar):
    """Register held stretch and post release onto baseline, map the active
    ROI's centroid into each recording, and describe each site. A site that
    cannot be mapped is None; weak registrations are flagged, not hidden."""
    shapes = {c: D[c]['mean_img'].shape for c in CONDS}
    if len(set(shapes.values())) > 1:
        raise ValueError(f'image sizes differ between recordings: {shapes}')
    lbl_s = D['stretch']['labels']
    c_st = np.array(ndi.center_of_mass(np.ones_like(lbl_s), lbl_s, roi))
    ref = D['baseline']['mean_img'].astype(np.float32)
    reg_s = rot_search(D['stretch']['mean_img'].astype(np.float32), ref, bar)
    reg_p = rot_search(D['post']['mean_img'].astype(np.float32), ref, bar)
    warnings = []
    q_b = q_p = None
    try:
        q_b = map_point(c_st, *reg_s[1:], ref.shape)              # stretch -> baseline
    except ValueError as e:
        warnings.append(f'baseline site not available: active neuron {e}')
    if q_b is not None:
        try:
            q_p = map_point(q_b, *reg_p[1:], ref.shape, inverse=True)  # -> post
        except ValueError as e:
            warnings.append(f'post-release site not available: baseline site {e}')
    weak = {c: reg[0] < REG_MIN_NCC for c, reg in (('stretch', reg_s), ('post', reg_p))}
    for c, reg in (('stretch', reg_s), ('post', reg_p)):
        if weak[c]:
            warnings.append(f'{COND_TITLE[c].lower()} -> baseline registration is '
                            f'uncertain (NCC {reg[0]:.2f} < {REG_MIN_NCC:.2f})')
    return dict(sites={'baseline': q_b, 'stretch': c_st, 'post': q_p},
                reg={'stretch': reg_s, 'post': reg_p},
                uncertain={'baseline': weak['stretch'],
                           'post': weak['stretch'] or weak['post']},
                ctx={c: (site_context(D[c]['labels'], q) if q is not None else None)
                     for c, q in (('baseline', q_b), ('post', q_p))},
                warnings=warnings)


# ----------------------------------------------------------------------------
# 5. Site trace: fluorescence at a fixed disc, drift-corrected
# ----------------------------------------------------------------------------
def site_trace(path, d, site_yx, bar, disc_r=DISC_R):
    shifts = d['shifts']
    curve = bleach_curve(d['frame_med'], d['frame_ms'])
    with nd2.ND2File(str(path)) as nd:
        T, H, W = nd.shape
        yy, xx = np.mgrid[0:H, 0:W]
        disc = (yy - site_yx[0]) ** 2 + (xx - site_yx[1]) ** 2 <= disc_r ** 2
        out = np.empty(T, np.float32)
        for i, fr in enumerate(_iter_frames(nd)):
            f = np.roll(fr, (-int(round(shifts[i, 0])),
                             -int(round(shifts[i, 1]))), axis=(0, 1))
            out[i] = f[disc].mean()
            bar.update(1)
    return out / curve


def dff_display(trace, frame_ms):
    """Rolling 20th-percentile F0 (bleach-safe) dF/F0 (%) for display."""
    win = int(round(F0_WIN_S * 1000 / frame_ms)) | 1
    F0 = ndi.percentile_filter(trace, percentile=20, size=win, mode='nearest')
    return (trace - F0) / F0 * 100


def overlay_data(D, traces):
    """Time, dF/F0 and smoothed dF/F0 per condition, over the plotted window."""
    out = {}
    for c in CONDS:
        if traces.get(c) is None:              # site could not be mapped
            out[c] = None
            continue
        fms = D[c]['frame_ms']
        tt = np.arange(len(traces[c])) * fms / 1000
        dff = dff_display(traces[c], fms)
        sm = ndi.uniform_filter1d(dff, SMOOTH_FRAMES)
        m = tt <= RASTER_S + 0.5
        out[c] = (tt[m], dff[m], sm[m])
    return out


# ----------------------------------------------------------------------------
# 6. Figures
# ----------------------------------------------------------------------------
_FONT = None


def _style():
    global _FONT
    if _FONT is None:
        have = {f.name for f in font_manager.fontManager.ttflist}
        _FONT = next((n for n in ('Liberation Sans', 'Arial', 'Helvetica',
                                  'DejaVu Sans') if n in have), 'sans-serif')
    plt.rcParams.update({'font.family': _FONT, 'svg.fonttype': 'none',
                         'pdf.fonttype': 42, 'ps.fonttype': 42})


def _panel(ax, letter, x=-0.035, y=1.0):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=15,
            fontweight='bold', ha='right', va='bottom')


def _nice_length(target):
    steps = [1, 2, 5, 10, 20, 25, 50, 100, 200, 250, 500, 1000]
    return max([v for v in steps if v <= target] or [steps[0]])


def fig_raster(s, E, roi):
    notes = {**DEFAULT_NOTES, **SAMPLE_NOTES.get(s.name, {})}
    _style()
    fig, axes = plt.subplots(3, 1, figsize=(11, 7.4), sharex=True)
    n_burst = n_stretch = 0
    for ax, letter, c in zip(axes, 'ABC', CONDS):
        shown = [e[e <= RASTER_S] for e in E[c]]
        n = len(shown)
        for j, ev in enumerate(shown):
            ax.plot(ev, np.full(len(ev), -j), '|', color=COL[c], ms=9, mew=1.2)
        n_ev = sum(len(e) for e in shown)
        n_act = sum(len(e) > 0 for e in shown)
        if c == 'stretch':
            n_stretch = n
            n_burst = sum(bool(np.any(e <= BURST_S)) for e in shown)
        ax.set_ylim(-max(n, 1) - 0.5, 3.2)
        step = 1 if n <= 25 else 5
        ticks = list(range(0, n, step))
        ax.set_yticks([-j for j in ticks])
        ax.set_yticklabels([str(j + 1) for j in ticks], fontsize=7)
        if c == 'stretch' and (roi - 1) in ticks:
            lab = ax.get_yticklabels()[ticks.index(roi - 1)]
            lab.set_color(COL['stretch'])
            lab.set_fontweight('bold')
        ax.set_ylabel('ROI', fontsize=9)
        ax.set_title(f'{COND_TITLE[c]} — {n_ev} events, {n_act}/{n} neurons active',
                     fontsize=10, loc='left', pad=6)
        _panel(ax, letter, x=-0.045)
        ax.spines[['top', 'right']].set_visible(False)
    axes[1].axvspan(0, BURST_S, color=COL['stretch'], alpha=0.08)
    axes[1].text(BURST_S / 2, 2.2,
                 notes['burst_label'].format(k=n_burst, n=n_stretch, s=BURST_S),
                 fontsize=9, color=COL['stretch'], ha='center')
    if notes['baseline_note']:
        axes[0].text(RASTER_S / 2, 2.2, notes['baseline_note'], fontsize=9,
                     color=COL['baseline'], ha='center')
    if notes['post_span']:
        a, b = notes['post_span']
        axes[2].axvspan(a, b, color=COL['post'], alpha=0.08)
        if notes['post_note']:
            axes[2].text((a + b) / 2, 2.2, notes['post_note'], fontsize=9,
                         color=COL['post'], ha='center')
    axes[2].set_xlabel('Time (s)')
    axes[2].set_xlim(0, RASTER_S)
    fig.suptitle(f'{s.title}: pSN calcium transient raster{notes["title_suffix"]}',
                 fontsize=12)
    fig.text(0.99, 0.005, f'Ticks: detected transients (z > {EVENT_Z:g}). '
             f'Active neuron (ROI {roi}) in red on the held-stretch axis.',
             fontsize=7, color='#777777', ha='right', va='bottom')
    fig.tight_layout(rect=[0, 0.015, 1, 0.96])
    return fig


def fig_overlay(s, D, ov, roi, S, E):
    ev = E['stretch'][roi - 1]
    n_ev, n50 = len(ev), int((ev <= BURST_S).sum())
    burst_txt = (f'all in first {BURST_S:.0f} s' if n_ev and n50 == n_ev
                 else f'{n50} in first {BURST_S:.0f} s')
    def site_label(c):
        if S['sites'][c] is None:
            return f'{COND_TITLE[c]}: site maps outside the field of view (no trace)'
        txt = f'{COND_TITLE[c]} (site trace; {site_note(S["ctx"][c]).split(";")[0]})'
        return txt + (' — registration uncertain' if S['uncertain'][c] else '')

    labels = {'baseline': site_label('baseline'),
              'stretch': f'Held stretch (ROI {roi}: {n_ev} transients, {burst_txt})',
              'post': site_label('post')}
    smooth_s = SMOOTH_FRAMES * D['stretch']['frame_ms'] / 1000
    _style()
    fig, ax = plt.subplots(figsize=(11, 4.4))
    for c in CONDS:
        if ov[c] is None:
            ax.plot([], [], lw=1.6, ls='--', color=COL[c], label=labels[c])
            continue
        tt, _, sm = ov[c]
        ax.plot(tt, sm, lw=1.6, color=COL[c], label=labels[c])
    ax.axhline(0, color='k', lw=0.5, ls=':')
    ax.set_xlabel('Time (s)')
    ax.set_ylabel('$\\Delta$F/F$_0$ (%)')
    ax.set_xlim(0, RASTER_S)
    ax.set_title(f'{s.title}: stretch-activated site (ROI {roi}) across conditions '
                 f'({smooth_s:.0f} s smooth)')
    ax.legend(frameon=False, loc='upper right', fontsize=8)
    ax.spines[['top', 'right']].set_visible(False)
    fig.text(0.99, 0.005, f'F$_0$ = rolling 20th percentile ({F0_WIN_S:g} s). '
             f'Site traces: {DISC_R}-px-radius disc at the mapped site.',
             fontsize=7, color='#777777', ha='right', va='bottom')
    fig.tight_layout(rect=[0, 0.02, 1, 1])
    return fig


def fig_location(s, D, roi, S, E):
    ev = E['stretch'][roi - 1]
    dur = D['stretch']['traces'].shape[1] * D['stretch']['frame_ms'] / 1000
    _style()
    fig, axes = plt.subplots(1, 3, figsize=(15, 5.3))
    for ax, letter, c in zip(axes, 'ABC', CONDS):
        d = D[c]
        site = S['sites'][c]
        um = d['um_per_px']
        img = np.log1p(np.maximum(d['mean_img'].astype(float), -0.99))
        ax.imshow(img, cmap='gray')
        H, W = img.shape
        if c == 'stretch':
            lbl = d['labels']
            for r in range(1, int(lbl.max()) + 1):
                ys, xs = np.where(lbl == r)
                ax.plot(xs, ys, '.', ms=0.4, color='#FFD24D',
                        alpha=0.35 if r != roi else 1.0)
            ys, xs = np.where(lbl == roi)
            ax.plot(xs, ys, '.', ms=0.8, color=COL['stretch'])
            col, mec = COL['stretch'], 'red'
            text = (f'ROI {roi} (active neuron)\n'
                    f'{len(ev)} events @ {len(ev) / dur:.2f}/s')
        else:
            col = mec = COL[c]
            note = site_note(S['ctx'][c], um, sep=';\n')
            text = f'mapped site of ROI {roi}\n({note})'
        box = dict(boxstyle='round,pad=0.3', fc='white', ec='none', alpha=0.85)
        if site is None:
            ax.text(0.5, 0.5, f'site of ROI {roi}\nmaps outside this field of view',
                    transform=ax.transAxes, ha='center', va='center', fontsize=9,
                    color=col, bbox=box)
        else:
            ax.plot(site[1], site[0], 'o', ms=16, mfc='none', mec=mec, mew=2)
            right = site[1] > W / 2
            lower = site[0] > H / 2
            ax.annotate(text, xy=(site[1], site[0]),
                        xytext=(-28 if right else 28, 55 if lower else -55),
                        textcoords='offset points', fontsize=9, color=col,
                        ha='right' if right else 'left', va='center', bbox=box,
                        arrowprops=dict(arrowstyle='->', color=col, lw=1))
        if np.isfinite(um):
            L_um = _nice_length(W * um * 0.2)
            L_px = L_um / um
            x0, y0 = W * 0.95 - L_px, H * 0.93
            ax.plot([x0, x0 + L_px], [y0, y0], color='white', lw=3,
                    solid_capstyle='butt')
            ax.text(x0 + L_px / 2, y0 - H * 0.025, f'{L_um:g} µm', color='white',
                    ha='center', va='bottom', fontsize=8)
        ax.set_xlim(-0.5, W - 0.5)
        ax.set_ylim(H - 0.5, -0.5)
        if c != 'stretch' and S['uncertain'][c]:
            ax.set_title(f'{COND_TITLE[c]}\nregistration uncertain: check by eye',
                         fontsize=10, color='#B35C00')
        else:
            ax.set_title(COND_TITLE[c], fontsize=10)
        _panel(ax, letter, x=-0.02, y=1.01)
        ax.set_xticks([])
        ax.set_yticks([])
    fig.suptitle(f'{s.title}: where the active neuron (ROI {roi}) was found and '
                 'where its site maps', fontsize=12)
    fig.text(0.99, 0.01, 'Images: mean ΔF/F$_0$ per recording (log scale). '
             'Yellow: ROIs segmented in held stretch. Circle: site of the active '
             'neuron, mapped by rotation + shift registration to baseline.',
             fontsize=7, color='#777777', ha='right', va='bottom')
    fig.tight_layout(rect=[0, 0.03, 1, 0.95])
    return fig


def save_fig(fig, s, name, pdf, written):
    for ext, kw in (('svg', {}), ('png', {'dpi': PNG_DPI})):
        p = _out_path(s.out(f'{name}.{ext}'))
        _retry(lambda: fig.savefig(p, **kw))
        written.append(p.name)
    pdf.savefig(fig)
    plt.close(fig)


# ----------------------------------------------------------------------------
# 7. Data export (Excel workbook, or CSV files without openpyxl)
# ----------------------------------------------------------------------------
def _r(v, nd=3):
    v = float(v)
    return round(v, nd) if np.isfinite(v) else None


def build_tables(s, D, E, roi, rule, S, ov):
    um = D['baseline']['um_per_px']
    tables = []

    # -- About
    rows = [['Sample', s.title], ['Output folder', str(s.folder)],
            ['Generated', datetime.now().strftime('%Y-%m-%d %H:%M')],
            ['Script', f'{SCRIPT_NAME} v{SCRIPT_VERSION}'],
            ['Files chosen via', s.source]]
    for c in CONDS:
        d = D[c]
        T = d['traces'].shape[1]
        rows += [[f'{COND_TITLE[c]}: file', str(s.files[c])],
                 [f'{COND_TITLE[c]}: recording',
                  f'{T} frames, {T * d["frame_ms"] / 1000:.1f} s, '
                  f'{1000 / d["frame_ms"]:.2f} Hz'],
                 [f'{COND_TITLE[c]}: ROIs segmented', int(d['traces'].shape[0])]]
    rows += [['Pixel size (µm/px)', _r(um, 4) if np.isfinite(um) else 'not in file'],
             ['Active neuron (held stretch)', f'ROI {roi}'],
             ['Active neuron chosen by', rule]]
    for c in ('stretch', 'post'):
        cc, ang, sh, sgn = S['reg'][c]
        rows.append([f'Registration, {COND_TITLE[c].lower()} onto baseline',
                     f'rotation {ang:+.0f} deg, shift (y, x) = '
                     f'({sgn * sh[0]:+.0f}, {sgn * sh[1]:+.0f}) px, NCC {cc:.2f}'])
    rows += [['WARNING', w] for w in S['warnings']] or [['Warnings', 'none']]
    rows += [['', ''], ['SETTINGS', ''],
             ['Transient detection', f'z > {EVENT_Z:g} on MAD noise of the trace '
              f'minus a {DETREND_S:g}-s rolling median; {REFRACTORY_FRAMES}-frame '
              'refractory'],
             ['Bleach correction', 'single exponential fitted to the frame median '
              f'for t > {BLEACH_FIT_START_S:g} s'],
             ['Display ΔF/F0', f'F0 = rolling 20th percentile over {F0_WIN_S:g} s; '
              f'smoothing {SMOOTH_FRAMES} frames'],
             ['ROI size filter', f'{ROI_SIZE[0]}-{ROI_SIZE[1]} px²'],
             ['Site-trace disc radius', f'{DISC_R} px'],
             ['Windows', f'figures show 0-{RASTER_S:g} s; burst counts use the '
              f'first {BURST_S:g} s'],
             ['', ''], ['SHEETS', ''],
             ['Fig1_ROI_summary', 'one row per ROI and recording: size, position, '
              'event counts and rate'],
             ['Fig1_event_times', 'every detected transient (time of event centre)'],
             ['Fig2_overlay_traces', 'the three traces plotted in Fig. 2, raw and '
              'smoothed ΔF/F0 (%)'],
             ['Fig3_sites', 'where the active neuron sits in each recording and '
              'how it was mapped'],
             ['ROI_traces_<recording>', 'bleach-corrected fluorescence of every ROI, '
              'every frame (input to transient detection)']]
    tables.append(dict(name='About', header=['Item', 'Value'], rows=rows,
                       widths=[38, 110]))

    # -- Fig 1: ROI summary and event times
    rows, ev_rows = [], []
    for c in CONDS:
        d = D[c]
        lbl = d['labels']
        n = int(lbl.max())
        dur = d['traces'].shape[1] * d['frame_ms'] / 1000
        cents = (np.array(ndi.center_of_mass(np.ones_like(lbl), lbl, range(1, n + 1)))
                 if n else np.zeros((0, 2)))
        for j in range(n):
            ev = E[c][j]
            rows.append([COND_TITLE[c], j + 1, int(d['areas'][j]),
                         _r(cents[j, 0], 1), _r(cents[j, 1], 1),
                         int((ev <= RASTER_S).sum()), len(ev),
                         int((ev <= BURST_S).sum()), _r(len(ev) / dur, 4),
                         'yes' if c == 'stretch' and j + 1 == roi else ''])
            ev_rows += [[COND_TITLE[c], j + 1, _r(t, 3),
                         'yes' if t <= RASTER_S else 'no'] for t in ev]
    tables.append(dict(
        name='Fig1_ROI_summary',
        header=['Recording', 'ROI', 'Area (px²)', 'Centroid y (px)', 'Centroid x (px)',
                f'Events 0-{RASTER_S:g} s (as in Fig. 1)', 'Events, whole recording',
                f'Events in first {BURST_S:g} s', 'Event rate, whole recording (/s)',
                'Active neuron'],
        rows=rows, widths=[22, 6, 11, 15, 15, 26, 22, 20, 30, 14]))
    tables.append(dict(name='Fig1_event_times',
                       header=['Recording', 'ROI', 'Event time (s)',
                               f'Shown in Fig. 1 (0-{RASTER_S:g} s)'],
                       rows=ev_rows, widths=[22, 6, 15, 26]))

    # -- Fig 2: overlay traces
    smooth_s = SMOOTH_FRAMES * D['stretch']['frame_ms'] / 1000
    name = {'baseline': 'Baseline site', 'stretch': f'Held stretch ROI {roi}',
            'post': 'Post release site'}
    header = []
    for c in CONDS:
        header += [f'{COND_TITLE[c]} time (s)', f'{name[c]} ΔF/F0 (%)',
                   f'{name[c]} ΔF/F0 (%), {smooth_s:.0f} s smoothed']
    n_max = max(len(ov[c][0]) for c in CONDS if ov[c] is not None)
    rows = []
    for i in range(n_max):
        r = []
        for c in CONDS:
            if ov[c] is not None and i < len(ov[c][0]):
                tt, dff, sm = ov[c]
                r += [_r(tt[i], 4), _r(dff[i], 4), _r(sm[i], 4)]
            else:
                r += [None, None, None]
        rows.append(r)
    tables.append(dict(name='Fig2_overlay_traces', header=header, rows=rows,
                       widths=[16, 24, 34] * 3))

    # -- Fig 3: sites
    rows = []
    for c in CONDS:
        site = S['sites'][c]
        y, x = (None, None) if site is None else (_r(site[0], 1), _r(site[1], 1))
        if c == 'stretch':
            how, reg, ctx = f'centroid of ROI {roi}', ['', '', '', ''], None
        else:
            src = 'held stretch' if c == 'baseline' else 'baseline'
            how = (f'mapped from {src}' if site is not None
                   else 'maps outside the field of view')
            if site is not None and S['uncertain'][c]:
                how += ' (registration uncertain)'
            cc, ang, sh, sgn = S['reg']['stretch' if c == 'baseline' else 'post']
            reg = [_r(ang, 0), _r(sgn * sh[0], 1), _r(sgn * sh[1], 1), _r(cc, 3)]
            ctx = S['ctx'][c]
        rows.append([COND_TITLE[c], y, x, how] + reg + (
            [ctx['nearest_roi'] or '', _r(ctx['nearest_px'], 1),
             _r(ctx['nearest_px'] * um, 1) if np.isfinite(um) else None,
             ', '.join(map(str, ctx['overlap'])) or 'none']
            if ctx else ['', '', '', '']))
    tables.append(dict(
        name='Fig3_sites',
        header=['Recording', 'Site y (px)', 'Site x (px)', 'How found',
                'Registration rotation (deg)', 'Registration shift y (px)',
                'Registration shift x (px)', 'Registration NCC',
                'Nearest ROI', 'Distance to nearest ROI centroid (px)',
                'Distance to nearest ROI centroid (µm)',
                f'ROIs inside the {DISC_R}-px site disc'],
        rows=rows, widths=[22, 12, 12, 26, 18, 18, 18, 16, 12, 22, 22, 22]))

    # -- all ROI traces
    for c in CONDS:
        d = D[c]
        tr = d['traces']
        tt = np.arange(tr.shape[1]) * d['frame_ms'] / 1000
        rows = [[_r(tt[i], 4)] + [_r(v, 3) for v in tr[:, i]]
                for i in range(tr.shape[1])]
        tables.append(dict(
            name=f'ROI_traces_{c}',
            header=['Time (s)'] + [f'ROI {j + 1} F, bleach-corrected (a.u.)'
                                   for j in range(tr.shape[0])],
            rows=rows, widths=[10] + [16] * tr.shape[0]))
    return tables


def write_workbook(path, tables, bar):
    wb = openpyxl.Workbook(write_only=True)
    bold = Font(bold=True)
    for t in tables:
        ws = wb.create_sheet(t['name'])
        for i, w in enumerate(t['widths'], 1):
            ws.column_dimensions[get_column_letter(i)].width = w
        ws.freeze_panes = 'A2'
        hdr = []
        for h in t['header']:
            cell = WriteOnlyCell(ws, value=h)
            cell.font = bold
            hdr.append(cell)
        ws.append(hdr)
        for r in t['rows']:
            ws.append(r)
            bar.update(1)
    path = _out_path(path)
    _retry(lambda: wb.save(path))
    return path


def write_csvs(folder, tables, bar):
    folder.mkdir(parents=True, exist_ok=True)
    for t in tables:
        p = _out_path(folder / f'{t["name"]}.csv')

        def _write():
            with open(p, 'w', newline='', encoding='utf-8-sig') as fh:
                w = csv.writer(fh)
                w.writerow(t['header'])
                for r in t['rows']:
                    w.writerow(['' if v is None else v for v in r])
        _retry(_write)
        bar.update(len(t['rows']))


# ----------------------------------------------------------------------------
# 8. One sample, start to finish
# ----------------------------------------------------------------------------
def run_sample(s, force=False):
    t0 = time.time()
    D = {c: load_recording(s, c, force) for c in CONDS}
    for c in CONDS:
        d = D[c]
        log(f'    {COND_TITLE[c]:<22} {d["traces"].shape[0]:>3} ROIs, '
            f'{d["traces"].shape[1] * d["frame_ms"] / 1000:.0f} s at '
            f'{1000 / d["frame_ms"]:.1f} Hz')

    E = {c: [detect_events(tr, D[c]['frame_ms']) for tr in D[c]['traces']]
         for c in CONDS}
    roi, rule, ranking = pick_active_roi(s, E['stretch'])
    log(f'  Active neuron: ROI {roi} ({rule})')
    log(f'    events in first {BURST_S:.0f} s: {ranking}')

    with progress(2 * len(ANGLES), f'{s.label} | registering recordings',
                  'angles') as bar:
        S = locate_sites(D, roi, bar)
    for c in ('stretch', 'post'):
        cc, ang, sh, sgn = S['reg'][c]
        log(f'    {COND_TITLE[c]} -> baseline: rotation {ang:+.0f} deg, shift '
            f'({sgn * sh[0]:+.0f}, {sgn * sh[1]:+.0f}) px, NCC {cc:.2f}')
    for c in ('baseline', 'post'):
        log(f'    {COND_TITLE[c]} site: '
            f'{site_note(S["ctx"][c], D[c]["um_per_px"])}')
    for w in S['warnings']:
        log(f'  WARNING: {w}')

    avail = [c for c in ('baseline', 'post') if S['sites'][c] is not None]
    site_tr = {}
    if avail:
        n_frames = sum(D[c]['traces'].shape[1] for c in avail)
        with progress(n_frames, f'{s.label} | site traces') as bar:
            for c in avail:
                site_tr[c] = site_trace(s.files[c], D[c], S['sites'][c], bar)
    ov = overlay_data(D, {'baseline': site_tr.get('baseline'),
                          'stretch': D['stretch']['traces'][roi - 1],
                          'post': site_tr.get('post')})

    written = []
    pdf_path = _out_path(s.out('all_figures.pdf'))
    meta = {'Title': f'{s.title}: stretch-response figures',
            'Subject': 'Calcium transients: baseline, held stretch, post release',
            'Creator': f'{SCRIPT_NAME} v{SCRIPT_VERSION}'}
    with progress(3, f'{s.label} | figures', 'figures') as bar, \
            _retry(lambda: PdfPages(pdf_path, metadata=meta)) as pdf:
        save_fig(fig_raster(s, E, roi), s, 'Fig1_raster', pdf, written)
        bar.update(1)
        save_fig(fig_overlay(s, D, ov, roi, S, E), s, 'Fig2_active_neuron_overlay',
                 pdf, written)
        bar.update(1)
        save_fig(fig_location(s, D, roi, S, E), s, 'Fig3_active_roi_location',
                 pdf, written)
        bar.update(1)
    written.append(pdf_path.name)

    tables = build_tables(s, D, E, roi, rule, S, ov)
    with progress(sum(len(t['rows']) for t in tables), f'{s.label} | data export',
                  'rows') as bar:
        if openpyxl is not None:
            p = write_workbook(s.out('figure_data.xlsx'), tables, bar)
            written.append(p.name)
        else:
            p = s.out('figure_data')
            write_csvs(p, tables, bar)
            written.append(p.name + '/ (CSV files)')

    mins = (time.time() - t0) / 60
    log(f'  Wrote {len(written)} files to {s.folder} ({mins:.1f} min):')
    for w in written:
        log(f'    {w}')
    return dict(active_roi=roi, active_roi_rule=rule,
                rois_baseline_stretch_post='/'.join(
                    str(D[c]['traces'].shape[0]) for c in CONDS),
                minutes=round(mins, 1), warnings='; '.join(S['warnings']),
                outputs='; '.join(written))


# ----------------------------------------------------------------------------
def parse_args(argv=None):
    ap = argparse.ArgumentParser(
        description='Stretch-response figures from ND2 recordings (any file names).')
    ap.add_argument('--baseline', help='baseline (unstretched) ND2 file')
    ap.add_argument('--stretch', help='held-stretch ND2 file')
    ap.add_argument('--post', help='post-stretch ND2 file')
    ap.add_argument('--name', help='sample name used in output names and titles')
    ap.add_argument('--manifest',
                    help='CSV with columns name, baseline, stretch, post (one sample '
                         'per row); stretch_samples.csv from an earlier run works')
    ap.add_argument('--force', action='store_true',
                    help='reprocess from the ND2 files even if the cache is current')
    ap.add_argument('--no-gui', action='store_true',
                    help='ask for the files in the terminal instead of file pickers')
    return ap.parse_args(argv)


def choose_samples(args):
    """Samples from --manifest, from --baseline/--stretch/--post, or by asking."""
    if args.manifest:
        return read_manifest(args.manifest)
    given = [c for c in CONDS if getattr(args, c)]
    if given:
        if len(given) < len(CONDS):
            sys.exit('--baseline, --stretch and --post must be given together.')
        files = {}
        for c in CONDS:
            p = _clean(getattr(args, c))
            err = check_file(p, files)
            if err:
                sys.exit(f'{COND_TITLE[c]}: {err}')
            files[c] = p
        name = (args.name or '').strip() or default_name(files, [])
        return [Sample(name, files, 'command line')], []
    samples = None if args.no_gui else pick_samples_gui()
    if samples is None:
        if not args.no_gui:
            log('(No file picker available; asking in the terminal instead.)')
        samples = pick_samples_terminal()
    return samples, []


def main(argv=None):
    args = parse_args(argv)
    samples, skipped = choose_samples(args)
    for name, why in skipped:
        log(f'Skipped {name}: {why}')
    if not samples:
        sys.exit('No complete sample (baseline + held stretch + post stretch) chosen. '
                 'Nothing to do.')

    log(f'\n{len(samples)} sample(s) to process:')
    for s in samples:
        log(describe(s))
    if _tqdm is None:
        log('(Tip: "pip install tqdm" gives nicer progress bars.)')
    if openpyxl is None:
        log('(openpyxl is not installed, so figure data is written as CSV files.)')

    t_all = time.time()
    results = []
    for i, s in enumerate(samples, 1):
        log(f'\n[{i}/{len(samples)}] {s.title}')
        rec = dict(name=s.name, **{c: str(s.files[c]) for c in CONDS},
                   last_run=datetime.now().strftime('%Y-%m-%d %H:%M'))
        try:
            rec.update(status='done', **run_sample(s, force=args.force))
        except KeyboardInterrupt:
            raise
        except Exception as e:
            log(f'  FAILED: {type(e).__name__}: {e}')
            log('  ' + traceback.format_exc().strip().replace('\n', '\n  '))
            rec.update(status=f'failed: {type(e).__name__}: {e}')
        results.append(rec)

    try:
        p = save_run_record(results)
        log(f'\nFiles and results saved in {p}\n'
            f'  (rerun unattended: python {SCRIPT_NAME} --manifest "{p}")')
    except OSError as e:
        log(f'\nCould not save {RUN_FILE} ({e}).')

    n_ok = sum(r['status'] == 'done' for r in results)
    n_fail = len(results) - n_ok
    n_warn = sum(bool(r.get('warnings')) for r in results)
    log(f'\nFinished in {_fmt_t(time.time() - t_all)}: {n_ok}/{len(samples)} '
        f'sample(s) done' + (f', {n_fail} failed' if n_fail else '')
        + (f', {len(skipped)} skipped' if skipped else '')
        + (f', {n_warn} with warnings to check' if n_warn else '') + '.')
    return 0 if n_ok == len(samples) and not skipped else 1


if __name__ == '__main__':
    sys.exit(main())
