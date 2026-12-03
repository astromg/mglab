# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

A personal astronomy research lab: a loose collection of Jupyter notebooks for photometry, stellar
population, and observatory data-quality experiments, plus one small shared Python module. There is
no test suite, no linter config, and no CI — treat this as exploratory/scratch research code, not a
packaged library.

## Environment setup

Uses `uv` with `pyproject.toml` / `uv.lock`, `requires-python = ">=3.12"`.

```
uv sync
uv run jupyter notebook   # or: jupyter lab
```

JupyterLab comes with the `notebook` dependency, so `uv run jupyter lab` starts it from `.venv`. The
`.venv` is also registered as the kernel **`mglab (.venv)`**
(`.venv/bin/python -m ipykernel install --user --name mglab`) for a JupyterLab started from elsewhere;
notebooks must use that kernel or the `.venv` `python3`.

`pyproject.toml` declares every third-party package the notebooks import (astropy, photutils, scipy,
matplotlib, ephem, tqdm, jsonschema, ipywidgets for `tqdm.notebook`, pandas, pyarrow, nats-py for `ocm/allsky/fetch_nats.py`) — keep it that
way: add new ones with `uv add <package>`, not `pip install`. `pyaraucaria` (needed by `ocm/`) is
declared too, but as an **editable path source** (`[tool.uv.sources]`: `../pyaraucaria`, i.e. the
local checkout `~/src/pyaraucaria` on branch `mgorski_dev`, where `ffs` is developed), so `uv sync`
keeps it and edits there are live. On a fresh machine clone it first
(`git clone -b mgorski_dev git@github.com:araucaria-project/pyaraucaria.git ~/src/pyaraucaria`), then
`uv sync`. Once pyaraucaria/`ffs` settles, switch the source to git or PyPI.

There are no build, lint, or test commands — nothing in the repo defines them.

## Layout

- Top-level `*.ipynb` — one notebook per investigation, independent of each other unless noted below.
  Notable ones:
  - `photometry.ipynb`, `cosmic_ray_detection.ipynb`, `satelite_detection.ipynb` — image-level
    analysis on FITS frames using `astropy` + `photutils`/`scipy.ndimage` (source detection, PSF
    photometry, artifact rejection). `hot_piksel_detection.ipynb` is an empty placeholder.
  - `lmc_cmd.ipynb`, `red_lmc.ipynb` — near-duplicate LMC/SMC reddening notebooks (Red Clump fitting
    on a CMD, curve fitting, path-based region selection). `red_lmc.ipynb` is the more complete,
    later version; `lmc_cmd.ipynb` references `f_name`/`result_fname` without defining them and
    can't run standalone.
  - `sky_brightness.ipynb` — sky-background vs. Moon position/phase using `ephem` and
    `astropy.coordinates`.
  - `colors_trans.ipynb` — small ad hoc color-transformation snippets, Polish comments.
  - `examples.ipynb` — personal Python/astropy/Jupyter cheat-sheet (progress bars, file I/O, FITS
    I/O, coordinates), not an analysis notebook.
  - `syntax_tpg.ipynb` — currently contains unresolved git merge-conflict markers and won't parse as
    valid JSON.
- `ocm/` — OCM observatory data-quality notebooks, working on the raw frames in
  `/work/vela/oca/fits/<tel>/raw/<night>/` (`<night>` = `int(JD) - 2460000`; the date-named dirs there
  are symlinks to the numbered ones). They use `pyaraucaria.ffs` (Fast FITS Statistics) from the
  local checkout `~/src/pyaraucaria`, installed editable into `.venv` and on branch `mgorski_dev`,
  where `ffs` is under development — results from different pyaraucaria commits may not be comparable.
  - `ffs_scan.ipynb` — current one: runs the full FFS pipeline over the last N nights of one telescope
    (wk06/zb08/jk15), raw frames or ofp-reduced `*_zdf.fits` (`SOURCE`), newest first, and appends one
    row per frame (selected header cards, full header as text, all scalar `stats["frame"]`, line/star
    counts, Moon/Sun, `ffs_version` = pyaraucaria commit) to a parquet database outside the repo,
    `~/data/ffs_db/<tel>/` (raw) or `~/data/ffs_db/<tel>_zdf/` (chunked files; read with its
    `load_db(tel, source)`, which keeps the last row per frame). Re-running skips frames already there.
  - `ffs_scan.py` — the same scan as a command-line script for long unattended runs
    (`python ffs_scan.py --telescopes zb08 --sources raw zdf --nights 15`), writing the same database.
    Its functions are a copy of the notebook's, so a change to the measurement must go into both.
  - `ffs_test.ipynb`, `ocm_dqc.ipynb` — older versions of the same idea, on the old `ffs` API
    (`from ffs import FFS`, pickles of `stats` dicts). Superseded by `ffs_scan.ipynb`; the analysis
    notebook for the new database is still to be written.
  - `ocm_data_stats.ipynb` — counts science/flat frames per night for an annual observation report.
  - `frames_index.ipynb` — the frames index, shared by all OCM work (2026-11-24; replaces the one that was in
    `calibration_check/`): full header dump of all raw frames of nights `N_START..N_STOP` for the telescopes in `TELS`
    → `~/data/ocm_frames/<tel>/<night>.parquet`, one row per frame, one column per card + `file`, `night` (empty cards
    → missing; a card with mixed types in a night → text; no COMMENT/HISTORY). Skips nights already there unless
    `OVERWRITE`. `RAW_ROOT` = `/work/vela/oca/fits` (mizar) or `/data/fits` (observatory). ~0.03 s per frame on mizar.
  - `calibration_check/` — detector stability from the calibration frames (zeros, darks; flats later), notebooks only,
    no library, written simply in the user's style (the user's own cell text stays as written).
    - `calib_stack.ipynb` — **the user's working notebook (ask before editing it)**. For nights `N_START..N_STOP`
      (convention: blocks of 10 nights, e.g. 1330_1340) the zeros and darks from the frames index, then per-pixel maps of
      the zeros → `~/data/ocm_bias/<tel>/<tel>_<n1>_<n2>_{mean,std,nclip}.fits` (ADU), then of the darks minus that
      bias mean, divided by each dark's EXPTIME → `~/data/ocm_dark/<tel>/<tel>_<n1>_<n2>_{mean,std_excess,nclip}.fits`
      (ADU/s, EXPTIME only in the header; one exposure time: most darks among >= 600 s with >= 4 darks; if none, a
      message and the dark cells do nothing). Images cut in bands of `SEG` rows (memory).
      Clipping: reject |x - pixel median| > 5 x max(pixel MAD, read noise) — the floor matters, with ~10 frames the
      pixel MAD alone over-clips (std 4-6x too low in 0.3 % of pixels). `std_excess` = sqrt(std_dark² - bias_std²).
    - `calib_stack`, `bias_qc`, `dark_qc` read the frames index (`ocm/frames_index.ipynb`); their old header-scan cell
      is kept commented out.
    - `bias_view.ipynb`, `dark_view.ipynb` — one cell per map (image + histogram, limits set by hand at the top of the
      cell); `calib_trends.ipynb` — level of every stack in time, bar = per-pixel noise.
    - `bias_qc.ipynb`, `dark_qc.ipynb` — every zero / dark of one night against a reference stack: z = (frame - ref mean)
      / expected noise; offset, zsig (MAD sigma of z; ~0.93 is normal on wk06), pixels beyond +-5, cosmic groups > 10.
    - `bias_stack.ipynb`, `dark_stack.ipynb` — the earlier separate versions (median/std_mad maps, `sigma_clip`).
  - `ghost/` — anomalies (ghosts, scattered light, periodic patterns) in reduced OCM frames (`processed-ofp/science/<night>/<frame>/<frame>_zdf.fits`), started 2026-11-01. The user is learning the method step by step: keep it simple, one field at a time, **notebook text and comments in Polish for now** (the user's request).
    - `fft_basics.ipynb` — synthetic examples and their power spectra (sines, stars: one, two, random, random with ghosts, a 3x3 grid; a line, noise), why fringes and speckle appear, "donuts" (centred, decentred, with a bright spot, rotated), vignetting + dust + ghost + noise in one flat (frame-edge cross, Hann window, radial spectrum per component), how FFT orders frequencies (1D, N = 8, fftshift, rfft).
    - `fft_fields.ipynb` — six real fields from nights 1344-1345, all at once: image and its 2D power spectrum per row (`ZOOM`); no window, no radial profile.
    - `zb08_red.ipynb` — zb08 in Ic / i / z: flats, night sky raw vs `_zdf` (fringing, not removed by OFP), FFT of a flat and a star field, and the **pupil ghost** ("donut", hole ~6 % in z) over many frames: weaker with a bright high Moon, it rotates/moves with `ROT-MECH`; sections 10-12 (2026-11-03, on night-1347 dome flats at `ROT-MECH` 79.9 and the 1345 master flats): edge profile and spectrum of the hole, band correlation between filters, the first ghost model (Fourier series in angle per ring around the hole centre), 13 the ghost separated from the Ic / V colour difference and the first corrected Ic flat, 14 the all-angle test (dome), 15 the same on OFP twilight master flats Ic and z, 16 the same-star photometry against the ghost model, each with its own "Co wyszło"; overall findings of 1-9 at the end (2026-11-01).
    - `samestar_phot.py` — same-star differential photometry from the OFP `_ap.txt` of fields seen on >= 5 nights; residual vs the change of 2.5 log(flat_z / flat_r) at the star → `~/data/ghost/<tel>_<filter>_samestar.parquet` (z, Ic, r done). Result (section 9 of `zb08_red`): slope z 0.53 ± 0.11, Ic 0.22, r 0.03 against the z/r flat ratio; against the ghost model alone (section 16) z 0.89, Ic 0.96 — the ghost is almost entirely added light.
    - `zb08_rot_1356.ipynb` — (2026-11-25) the rotator series of night 1356 (twilight z at 10 angles, Ic / V at 4):
      ghost centre, polar view, round part = radial profile, SVD vs per-ring Fourier, injection test (5-7); rotation
      separation detector / tube (8) and detector / rigid tube / ghost with its own centre (9). Each section has its
      "Co wyszło".
    - `zb08_z_masters.ipynb` — (2026-11-25) the round ghost model (profile from 1356 z / V) on the 35 OFP z master flats
      of nights 1340-1368: centre per master, centre vs `ROT-MECH` (circle about the rotator axis, old-`ROT-MECH`
      offset), ghost strength, correction test → `~/data/ghost/zb08_z_ghost_profile_1356.csv`,
      `~/data/ghost/zb08_z_masters_ghost.parquet`.
    - `samestar_ghost.py` — same-star measurements of the z science frames (OFP `_ap.txt`) with the master flat OFP
      used for each frame (the flat copy in the frame directory) → `~/data/ghost/zb08_z_samestar_ghost.parquet`.
    - `zb08_z_stars.ipynb` — (2026-11-26) the ghost model tested on those stars: strength k per term / per r zone
      (sparse least squares with frame zero points and star means), stars with a stable pixel position, profile
      measured from the stars.
    - `sky_maps.py` — block-median maps (16 px) of master flats and night-sky frames (raw - zero, `_zdf`, flat used) of one filter + header values → `~/data/ghost/<tel>_<filter>_{maps.npz,frames.parquet}`; frames chosen from the frames index `~/data/ocm_frames/<tel>/`. z done (43 flats, 56 frames, nights 1290-1345).
  - `flats/flat_windows.ipynb` — (2026-11-10, Polish text at the user's request) when sky flats are possible per
    telescope / filter: TOI flat log from NATS (`tic.status.<tel>.toi.flat`, appended to `~/data/flats/flat_log.parquet`,
    the stream keeps ~30 days), sky rate model vs geometric Sun altitude, windows within TIC's exposure / ADU limits,
    7/7 sequence times, a greedy evening / morning plan, figure `~/data/flats/flat_windows.png`. Vault note
    `Domain/Instruments/OCM Sky Flat Windows.md`. Summary and how to reproduce: `flats/README.md`.
  - `allsky/` — cloud detection on the OCM allsky camera archive `/data/misc/allsky/<YYYYMMDD>/<YYYYMMDD>_HHMM.jpg`
    (NFS; UT names, ~2.4 min cadence at night, 1240x1256 JPG, effectively greyscale, burned-in overlays).
    - `allsky_lib.py` — the deliverable, to be lifted into the cloud service (conventions of `trgb_lib.py`: docstrings,
      `raise ValueError`). Frame access, camera model (`CAMERA_PARAMS`), masks, derotation, star measurement and the
      clear-sky expectation, and the method: `SkyAnalyzer.analyse` (one frame: `transp`, `star_seen`, `diff_ls_n`, star
      maps, difference map, `detections`) and `StateTracker` (state in time, `veil`); `detections(..., veil)` gives the
      observers' marks `sure` (red) and `possible` (yellow). Rebuilt 2026-10-29 (segments and old indicators removed,
      one star pass and one derotation per frame, ~0.8 s; values identical to before).
    - `allsky_case.ipynb` — the current notebook: one case (a run of frames, chosen in `CASES`) animated: the frame with
      the marks, the raw difference and the expected stars with their own detections, indicators + areas with the state
      band. `CASE = "live"` = the newest frames.
    - `allsky_regions.py` — study around the method: `RegionAnalyzer` (analyser + tracker + table row), whole nights into
      `~/data/allsky/regions/<night>.{parquet,npz,png}` (`nights`, `plot`), drawing (`draw*`), the report's `cases`, and
      the check against the telescopes (`telescopes` → `regions/telescopes.parquet`, `marks`).
    - `allsky_diff.py` — study: the difference against a clear reference frame (`reference`; one run ≤ 1 h, it keeps every
      frame in memory).
    - `allsky_calib.py` — optional clear-sky star calibration from nights the user declares clear →
      `~/data/allsky/calib/allsky_calib.npz`; by hand after cleaning or a camera change.
    - `allsky_camera.py` — fits `CAMERA_PARAMS` on bright stars of clear frames; once per camera.
    - `allsky_report.py` — the HTML report of the method as it is now → `~/data/allsky/report/allsky_report.html`.
    - `fetch_nats.py` — downloads (read-only, NATS keeps 30 days) the telescopes' zero points and raw-frame pointings into
      `~/data/allsky/nats/`.
    - `fits_*.py` — the raw FITS study (2026-11-12, `/data/misc/allsky_raw/`, kept 7 days): `fits_lib.py` (reader,
      `CAMERA_PARAMS_FITS`), `fits_photometry.py` / `fits_diff.py` per night → `~/data/allsky/fits/phot/`, then
      `fits_analyze`, `fits_local` (per-star factors), `fits_calib`, `fits_vs_telescopes` → `~/data/allsky/fits/report/`.
    - **`README.md` — the summary to keep in the repo**: data sources, method, conclusions (jpg + FITS), service status,
      how to reproduce, what can no longer be reproduced. Keep it current when the allsky work changes.
    - `~/data/allsky/attic/` — the study up to 2026-10-29 (old report HTML and scripts, `allsky_cache.py`; caches in
      `~/data/allsky/cache/`). Not used any more.
    - **Memory**: never build an astropy `Time` from a string without `format=` in per-frame code — astropy guesses the
      format by raising and catching exceptions, whose tracebacks keep the callers' frames (with the full images) in
      reference cycles (+36 MB per frame). Closed matplotlib figures need `gc.collect()`. Run heavy jobs one at a time,
      capped (`systemd-run --user --scope -p MemoryMax=6G ...`): two parallel runs OOM-crashed the laptop on 2026-10-29.
    - Times: sky positions from the file name (`frame_time`); intervals between frames from the mtimes (`frame_mtime`,
      off by 15-220 s as an absolute time).
    - Agreed with the user: reading many frames is discussed first; batches of nights are reported before going on.
    - The service `allsky_overwatch` lives in the oca_overwatch repo (v2 on this library, on `master`, not yet deployed);
      requirements in the vault note `Projects/Automation/allsky_overwatch.md`; image / mask storage is a question for
      majkelx (vault `Inbox/For majkelx — allsky_overwatch image storage (2026-10-28).md`).
- `trgb/` — Tip-of-the-Red-Giant-Branch (TRGB) distance-indicator work. See
  [`trgb/README.md`](trgb/README.md) for the theory. All reusable logic lives in `trgb_lib.py`; the
  notebooks are thin usage examples on top of it (`from trgb_lib import *`), not where the logic
  lives — don't add analysis code directly into a notebook if it belongs in the library instead.
  - `trgb_lib.py` — the one real shared module in the repo: RGB/AGB luminosity-function simulation,
    magnitude↔flux conversion, blending, photometric-error injection, completeness modeling, the RGB
    slope MLE fit, and the Local Poisson Edge Detector (LPED) + peak-quality diagnostics used to
    locate the TRGB. Also holds the older Sobel/GLOESS/MLA detectors, kept for comparison. The
    simulation half is docstringed with explicit `raise ValueError` input validation — that is the
    target style; the detection half has drifted from it (see "Current state").
  - `lf.ipynb` — walk-through of the simulation chain (RGB → AGB → blending → errors →
    completeness), one plot per stage. `filters.ipynb` — walk-through of the detection chain on a
    single simulated LF.
  - `d_param_mc.ipynb` — Monte Carlo study of the LPED `d` (half-window) parameter: repeats the
    simulate→detect chain over many realizations for a set of `d` values and compares peak height /
    TRGB error.
  - `global_param_mc.ipynb` — the same idea for the simulation parameters: a scenario says of each of
    `N_1mag`, `R`, `photometric_error` whether it is held at a number or drawn from a `[lo, hi]`
    range, all scenarios share the realizations, and each is a colour on the plot.
  - `mi0.ipynb` — unrelated to the simulation/detection code; compiles literature TRGB calibration
    values into forest plots.
- `data/` — gitignored local data dir; don't assume its contents are reproducible or committed.
- `.ipynb_checkpoints/`, `trgb/.ipynb_checkpoints/` — Jupyter autosave checkpoints, not source of truth.

## Working with notebooks

- When editing notebook code, prefer `NotebookEdit` over hand-editing the underlying JSON.
- Since there are no tests, verify numerical/plotting changes by actually re-running the affected
  cells rather than relying on static review.
- `trgb_lib.py` is imported by notebooks via `from trgb_lib import *` with the notebook's CWD on
  `sys.path` (no package install) — keep it a flat, dependency-light module (currently only
  `numpy`/`scipy`/`math`) so that pattern keeps working.

## What the TRGB work is for

`trgb/` is a **laboratory**, not the end product. The goal is to try out and compare TRGB detection
methods, and — just as importantly — to find good ways of **estimating the detection error**. That is
why several "diagnostics" exist side by side: they are under active development and are expected to
change, be replaced, or be thrown out.

The main instrument is **Monte Carlo**: simulate a luminosity function with known input parameters,
run detection on it, repeat over many realizations, and see how the recovered TRGB and its error
behave as a function of the input data. One notebook per MC case; so far there are two,
`d_param_mc.ipynb` (choice of the LPED half-window `d`) and `global_param_mc.ipynb` (the simulation
parameters `N_1mag`, `R`, `photometric_error`).

Two consequences that should drive design decisions here:

- **`trgb_lib.py` is the deliverable.** When the method settles, the library gets lifted out of this
  repo into a separate application that analyses real data. The notebooks stay behind. So the library
  must remain self-contained, portable and free of notebook-specific assumptions — and analysis logic
  belongs in it, not in a cell.
- **The notebooks are the experiments.** Each one is a case study, kept separate on purpose. Don't
  merge them or generalize one into a framework unless asked.

## How we work here

- **Language.** The user talks Polish; reply in Polish. Everything written to a file — this document,
  READMEs, docstrings, code comments, commit messages — is in **English**.
- **One session = one topic.** The user closes the session when the topic is done. There is no
  running log of sessions: "Current state" below is the only status carry-over, and it is
  **rewritten in place**, never appended to. At the end of a session (the user says e.g. "podsumuj i
  zapisz") update it to the new reality, drop what is no longer true, keep it to a few bullets. Git
  history is the record of what changed; that section is the record of where things stand.
- **The user makes the commits.** Never run `git commit`/`git push`. Say what is done and leave it
  staged-or-not for them.
- **This file is editable without asking.** Update `CLAUDE.md` whenever something here goes stale.
- **Running code is allowed** without asking — run notebook cells or scripts to verify a change.
  Read-only shell commands are pre-approved in `.claude/settings.local.json`.
- **Missing packages:** install them yourself with `uv add <package>`, no need to ask.
- **Stay in scope.** Work is scoped to `trgb/` unless the user says otherwise (`ocm/` is the other
  active area, when the user asks for it). Problems noticed
  elsewhere in the repo get mentioned, not fixed (e.g. `syntax_tpg.ipynb` has unresolved merge
  markers — leave it alone).

## Code style

- Match the user's own style; parts of this code came from an LLM, parts are hand-written, and the
  hand-written parts win as the reference. Notably: **do not break a simple statement across several
  lines** just because it is long — if it is one straightforward command, keep it on one line.
- Write code the user can read at a glance. **If a method or algorithm is not obvious, ask before
  using it** — an unfamiliar clever trick in this codebase is a defect, not a feature.
- Follow the existing conventions of `trgb/trgb_lib.py`: full docstrings and explicit `raise
  ValueError` input validation.
- **Don't silently break what already works.** Renaming a function, reordering or renaming its
  arguments, or changing what it returns breaks the user's notebooks and invalidates results they
  have already computed and understood. Propose such a change and wait for a yes; the same goes for
  quietly swapping the method behind an existing function.

## Current state (last updated: 2026-11-24)

### Where we work now (from 2026-11-24): host `mizar`, Warsaw

- OCM data is under **`/work/vela/oca`**, not `/data`: `fits/<tel>/{raw,processed-ofp}/` (iris, jk15, wk06, zb08, raw
  up to the current night), `misc/allsky/<YYYYMMDD>/` (jpg archive), `misc/synced/` (night_log, weather, ...),
  `analytic/<tel>_report.parquet`. No raw allsky FITS (`allsky_raw`) seen here. Scripts with `/data/...` paths need
  them mapped.
- Local output goes to `~/data` (= `/home/mgorski/data`), as before; it holds `ffs_db`, the frames index `ocm_frames/` (wk06 / jk15 1365-1368, zb08 1340-1368) and `ghost/` (z ghost profile, masters table). Everything else computed
  in `~/data/` (allsky, ghost, ocm_bias/dark, ocm_frames, flats) **stayed on the observatory laptop** — recompute from
  `/work/vela/oca` when needed; the READMEs (`ocm/allsky/`, `ocm/flats/`) and the vault carry the conclusions.
- `~/src/pyaraucaria` (mgorski_dev) is cloned here too. Everything in the repo is committed (790d4a1, 2026-11-14).

### `ocm/allsky/` — cloud detection (2026-10-27..11-14); details and reproduction in `ocm/allsky/README.md`

- **Method settled** (`allsky_lib.py`): expected stars from the frame's zero point → `transp`, `star_seen`, star maps;
  derotated difference → difference regions; `StateTracker` → clear / thin / cloudy / overcast + veil; marks red /
  yellow; no measurement above Sun −18 deg (auto exposure lags).
- **Production**: service `allsky_overwatch` (oca_overwatch, services01, unit `oca_allsky_overwatch`; the user deploys)
  since 2026-10-30, star part from the raw FITS since 2026-11-13 (constant zp 13.86, per-star factors; 18/21 telescope
  losses caught vs 10/21 for jpg, but only 3 cloud episodes and no Moon yet). TOI and oca_monitor show its state.
- **Camera change 2026-11-06** (RAW16 FITS, jpg rotated −39.1): the service has the new `CAMERA_PARAMS`, **mglab
  `allsky_lib.py` still has the old model** (needs a per-date model / refit with `allsky_camera.py`).
- The JPEG tone-curve correction (false marks near the Moon) is in mglab only, not in the service.
- **Next**: FITS on moonlit nights; tone curve to the service; drop the −18 deg rule with the FITS exposure; Sun term
  in `zp_clear`; clear-reference difference (`allsky_diff.py`).

### `ocm/flats/` — sky flat windows (2026-11-10); `ocm/flats/README.md`, vault `Domain/Instruments/OCM Sky Flat Windows.md`

- Sky rate model vs geometric Sun altitude from the TOI flat log (1025 frames, 10-29..11-07): wk06 / zb08 windows
  ~16-22 min per filter, all / 7 of 8 filters per session; jk15 ~11-13 min, ~4 filters. TOI's `h_sun` is up to 1.5 deg
  too high near the horizon.
- Open: why the log stops after 11-07; the sample expires from NATS ~2026-12-07 (the saved parquet is on the
  observatory laptop).

### `ocm/ghost/` — zb08 pupil ghost (2026-11-01..03, resumed 2026-11-25); vault `Domain/Instruments/zb08 Red Fringing and Pupil Ghost.md`

- Goal (user): remove the ghost from the z (then Ic) flats without spoiling the rest. **Now (2026-11-26, user): get
  the ghost model right first; OFP implementation later.** The ghost is almost entirely **added light** (`zb08_red`
  section 16) → OFP z photometry off by up to ~0.12 mag.
- Settled 2026-11-25 (`zb08_rot_1356`, `zb08_z_masters`): the ghost = a **round radial profile** about its own centre
  (hole 7 %); the same profile from z alone (rotation separation) and from z / V. Non-round structure in z / V (bright
  lobe at the bottom, second ring) is **detector-fixed z flat**, not ghost — don't model it (Fourier M ≥ 1 / SVD K ≥ 2
  partly eat it). The centre circles the rotator axis (~928, 1012), R ~46 px, 8 px rms over the month; old
  `ROT-MECH` (< night 1346) = new + 93..96 deg. Strength constant (±3 %). Master / round model: rms between angles
  0.80 → 0.43 % (floor 0.33 %); left: spider vanes, thin rings on the edges.
- OFP (read-only clone, `fits_proc/modules/stacker.py` `FlatStacker`, `tools/images_stacking.py`
  `_master_flat_reduction`): master flat = median of 7 frames at one angle, science / (master / median). Natural plug-in:
  divide the z master by the ghost model when it is stacked (centre fitted on the master or from `ROT-MECH`).
- Settled 2026-11-26 (`zb08_z_masters` sections 7-8): the ghost is a **blurred pupil image** — bright annulus
  r ~380-870 px (+7.4 % in z) with the spider shadows in it; the "hole" is the secondary's shadow (no added light).
  Spider vanes lie only inside the annulus and one pair passes through the ghost centre (not the rotator axis) → the
  spider is part of the ghost. Same shape in z, Ic, i (from filter / V masters): Ic = 0.478 × z, i ≈ 0.20 × z, residual
  ~0.1 % in every zone incl. the slope inside the hole and the fall outside → those belong to the ghost too.
  Profiles: `~/data/ghost/zb08_ghost_profiles_fV_masters.csv`.
- 2026-11-26 (`zb08_z_masters` 9-11): blurred-annulus model fits the profile to ~0.14 % (r_in 372, r_out 905,
  core blur 31 px, broad wing ~250 px carries the slope in the hole and the outer tail); common ±0.2 % ripples in z / Ic
  / i → use the empirical profile (smoothed 8 px) × filter amplitude. Vanes narrow (~6-10 px opaque), their offset
  from the centre not measurable; a vane map does not improve the correction. Ghost centre moves with **telescope
  altitude**, ~1.2 px/deg in the tube frame (same-angle pairs 6.6 → 2.5 px), but corrections with it don't beat the
  plain circle: after correction the ring edges keep ~0.22 % rms (floor 0.14 %), limited by the per-angle-group
  errors of the absolute centres.
- 2026-11-26 stars (`zb08_z_stars`): the model is right — for stars with a stable pixel position k_G = 0.99 and
  k ≈ 1 in every zone (hole incl. its slope, edges, annulus; outside 0.93) → the whole profile is ghost (added light).
  Fitted centre beats `ROT-MECH`. The non-ghost differences between nightly masters (twilight gradient, small scales)
  are errors for stars too (k ≈ 1) → a multi-session ghost-free flat would beat one nightly master.
- Open: a better absolute centre per master; Ic the same way; how to build the production flat (ghost-free,
  averaged over sessions?); the twilight-sky gradient fixed in the tube frame (main evening / morning difference).
- Next (2026-12-01, user): the user will derive the ghost model **themselves** with a simple 6-step procedure
  (filter / V pairs → polar image + Fourier in angle for the centre and m = 0 profile → angular spectrum + phase vs
  rotator test → SVD of the profiles for shape and amplitudes → linear circle fit of the centre → check); recipe in
  auto-memory `ghost-model-procedure`. Guide, don't do it for them.

### `ocm/calibration_check/` — detector stability from zeros and darks (2026-10-30..11-01)

- Frames index → per-pixel bias / dark stacks → views, trends, per-night QC. The user works in these notebooks directly
  in their own style; keep their edits. `calib_stack.ipynb` is theirs (ask before editing).
- wk06: bias ~300.1 ADU, read noise ~7, frame level jumps ~0.75 ADU, stable pattern; dark ~0.005 ADU/s with a
  gradient, ~1900 hot pixels. zb08 zeros have the known interference stripes (vault `zb08 Camera Noise.md`).
- Open: zb08 index and stacks; local zsig (user's decision); dark zsig jumps; flats later. Don't recompute stacks /
  scan many nights on my own: one verification case only.

### `trgb/` (unchanged since 2026-08-11)

- **Only the LPED chain is under active development**: `fit_alpha_mle` → `local_poisson_filter` →
  `detect_local_peak`. Sobel / GLOESS / MLA sit in `trgb_lib.py` for comparison only — don't spend
  effort on them.
- **The plan and the results so far live in `trgb/README.md`** — "What is to be studied" for the
  order of work, "What is already established" for what is settled. Follow that order unless the user
  says otherwise.
- **Work has moved to the simulation parameters** (point 1 of the plan) in the new
  `global_param_mc.ipynb`. The `d` / `sigma` question is parked by the user's decision and comes back
  in a later session; what `d_param_mc.ipynb` was testing — whether `peak_height_scale` or
  `sharpness` collapses the error-vs-quality relation for all `d` onto one curve — still has no
  conclusion recorded.
- **The conclusion that reframed the study**, written up in the README: at fixed global parameters the
  diagnostics still order *individual realizations* by their error, so the binned curve is a
  conditional error estimate rather than a summary of the parameter class. That turns point 1 from
  "does the mean error move with the parameter" into "does the quality → error curve move, or is it
  invariant". The README lists what it does not yet settle — bias vs noise, per-`d` calibration,
  dropped detections, whether it beats plain star counts, and the truth-informed search window.
- **Error is now read as core plus catastrophic tail**, not as one number: percentile interval against
  standard deviation, drawn apart on the same plot. This should stay the convention in later MC
  notebooks.
- `R` means `N_agb_1mag / N_rgb_1mag` (so `R = 0.2` is 20 % AGB contamination), defined in
  `trgb/README.md`. Asked about in this session and deliberately left as it is, even though the same
  letter names the filter's count ratio `10**(alpha*d)` in `trgb_lib.py` docstrings.
- **`detect_local_peak` was reworked on 2026-08-06/07, so anything computed before that date is not
  comparable with what it returns now.** Every diagnostic except `peak_height` and `peak_prominence`
  either changed meaning or changed name; `trgb/README.md` documents the current set. Git history has
  the details. What matters going forward: widths are plain fractions of the peak height (no
  prominence), the peak zone is `±d`, and the two wings are reported apart.
- Known wart, agreed but not fixed: the area diagnostics are tied to `d` inside a fixed ±1 mag window
  (peak zone `±d`, wings the rest), so part of any trend against `d` is geometry, not a cleaner
  response. Needs a `d`-independent geometry before the areas can decide anything about `d`.
- Documentation is current as of this date: `trgb/README.md`, library docstrings, the LPED cells and
  the final plot of `filters.ipynb`, the final plot of `d_param_mc.ipynb`, and `global_param_mc.ipynb`
  throughout. Still to do:
  - `d_param_mc.ipynb`, `global_param_mc.ipynb` — Polish comment in the first cell (the environment
    note, the same one in both).
  - `lf.ipynb` — redefines `random_seed()` locally and reuses one seed for every stage; plot titles
    on the AGB and RGB+AGB panels both say "RGB Luminosity Function"; `10` hard-coded instead of
    `m_trgb`; `m` silently changes meaning from RGB to RGB+AGB mid-notebook.
  - `mi0.ipynb` — the JWST rows are placeholders (`# przykład: wpisz swoje...`), not adopted
    literature values, but the saved figure looks like a real compilation.
