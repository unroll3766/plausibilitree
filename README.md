# PlausibiliTree

A pipeline for generating **synthetic forest plots as labelled LiDAR point
clouds**, and for preparing them as ML/DL training data. Each plot
starts from a tree list, becomes a set of per-tree point clouds, is assembled
into a scene with collisions resolved by trimming, and can be extended with
terrain, ground, shrubs and grass. Every stage writes both the point clouds and
the labels an ML pipeline needs: per-point semantics, raster feature/label
pairs, instance masks, skeletons, and info JSONs.

The tree simulator at the core is [Simple Synth Tree](#about--citation)
(`treesim.py`); everything around it is the plot-level pipeline.

## Quickstart

Three steps: look at the committed demo, generate your own plots, inspect
the results. Set up the conda env once, then run every command through the
wrapper:

```bash
conda env create -n ssf -f requirements.txt     # once (pip install -r requirements.txt also works)
# below: <script> means "conda run -n ssf python <script>"
```

### Step 0 — explore the committed demo (nothing to generate)

`examples/plot_demo` is a fully processed demo plot committed to the repo
([examples/README.md](examples/README.md)):

```bash
conda run -n ssf python scene_editor.py examples                 # scene GUI: terrain/shrubs/grass + 3D view
conda run -n ssf python skeleton_viewer.py examples/plot_demo     # page through the demo trees' skeletons
# a plot cloud (.laz) opens in CloudCompare, or recolor it first:
conda run -n ssf python colorize_plot.py examples/plot_demo/plot_placement/las/plot_demo_understory.laz out.laz
```

### Step 1 — tree lists (from FIA data, or write your own)

Primary route — raw FIA `TREE` table to one canonical `plot_<UID>.csv` per
plot:

```bash
conda run -n ssf python fia_helper.py CA_TREE_SMALL.csv -o plots -r 15 --seed 42
```

No FIA data? Write the `plot_<UID>.csv` yourself — the contract is 6 required
columns (TREE_UID, X, Y, DBH, HT, TREE_CODE; Z and LON/LAT/ELEV are optional
extras, and the FIA helper writes Z) as documented in
[README_fia_helper.md](README_fia_helper.md); the pipeline reads those
tables (legacy SST parameter CSVs are still accepted as generation input).

### Step 2 — run the pipeline (one command)

```bash
conda run -n ssf python run_pipeline.py plots --radius 15 --seed 42 \
    --points-per-metre 256 --generate-dtm --understory --stem-map --canopy-map --extract-trees
```

This is the documented default run — the same command (plus `--store json`)
regenerates `examples/plot_demo`. Every other flag is optional (stage
switches and tuning knobs); the full reference is `run_pipeline.py --help`
and [README_run_pipeline.md](README_run_pipeline.md). Terrain always runs
(flat plane by default; `--generate-dtm`/`--dtm` for relief), `--understory`
adds shrubs and grass. Normalization is out of scope: the DL side owns it.
Training lives in the companion project `../plausibilitree-DL`.

By default the run writes **parquet dataset mode** (item W35): per-object
sidecars go to each plot's `dataset/*.parquet` partition instead of many
small JSONs — pass `--store json` for the human-readable JSON layout, and
`--workers N` to process plots in parallel. The committed demo is kept in
json mode on purpose (it is the inspectable example).

### Step 3 — inspect the output

| You have | Open it with |
|---|---|
| plot / per-tree cloud (`.laz`) | CloudCompare, or `colorize_plot.py in.laz out.laz` to recolor first |
| scene JSON (`plot_<UID>_scene.json`) | `conda run -n ssf python scene_editor.py <plot dir>` (GUI) |
| skeleton JSON (per tree) | `conda run -n ssf python skeleton_viewer.py <skeleton.json \| plot dir>` (GUI) |
| parameter dictionary (`data/functional_groups.json`) | `conda run -n ssf python param_editor.py data/functional_groups.json` (GUI) |
| env sidecars / manifests | any text editor; see [README_vary_env.md](README_vary_env.md) |

Pass `--seed` consistently across commands you run by hand; the orchestrator
defaults to 42, the stage scripts to 0. `conda run -n ssf python check.py`
sanity-checks the codebase after any edit.

## How it fits together

```
FIA TREE csv ──fia_helper──▶ plots/plot_<UID>.csv       (module 1, optional;
                                   │                      canonical tree list,
                                   │                      --format tree-list-json = alternate)
                 generate_trees    │  one labelled cloud per tree, through the
                                   │  generator module contract (sst per -g;
                                   ▼  SST internals in sst_generator.py)
                 assemble_plot     │  rotate + place + collision trimming
                                   ▼
                 stem_map          │  raster features + labels
                 canopy_map        │  (CHM, instance masks, hulls)
                                   ▼
                 restructure       │  flat outputs -> canonical layout
                 terrain (opt.)    │  drape onto DTM, ground points, HAG
                 understory (opt.) │  shrubs + grass
                 build_info        │  plot/tree/shrub info JSONs
                                   ▼
                     plots/plot_<UID>/  (canonical layout, see below)
                                   │
                     (deep learning: the companion project
                      plausibilitree-DL consumes this layout)
```

## The four modules

### 1. Preparing tree lists (optional)

`fia_helper.py` converts a raw FIA `TREE` table into one canonical
`plot_<UID>.csv` tree list per plot (JSON form via `--format tree-list-json`),
ready for generation. Everything downstream reads only those tables, so
you can also write them yourself (see [README_fia_helper.md](README_fia_helper.md))
for the column contract) — FIA data is not required.

- Entry point: `fia_helper.py` — details in [README_fia_helper.md](README_fia_helper.md)
- Environment replicates: `replicate.py` — N copies of a table, each with a
  randomly drawn terrain/shrub/grass sidecar the pipeline applies per plot
  ([README_replicate.md](README_replicate.md))
- Per-plot environment draws: `vary_env.py` — one drawn environment per plot
  in a batch of distinct tables (shrub+grass cover drawn jointly, bounded by
  the plot's basal-area fraction), written as sidecars next to copied tables
  ([README_vary_env.md](README_vary_env.md))

### 2. Generating trees and plots

`run_pipeline.py` is the front door: it runs every stage per plot, as
subprocesses, with one shared parameter set. Each stage is also a standalone
script with its own `--help` if you need to re-run or hand-tune a single step.

- Orchestrator: [README_run_pipeline.md](README_run_pipeline.md)
- Interactive parameter tuning: `param_editor.py`
  ([README_param_editor.md](README_param_editor.md))
- Per-tree generation: `generate_trees.py` ([README_generation.md](README_generation.md))
- Simulator: `treesim.py` (Simple Synth Tree; see [About](#about--citation))
- Scene assembly + trimming: `assemble_plot.py` ([README_assembly.md](README_assembly.md))
- Optional terrain: `terrain.py` ([README_terrain.md](README_terrain.md)),
  DTM generator `generate_dtm.py`
- Optional understory: `understory.py`
  ([README_understory.md](README_understory.md), shrub outputs in
  [README_shrub_outputs.md](README_shrub_outputs.md))
- Canonical layout move: `restructure.py` ([README_restructure.md](README_restructure.md))

### 3. Labels and outputs for ML/DL

Most of this module runs inside `run_pipeline.py` and lands in the canonical
layout (below). The on-disk vocabulary — per-point dimensions, semantic codes,
file roles — is defined once in [README_schema.md](README_schema.md)
(`schema.py`, `layout.py`); read that before writing a loader.

- Raster labels: `stem_map.py` ([README_stem_map.md](README_stem_map.md)),
  `canopy_map.py` ([README_canopy_map.md](README_canopy_map.md))
- HELIOS++ scan simulation (needs a local HELIOS++ install, else
  export-only): `helios_scan.py` ([README_helios.md](README_helios.md))
- Info JSONs (counts, volumes, neighbourhoods): `build_info.py`
  ([README_build_info.md](README_build_info.md))
- Interactive environment editing: `scene_editor.py` — tune terrain, shrubs
  and grass on already-generated plots and view the result
  ([README_scene_editor.md](README_scene_editor.md))

### 4. Deep learning (companion project)

Training, tuning and diagnostics live in the separate companion project
**plausibilitree-DL** (`../plausibilitree-DL`): its `plausdl/` package and
`prepare.py` turn a `run_pipeline.py` output folder into per-plot
feature/label file pairs any deep-learning framework can load (discovery,
features, normalization, subsampling; experiments under `experiments/`).
It consumes this project's canonical layout; no synthesis code lives there.

## Output layout

One plot, after `run_pipeline.py`, looks like this (see `layout.py` for the
authoritative key->path mapping, and [README_schema.md](README_schema.md) for
what each file contains):

```
plots/
├── plot_<UID>.csv                   input tree list, one row per tree
│                                    (plot_<UID>.json = alternate JSON form;
│                                    plot_<UID>_report.json = placement
│                                    parameters, incl. plot geometry)
└── plot_<UID>/
    ├── dataset/                    parquet mode (the default, item W35):
    │                               per-object sidecars as rows —
    │                               trees.parquet, elements.parquet,
    │                               shrubs.parquet (json mode, --store json,
    │                               keeps them as JSON files under
    │                               individual_trees/ instead)
    ├── plot_placement/
    │   ├── las/                    the last processed plot cloud only
    │   │                           (understory > terrain > trimmed > raw;
    │   │                           earlier variants are deleted by the
    │   │                           retain_cloud.py stage, item W33)
    │   ├── textual/                scene JSON (links every artifact), manifest,
    │   │                           info JSON, DTM crop, shrub index
    │   └── deep_learning/          plot-level stem_map / canopy_map
    │                               feature+label rasters (the only
    │                               deep_learning output, item W32)
    ├── individual_trees/<PLOT_UID>_<TREE_UID>/
    │   ├── las/                    per-tree cloud (extraction stage only)
    │   └── textual/                DTM crop; in json mode also the generation +
    │                               skeleton + info JSONs (parquet mode keeps
    │                               those in dataset/*.parquet)
    └── individual_shrubs/<PLOT_UID>_shrub_<SHRUB_UID>/
                                    shrub info JSON (json mode; parquet mode
                                    keeps it in shrubs.parquet) + cloud if the
                                    extraction stage ran; no maps
```

The plot's `*_scene.json` links every artifact with relative paths, so a loader
can start from that one file.

Re-running with the same seed reproduces every artifact byte-for-byte except
wall-clock metadata (`generated_utc` in the generation JSONs and LAS header
timestamps) — when diffing two same-seed runs, exclude those fields.

All point clouds are written as **LAZ** (compressed LAS, `.laz` suffix,
via laspy's `lazrs` backend). The path helpers in `layout.py` fall back to
a legacy `.las` file when only that exists, so plots generated before the
switch remain readable without regeneration.

## Documentation index

**Run it**

| Topic | File |
|---|---|
| This file (quickstart, workflow, output layout) | README.md |
| Demo plot (committed, ready to explore) | [examples/README.md](examples/README.md) |
| Orchestrator (all flags) | [README_run_pipeline.md](README_run_pipeline.md) |
| Tree lists from FIA (column contract) | [README_fia_helper.md](README_fia_helper.md) |

**Viewers, editors, and the on-disk vocabulary**

| Topic | File |
|---|---|
| Scene editor GUI | [README_scene_editor.md](README_scene_editor.md) |
| Parameter editor GUI | [README_param_editor.md](README_param_editor.md) |
| Tree skeleton viewer GUI | [README_skeleton_viewer.md](README_skeleton_viewer.md) |
| Point-cloud schema + what each file contains | [README_schema.md](README_schema.md) |

**Stage reference** (one page per module; every CLI stage module also has
`--help` — exception: `colorize_plot.py` takes just a cloud path, no flags)

| Topic | File |
|---|---|
| Tree generation | [README_generation.md](README_generation.md) |
| Scene assembly + trimming | [README_assembly.md](README_assembly.md) |
| Stem map | [README_stem_map.md](README_stem_map.md) |
| Canopy map | [README_canopy_map.md](README_canopy_map.md) |
| HELIOS++ scan simulation | [README_helios.md](README_helios.md) |
| Canonical layout move | [README_restructure.md](README_restructure.md) |
| Terrain / DTM | [README_terrain.md](README_terrain.md) |
| Understory + shrub outputs | [README_understory.md](README_understory.md), [README_shrub_outputs.md](README_shrub_outputs.md) |
| Info JSONs | [README_build_info.md](README_build_info.md) |
| Environment replicates / per-plot env draws | [README_replicate.md](README_replicate.md), [README_vary_env.md](README_vary_env.md) |

**Spec, rebuild checklist, and QA history** (not needed to run the pipeline)

| Topic | File |
|---|---|
| Specification of record (Section 11 = gap register) | [Plausibilitree.md](Plausibilitree.md) |
| Upstream design notes | [notes.md](notes.md) |
| From-scratch rebuild checklist (for a reimplementation/port) | [CHECKLIST.md](CHECKLIST.md) |
| Verification history | [VERIFICATION_LOG.md](VERIFICATION_LOG.md), [tests/CHECKLOG.md](tests/CHECKLOG.md) |

**Deep learning (separate project)** — `../plausibilitree-DL/README.md`

## Requirements

Base (generation + labels): numpy, pandas, laspy, trimesh, scipy, rasterio,
matplotlib — see `requirements.txt`. Training and tuning dependencies (torch,
optuna) belong to the companion deep-learning project.

## About & citation

The tree simulator (`treesim.py`, `generate_example_tree.py`) is a modified
version of **Simple Synth Tree**, the library accompanying:

M. Bryson, F. Wang and J. Allworth, "Using synthetic tree data in deep
learning-based individual tree segmentation using LiDAR point clouds",
*Remote Sensing* 2023, 15(9), 2380.
[https://www.mdpi.com/2072-4292/15/9/2380](https://www.mdpi.com/2072-4292/15/9/2380)

![](media/process.png)
![](media/example_trees.png)

## License

MIT — see [LICENSE](LICENSE). `treesim.py` and
`generate_example_tree.py` contain modified third-party code from Simple
Synth Tree; its provenance and attribution are in
[NOTICE.md](NOTICE.md).
