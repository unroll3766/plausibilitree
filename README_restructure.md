# Output restructuring (canonical layout)

Stage 6: reorganise the flat stage outputs into the canonical directory
tree, and generate the derived artifacts that tree implies.

```
# after stages 2-5:
python restructure.py plot_11519.csv
```

Two modules:

- **`layout.py`** — the single source of truth for every output path. Stage
  scripts and the restructure step both address files through it, so the layout
  is defined in exactly one place.
- **`restructure.py`** — moves the flat files into the layout and produces the
  new derived artifacts.

## The layout

```
PLOT_UID/
  individual_trees/
    PLOT_UID_TREE_UID/
      textual/        generation.json, raw_skeleton.json, trimmed_skeleton.json
      las/            per-tree cloud, only if the extraction stage ran
  individual_shrubs/
    PLOT_UID_shrub_SHRUB_UID/
      textual/        shrub info JSONs (understory stage)
      las/            per-shrub cloud, only if the extraction stage ran
  plot_placement/
    textual/          manifest.csv, PLOT_UID_scene.json
    las/              raw.laz, trimmed.laz (terrain/understory variants are
                      added by their stages; after the pipeline's final stage
                      only the last processed one is retained, item W33)
    deep_learning/    plot-level only (item W32):
      stem_map/features/        PLOT_UID_stem_map_raw.tif
      stem_map/labels/          PLOT_UID_stem_mask_raw.tif
      canopy_map/features/      PLOT_UID_canopy_map_raw.tif
      canopy_map/labels/        PLOT_UID_canopy_mask_raw.tif
```

`TREE_UID` files are prefixed with `PLOT_UID_TREE_UID` (e.g.
`plot_11519_003_raw.laz`); plot files with `PLOT_UID`.

Individual trees and shrubs carry **no** `deep_learning/` folder (owner
ruling 2026-11-27, item W32): the per-tree/per-shrub map crops, masks and
bbox/hull JSONs the map stages used to emit into the flat tree dirs are
deleted here instead of moved, and the plot-level `plot_placement/
deep_learning/` is the only deep-learning output.

## What moves vs. what's derived

**Moved** (renamed into place, not copied): the per-tree generation/skeleton
JSONs; the plot-level clouds, manifest, scene JSON, and the stem-map and
canopy-map feature rasters.

**Deleted** (not deliverables): the staged per-tree raw/trimmed clouds and
the per-tree stem/canopy crop + mask TIFFs (items W6 / W32).

**Derived here** (new artifacts the layout calls for that the stages didn't
emit):

- **Plot-level `stem_mask_raw.tif` / `canopy_mask_raw.tif`** — the label rasters
  that pair with the existing feature rasters (see below).

The plot-level stem bounding-box list is folded into the scene JSON under
`stem_map.bounding_boxes_inline` (with `excluded_trees_inline`); the canopy
stage's combined bbox/hull records are folded in under
`canopy_map.bounding_boxes_inline` / `canopy_map.hulls_inline` (they used to
be split into per-tree JSONs — retired with W32; the per-tree DTM crops in
terrain.py key off the inline bbox record).

## Plot-level masks (features ↔ labels)

Each `deep_learning/*/features/*_raw.tif` (a continuous raster) now has a
matching `labels/*_mask_raw.tif`. The labels are **instance masks keyed by
`tree_id`** (uint32, 0 = background), written to the exact grid of their feature
raster (origin, cell size and shape read back from the feature's GeoTIFF tags),
so they align pixel-for-pixel. `(mask > 0)` gives a binary semantic mask.

- **Stem label** — `tree_id` of the stem points in each breast-height-band cell.
  Collisions (rare, since stems are separated) resolve to the lowest `tree_id`.
- **Canopy label** — `tree_id` of the **highest** point in each cell, matching
  the CHM feature, which stores that same point's height: labelled cells are
  exactly the feature's occupied cells.

Note the plot-level canopy label differs from the **per-tree** canopy masks: the
per-tree masks mark *all* of a tree's branch cells (including understory ones
hidden under a taller crown, as specified earlier), whereas the plot-level label
can only name one owner per cell and names the visible top. Both are intentional
for their respective purposes.

A subtlety worth recording: the CHM feature is built with a zero-initialised
max, so a cell whose only points sit at z ≤ 0 (possible from the near-ground
foliage z-jitter) reads as empty. The label mirrors that — cells the feature
treats as empty are cleared — so feature and label never disagree. Without this
guard the canopy label had 694 phantom cells over ground-grazing points.

## Scene JSON as the index

The rewritten `PLOT_UID_scene.json` keeps all the assembly/stem/canopy metadata
and adds:

- `plot_files` — relative links to every plot-level artifact.
- `trees` — per tree, relative links to each artifact **that exists** for it.
  Trees with no stem in the DBH band (5 of 49 here) simply omit their stem
  links rather than pointing at missing files; all 439 links in the example
  resolve.

Links are forward-slash relative paths from the collection root (the parent of
the plot directory), e.g. `plot_11519/plot_placement/las/plot_11519_raw.laz`.

## Re-running

`restructure.py` moves files, so it is a one-shot per plot. Re-running detects
that the flat placement cloud is already gone and skips cleanly (prints
"already restructured") rather than erroring, so it is safe in a re-run of a
batch pipeline.

## Design note

The stage scripts still write the flat layout and `restructure.py` packages it,
rather than each stage writing into the tree directly. This kept five tested
scripts untouched. Because all paths are centralised in `layout.py`, migrating
the stages to emit the canonical layout directly (removing the move step) is a
later change confined to swapping their output-path calls — the layout itself
would not move.
