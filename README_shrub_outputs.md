# Individual shrub outputs (`shrub_outputs.py`)

The understory stage writes one plot-level shrub index,
`plot_placement/textual/<plot>_shrub_index.json`, carrying each shrub's full
record: id, point count, geometry (height/width/base z/centre), and the
sampled-shape volumes `volume_m3.primitive` and `volume_m3.mesh` (the per-shrub
volume JSON was removed in the 2026-11 review, item W24; build_info copies
these values into each shrub's info JSON under
`individual_shrubs/<plot>_shrub_<uid>/textual/`). Disable with
`understory.py --no-shrub-outputs`.

Individual shrubs carry **no** `deep_learning/` folder and no per-shrub clouds
(owner ruling 2026-11-27, item W32; per-shrub sub-clouds retired earlier,
item W6): the per-shrub canopy/DBH maps are not written, and per-shrub clouds
are cropped on demand by the extraction stage (`extract_trees.py`) from the
plot cloud's `shrub_id` dimension.

## Shrub index record fields

| field | meaning |
|---|---|
| `volume_m3.primitive` | nominal ellipsoid `(4/3)pi (w/2)^2 (h/2)` from the shrub's height/width, before jitter |
| `volume_m3.mesh` | sampled-shape volume: the actual (jittered) primitive mesh that produced the shrub's points (trimesh `.volume`, or the convex-hull volume of the mesh vertices as a fallback) — the shrub volume per the notes.md ruling |
| `height_m`, `width_m`, `center_xy` | the generated shrub geometry |

Shrub volume is calculated from the sampled shape, never from voxels
(notes.md ruling, 2026-11-07); the earlier occupied-voxel estimate and its
`--occupied-voxel-*` flags were removed.

## Notes / caveats

- `mesh` volume falls back to the convex hull of the mesh vertices when
  trimesh's own `.volume` isn't available (e.g. a non-watertight mesh); the hull
  slightly overestimates relative to the true jittered surface.
- The stub trimesh used in the offline dev environment has no `.volume`, so the
  hull fallback is what runs there; with real trimesh installed the watertight
  mesh volume is used directly.
