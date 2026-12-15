# Tree skeleton viewer (`skeleton_viewer.py`)

A 3D GUI helper for inspecting a tree skeleton JSON (raw or trimmed),
per spec Section 6.6 (item W26) and notes.md's "Helper: Tree skeleton
viewer".

```
python skeleton_viewer.py examples/plot_demo/individual_trees/plot_demo_001/textual/plot_demo_001_trimmed_skeleton.json
python skeleton_viewer.py examples/plot_demo        # page through the plot's trees
```

Given a directory, the viewer pages through every `*_raw_skeleton.json` /
`*_trimmed_skeleton.json` under it with Prev / Next.

In parquet dataset mode (item W35) there are no skeleton JSONs; point the
viewer at the plot directory instead and it pages through the trees
rebuilt from the `dataset/elements.parquet` partition:

```
conda run -n ssf python skeleton_viewer.py plots/plot_11519        # parquet-mode plot
conda run -n ssf python skeleton_viewer.py plots/plot_11519 --export-json out/   # re-materialize JSON sidecars
```

Each tree is exposed as a `dataset://<plot_dir>/<tree_uid>/<stage>`
pseudo-path (e.g. `dataset://plots/plot_11519/001/trimmed`); the viewer also
accepts such a pseudo-path directly as its input — including with `--render`:

```
conda run -n ssf python skeleton_viewer.py "dataset://plots/plot_11519/001/trimmed" --render t.png
```

## Toggles

- **Radius (cylinders)** — on (default): every skeleton segment is drawn as a
  true tapered cylinder (one `Poly3DCollection`; stem radii follow the SST
  taper `r(z) = base_radius_m * (1 - z / height_m)`, branches taper from
  their recorded `radius_m`). Off: plain polylines.
- **Branch IDs** — label each segment's UID (stem `T<i>`, branch
  `branch_uid`) at its midpoint.
- **Branch angles** — label each branch with its angle from its parent stem
  at the joint, in degrees.
- **Color by branch order** — colorize segments by `BRANCH_ORDER` (0 trunk
  brown, then a fixed palette) with a legend.

Wheel = zoom, mouse drag = rotate, `R` or **Reset view** restores the
camera. **Render...** writes the current view to `<skeleton>_view.png` /
`.jpeg` next to the input JSON unless another path is chosen (PNG/JPEG by
extension) — the rendered image is the viewer's only output file.

## Headless use

The geometry/rendering core is display-free and covered by the test suite:

```
python skeleton_viewer.py <skeleton.json> --render out.png   # no GUI
```

Headless flags mirror the GUI toggles: `--no-radius` (polylines),
`--ids`, `--angles`, `--no-order-colors`.

Core functions: `load_skeleton`, `skeleton_segments`, `draw_skeleton`,
`build_figure`, `render_view`, `default_render_path`, `find_skeletons`.
