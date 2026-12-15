# Examples

`plot_demo` is a small, fully-processed demo plot (committed to the repo) so
you can explore the pipeline's outputs — or the [scene editor](../README_scene_editor.md)
— without generating anything first:

```
conda run -n ssf python scene_editor.py examples        # open the demo in the scene editor
conda run -n ssf python skeleton_viewer.py examples/plot_demo   # page through the trees' skeletons
conda run -n ssf python colorize_plot.py examples/plot_demo/plot_placement/las/plot_demo_understory.laz out.laz
```

It contains four trees — two cascading hardwoods (`SPLIT_NUM 1:5`) and two
conifers — placed at readable spacing, with the complete pipeline run over
them: per-tree clouds and skeletons, stem and canopy rasters, generated
terrain, shrubs and grass, and info JSONs. Per the current contract
(items W32/W33) only the last processed plot cloud (understory) is kept in
`plot_placement/las/`, and individual trees/shrubs carry no `deep_learning/`
folder — the plot-level `plot_placement/deep_learning/` holds the stem/canopy
rasters. The full canonical layout is present; see
[README_schema.md](../README_schema.md) for what each file contains and
[README_run_pipeline.md](../README_run_pipeline.md) to reproduce it:

```
conda run -n ssf python run_pipeline.py examples --radius 15 --seed 42 --points-per-metre 256 \
    --generate-dtm --understory --stem-map --canopy-map --extract-trees --store json
```

The demo is deliberately pinned to `--store json` (the debug layout with
per-tree JSON sidecars, item W35) so it stays human-inspectable;
`run_pipeline.py` defaults to `--store parquet` for real dataset runs.

Pipeline outputs you generate elsewhere (e.g. a `plots/` run directory) are
git-ignored; `examples/` is the only committed plot.
