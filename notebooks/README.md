# Course notebooks

[Browse the published notebooks](https://statfungen.github.io/hpgR/).

## Build and preview

Install R, the R package `jsonlite`, and Pixi. Run these commands from the repository root.

```sh
cd notebooks
pixi install
pixi run build
pixi run preview
```

Open <http://127.0.0.1:8149>.

If package code or notebook inputs have changed, refresh the saved outputs
before building. Install `IRkernel` and Jupyter with `nbconvert`, then run
`Rscript tools/sync_vignettes.R` from the repository root.
