# Interactive report

[Open the hosted report](https://klauscreates.github.io/roman-1054-wfi02-4116/). GitHub Pages serves the generated `docs` folder. The archived v1.0.0 science report stays unchanged.

The night viewer draws data from the 76 VISTA Kₛ cutouts listed in [new_test.csv](../epochs/new_test.csv). The display uses 35 × 35 detector pixels around the target, a fixed inverse hyperbolic sine stretch after subtracting the frame median, and 256 display levels. Each frame is oriented north up and east left with the local WCS matrix. Rings mark 0.25″ radii. Peak counts, distances and quality decisions come from the saved measurements on the original data.

The comparison figure shows three dates from the earlier dataset. The images are linearly resampled onto a common sky grid for display and stretched in false color. The count figure uses the 76 additional nights. Each row pair runs left to right, top to bottom.

## Regeneration

Use the Python environment from [the reproduction guide](../REPRODUCE.md) and extract the latest evidence ZIP into its own directory. From the Git checkout run the following commands, replacing the final argument in the first line with that directory.

```sh
python site/observations.py path-to-extracted-bundle
python site/build.py
```

The first command exports the nightly display data and figures. The second assembles the site from the tracked report and viewer. Open `docs/index.html` locally to preview.
