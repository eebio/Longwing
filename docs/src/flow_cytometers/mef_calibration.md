# MEF Calibration

For calibrating flow cytometer fluorescence, Longwing provides a method similar to [FlowCal](https://flowcal.readthedocs.io/en/latest/). It generates a standard curve from flow cytometer beads to convert a fluorescence channel from relative fluorescence intensity (RFI) to MEF or other supplied units.

```@docs; canonical=false
MEF
```

The standard workflow clusters the bead data to estimate the bead peak locations, fits the standard curve, and applies it to the data:

```@docs; canonical=false
calibrate(df, method::MEF)
```

The bead clustering can be skipped when peak summaries are already known. Provide the summaries in the same order as the MEF values:

```@docs; canonical=false
calibrate(df::Longwing.DataFrame, summaries::Vector, method::MEF)
```

Set `plot_directory` to save the standard curve and clustering diagnostic plots. Passing `:temp` creates a temporary output directory.
