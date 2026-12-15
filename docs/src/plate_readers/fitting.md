# Fitting

There are a some highly customisable methods for fitting timeseries data in Longwing. The general methods use the `fit(data, time, fit_method; plot_directory=nothing)` function signature with some specific implementations similar to that offered by Clearissa available using the `fit(data, time, fit_window, fit_method; saturation_time = nothing, plot_directory=nothing)` signiture. These can be used in the transformations in the Excel template.

```@docs; canonical=false
Longwing.fit
```

## FunctionFit

```@docs; canonical=false
Longwing.FunctionFit
```

## DiffEqFit

```@docs; canonical=false
Longwing.DiffEqFit
```
