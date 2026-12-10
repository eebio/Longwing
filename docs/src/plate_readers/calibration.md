# Calibration

There are a few different methods for calibrating plate reader OD and fluorescence data. Each method uses the `calibrate(data, time_col, Method())` function signature. These can be used in the transformations in the Excel template.

```@docs
calibrate
```

## Theory

For calibrating OD data (removing background OD levels), the most common method is to use blank wells (wells that contain the media but not cells). To calibrate an OD curve, a method to subtract the OD recordings of the blank wells is needed. The *Longwing Compiler* features four different methods for removing background OD using blank wells.

1. `MinBlank` -- Subtract the minimum OD of all blank wells from all time points.
2. `MeanBlank` -- Subtract the mean OD of all blank wells from all time points.
3. `TimeseriesBlank` -- Calculate the average OD, across the blank wells, at each time point, and subtract the corresponding OD value from the curve being calibrated.
4. `SmoothedTimeseriesBlank` -- Calculate the average OD, across the blank wells, at each time point and fit a regression line through this averaged blank well data. Subtract the value of this regression line from the corresponding OD value of the curve being calibrated.

When considering which method to choose for blank calibration, it is worth considering how the noise in the blank well recordings will contribute to noise in the final calibrated curves. When two normally-distributed random variables $x_1\sim N(\mu_1,\sigma_1^2),x_2\sim N(\mu_2,\sigma_2^2)$, are subtracted, the difference has a larger variance than either of the individual random variables, $x_1-x_2\sim N(\mu_1 + \mu_2, \sigma_1^2+\sigma_2^2)$.

## Recommendations

By trying to minimize the variance introduced during calibration, the choice of optimal calibration method is generally clear from visual inspection of the OD curves of the blank wells.

1. If the OD curves are all flat (no drift over time), then `MeanBlank` minimizes the variance the most.
2. If some of the OD curves have a drift over time (even a small one), and that drift is roughly linear, then `SmoothedTimeseriesBlank` minimizes the variance while still capturing this drift.
3. If the OD curves contain large non-linear drifts, or notable artifacts that are believed are also present in the OD curves to be calibrated, then `TimeseriesBlank` can remove these effects.
4. If there are notable artifacts in the blank wells, that appear to not be included in the OD curves to be calibrated, and the minimum OD of the blank wells does not capture one of these artifacts, then `MinBlank` should be used.

## Methods

### TimeseriesBlank

The `TimeseriesBlank` method averages across the blank wells, to get a single blank timeseries (assuming all the blanks were measured at the same timepoints). It then subtracts this from the data, timepoint by timepoint. So the first timepoint is calibrated by the average of all the blank wells at the first timepoint, the second is calibrated at the second timepoint and so on.

```@docs; canonical=false
TimeseriesBlank
```

!!! tip "blank_time_col"
    The `blank_time_col` will almost always be the same as `time_col`, specified as `plate_01_time.od`, for example. It is kept in as an option if you `blanks` data is recorded on a different set of times, or some processing has happened that means the times are different between blanks and data (for example, some datapoints being removed from `blanks`).

### SmoothedTimeseriesBlank

The `SmoothedTimeseriesBlank` method averages across the blank wells, and then fits a straight line through the blank data (equivalent to fitting through all the blank wells without averaging). It then subtracts this line of best fit from each well in the data.

```@docs; canonical = false
SmoothedTimeseriesBlank
```

### MeanBlank

The `MeanBlank` method averages both over wells and over time. This gives a single value to calibrate the data against which is subtracted from the `data`.

```@docs; canonical = false
MeanBlank
```

### MinBlank

The `MinBlank` method calculates a single calibration value as the minimum of all wells across all timepoints. It then subtracts this value form the `data`.

```@docs; canonical = false
MinBlank
```

### MinData

The `MinData` method doesn't require blanks. It calculates a single calibration value for each well, as the minimum of each well. It then subtracts these values from each well, so that the data for each well contains one zero (where the minimum was previously), and no negative points.

```@docs; canonical = false
MinData
```

### StartData

The `StartData` method doesn't require blanks. It calculates a single calibration value for each well, as the initial value of each well. It then subtracts these values from each well, so that the data begins at zero for all wells.

```@docs; canonical = false
StartData
```

## Implementation Details

If you want to implement a new calibration method to be included in the *Longwing Compiler*, you need to:

* Open a pull request with the following code changes
* Define a new struct for your method type in `src/methods.jl`
* The type of that struct is a subtype of `AbstractCalibrationMethod`
* Define a new method dispatch `calibrate(data, time_col, ::NameOfNewMethodType)`
* Document that method in the calibration documentation (this page)

If you are unsure how to do any of these steps, feel free to [open an issue on GitHub](https://github.com/eebio/longwing/issues/new/choose) asking for a new calibration method and explaining how the method should work.
