# Smoothing

There are a variety of methods for smoothing plate reader data. Each method uses the `smooth(data, time_col, Method())` function signature. These can be used in the transformations in the Excel template.

```@docs; canonical=false
Longwing.smooth
```

## MovingAverage

`MovingAverage` smooths each column by averaging a centered window of data points. Near the start and end of a column, the window uses the available points.

```@docs; canonical=false
MovingAverage
```

## MovingTimeAverage

`MovingTimeAverage` also performs moving average smoothing, but defines the window width in minutes rather than in number of data points.

```@docs; canonical=false
MovingTimeAverage
```

## Implementation Details

If you want to implement a new smoothing method to be included in the *Longwing Compiler*, you need to:

- Open a pull request with the following code changes
- Define a new struct for your method type in `src/plate_readers/smoothing.jl`
- The type of that struct is a subtype of `AbstractSmoothingMethod`
- Define a new method dispatch `smooth(data, time_col, ::NameOfNewMethodType)`
- Document that method in the smoothing documentation (this page)

If you are unsure how to do any of these steps, feel free to [open an issue on GitHub](https://github.com/eebio/longwing/issues/new/choose) asking for a new smoothing method and explaining how the method should work.
