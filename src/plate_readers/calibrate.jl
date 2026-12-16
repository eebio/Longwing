using GLM
using Statistics
using DataInterpolations

abstract type AbstractCalibrationMethod <: AbstractPlateReaderMethod end

"""
    TimeseriesBlank(; blanks, time_col = nothing)

Calibrate a timeseries curve by subtracting the average across the blank wells (averaged
    over wells but not over time) from each timepoint.

`calibrated(t) = data(t) - (blank_well_1(t) + blank_well_2(t) + ... + blank_well_n(t)) / n`

Arguments:
- `blanks::DataFrame`: DataFrame containing the blank data.
- `time_col::Union{DataFrame, Nothing}`: Time column associated with the blank data. If
    `nothing`, the time column from the data will be used.

# Example
```julia
calibrate(data, time_col, TimeseriesBlank(blanks=blank_group.OD, time_col=plate_01_time.OD))
```
"""
@kwdef struct TimeseriesBlank <: AbstractCalibrationMethod
    blanks::DataFrame
    time_col::Union{DataFrame, Nothing} = nothing
end

"""
    calibrate(data, time_col, method::AbstractCalibrationMethod; offset = 0)

Calibrate data, for example, to remove background OD signal.

# Arguments
- `data::DataFrame`: DataFrame containing the data to be calibrated.
- `time_col::DataFrame`: Time column associated with the data.
- `method::AbstractCalibrationMethod`: Method to use for calibration.

# Keywords
- `offset::Number`: Value to add to the calibrated data after calibration (default: 0).
"""
function calibrate(data, time_col, method::AbstractCalibrationMethod; offset)
    data = calibrate(data, time_col, method)
    return data .+ offset
end

function calibrate(data, time_col, method::TimeseriesBlank)
    check_multiple_channels(method.blanks)
    blanks = deepcopy(method.blanks)
    if !isnothing(method.time_col)
        blank_time_col = method.time_col
    else
        blank_time_col = time_col
    end
    averaged_blanks = mean(eachcol(blanks)) # here
    # Interpolate blanks to data time points if necessary
    if !isequal(blank_time_col, time_col)
        li = LinearInterpolation(averaged_blanks,
            blank_time_col[!, 1];
            extrapolation = ExtrapolationType.Constant)
        averaged_blanks = li.(skipmissing(time_col[!, 1]))
    end
    return data .- averaged_blanks
end

"""
    SmoothedTimeseriesBlank(; blanks, time_col=nothing)

Calibrate a timeseries curve by subtracting a smoothed version of the average across the
    blank wells from each timepoint.

Smoothing is done by fitting a linear model to the data from all blank wells.

`calibrated(t) = data(t) - linear_model(t)`

# Arguments
- `blanks::DataFrame`: DataFrame containing the blank data.
- `time_col::Union{DataFrame, Nothing}`: Time column associated with the blank data. If
    `nothing`, the time column from the data will be used.

# Example
```julia
calibrate(data, time_col, SmoothedTimeseriesBlank(blanks=blank_group.OD, time_col=plate_01_time.OD))
```
"""
@kwdef struct SmoothedTimeseriesBlank <: AbstractCalibrationMethod
    blanks::DataFrame
    time_col::Union{DataFrame, Nothing} = nothing
end

function calibrate(data, time_col, method::SmoothedTimeseriesBlank)
    check_multiple_channels(method.blanks)
    blanks = deepcopy(method.blanks)
    if !isnothing(method.time_col)
        blank_time_col = method.time_col
    else
        blank_time_col = time_col
    end
    averaged_blanks = mean(eachcol(blanks))
    df = DataFrame(od = averaged_blanks, Time = blank_time_col[!, 1])
    model = lm(@formula(od~Time), df)
    smoothed_blanks = predict(model, DataFrame(Time = collect(time_col[!, 1])))
    return data .- smoothed_blanks
end

"""
    MeanBlank(; blanks)

Calibrate a timeseries curve by subtracting the mean of the blank wells (averaged over wells
    and over time) from each timepoint.

`calibrated(t) = data(t) - blank_mean`

# Arguments
- `blanks::DataFrame`: DataFrame containing the blank data.

# Example
```julia
calibrate(data, time_col, MeanBlank(blanks=blank_group.OD))
```
"""
@kwdef struct MeanBlank <: AbstractCalibrationMethod
    blanks::DataFrame
end

function calibrate(data, _, method::MeanBlank)
    check_multiple_channels(method.blanks)
    blanks = method.blanks
    # Average blanks over time
    means = mean(skipmissing(mean(eachcol(blanks))))
    return data .- means
end

"""
    MinBlank(; blanks)

Calibrate a timeseries curve by subtracting the minimum of the blank wells (minimised over
well and time) from each timepoint.

`calibrated(t) = data(t) - blank_min`

# Arguments
- `blanks::DataFrame`: DataFrame containing the blank data.

# Example
```julia
calibrate(data, time_col, MinBlank(blanks=blank_group.OD))
```
"""
@kwdef struct MinBlank <: AbstractCalibrationMethod
    blanks::DataFrame
end

function calibrate(data, _, method::MinBlank)
    check_multiple_channels(method.blanks)
    blanks = method.blanks
    # Minimum blank over time
    mins = minimum(skipmissing(minimum(skipmissing(eachcol(blanks)))))
    return data .- mins
end

"""
    MinData()

Calibrate a timeseries curve by subtracting the minimum value of the data (minimised over
    time) from each timepoint. The minimum value is calculated for each well independently.

`calibrated(t) = data(t) - min(data)`

# Example
```julia
calibrate(data, time_col, MinData())
```
"""
struct MinData <: AbstractCalibrationMethod end

function calibrate(data, _, ::MinData)
    data = deepcopy(data)
    # Minimum data over time
    mins = [minimum(skipmissing(i)) for i in eachcol(data)]
    for i in 1:ncol(data)
        data[!, i] .-= mins[i]
    end
    return data
end

"""
    StartData()

Calibrate a timeseries curve by subtracting the starting value of the data (first timepoint)
    from each timepoint. The starting value is calculated for each well independently.

`calibrated(t) = data(t) - data(t=0)`

# Example
```julia
calibrate(data, time_col, StartData())
```
"""
struct StartData <: AbstractCalibrationMethod end

function calibrate(data, _, ::StartData)
    # Set starting value to zero
    data = deepcopy(data)
    starts = [first(skipmissing(i)) for i in eachcol(data)]
    for i in 1:ncol(data)
        data[!, i] .-= starts[i]
    end
    return data
end

function check_multiple_channels(blanks)
    # First check if there are channels in the blanks DataFrame
    columnnames = names(blanks)
    if all([!contains(name, ".") for name in columnnames])
        return nothing
    end
    # Since there are channels, get them
    channels = unique([convert(String, split(name, ".")[end]) for name in columnnames if contains(name, ".")])
    if length(channels) > 1
        throw(ArgumentError("Multiple channels detected in blanks DataFrame. You may have forgotten to qualify the calibration data with a channel name. Detected channels: $(channels)."))
    end
end
