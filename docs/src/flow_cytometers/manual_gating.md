# Manual Gating

There are a variety of types of gates that can be applied to flow cytometry data. Each method uses the `gate(data, Method())` function signature which will return the subset of events in `data` that satisfy that gate. These can be used in the transformations in the Excel template.

!!! tip "Flow cytometry samples and groups"
    When using Longwing transformations, samples and groups are automatically converted to relative fluoresence intensity. This allows you to use `gate` on any flow sample or group of flow samples.

```@docs; canonical=false
gate
```

## HighLowGate

```@docs; canonical=false
HighLowGate
```

!!! note "Upper and Lower Bounds"
    Lower bounds are inclusive (`min ≤ data[channel]`) and upper bounds are exclusive (`data[channel] < max`).

## RectangleGate

`RectangleGate` applies high/low bounds on two channels and returns events inside both ranges:

```math
lb1 ≤ data[channel1] < ub1 \\
\text{and} \\
lb2 ≤ data[channel2] < ub2 \\
```

```@docs; canonical=false
RectangleGate
```

## QuadrantGate

The `QuadrantGate` divides events into four regions using one cutoff for each channel and keeps the selected quadrant.

!!! tip "Remembering the quadrant order"
    If you plot `channel_x` on the x-axis and `channel_y` on the y-axis, quadrant 1 is in the top right corner, and the remaining quadrants are numbered clockwise.

```@docs; canonical=false
QuadrantGate
```

## PolygonGate

```@docs; canonical=false
PolygonGate
```

## EllipseGate

```@docs; canonical=false
EllipseGate
```

## Logical Operations on Gates

You can combine gates using the `and`, `or`, and `not` functions or their corresponding operators. For example, `HighLowGate(channel="FL1_A", min=500.0, max=2000.0) & QuadrantGate(channel_x="FSC_A", channel_y="SSC_A", x_cutoff=500.0, y_cutoff=250.0, quadrant=1)` creates a gate that keeps events passing both component gates.

```@docs; canonical=false
AndGate
OrGate
NotGate
and
or
not
```

## Gate Statistics

```@docs; canonical=false
event_count
gated_proportion
```

## Implementation Details

If you want to implement a new manual gate to be included in the *Longwing Compiler*, you need to:

* Open a pull request with the following code changes
* Define a new struct for your method type in `src/methods.jl`
* The type of that struct is a subtype of `AbstractManualGate`
* Define a new method dispatch `gate(data, ::NameOfNewMethodType)`
* Document that method in the manual gating documentation (this page)

!!! note
    Gates can only return a single group that "passes" the gate. For example, it is not possible to have a single `QuadrantGate` that separates the data into all four quadrants. This is so that it plays nicely with Longwing transformations. If you need to gate into all four quadrants, you should define four `QuadrantGate`s, each with different values of the `quadrant` parameter.

If you are unsure how to do any of these steps, feel free to [open an issue on GitHub](https://github.com/eebio/longwing/issues/new/choose) asking for a new manual gate and explaining how the gate should work.
