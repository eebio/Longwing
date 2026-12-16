# Automatic Gating

There are a couple of methods for automatically gating flow cytometry data. Each method uses the `gate(data, Method())` function signature which will return all the data that passes the automatic gating algorithm. These can be used in the transformations in the Excel template.

!!! tip "Flow cytometry samples and groups"
    When using Longwing transformations, samples and groups are automatically converted to relative fluoresence intensity. This allows you to use `gate` on any flow sample or group of flow samples.

```@docs; canonical=false
gate
```

## KDE

The `KDE` method (kernel density estimation) is an automatic gating method based on [FlowCal](https://github.com/taborlab/FlowCal). It estimates event density in two channels and retains events in the densest bins until at least the requested fraction is reached.

```@docs; canonical=false
KDE
```

The `transform_x` and `transform_y` options apply transforms to each channel before density estimation. This can spread the data more evenly across the gating region. Use any transform from the [Transforms](@ref) page or a unary Julia function; both default to `Logicle()`.

## Implementation Details

If you want to implement a new automatic gating method to be included in the *Longwing Compiler*, you need to:

* Open a pull request with the following code changes
* Define a new struct for your method type in `src/methods.jl`
* The type of that struct is a subtype of `AbstractAutoGate`
* Define a new method dispatch `gate(data, ::NameOfNewMethodType)`
* Document that method in the automatic gating documentation (this page)

If you are unsure how to do any of these steps, feel free to [open an issue on GitHub](https://github.com/eebio/longwing/issues/new/choose) asking for a new automatic gating method and explaining how the gate should work.
