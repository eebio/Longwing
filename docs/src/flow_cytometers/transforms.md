# Transforms

Flow cytometry data typically varies across multiple orders of magnitude and includes both positive and negative values. As such, you may want to apply any of a long list of different transformations. We have a selection of them implementated in the Longwing Data Standard. They can be applied and reversed using `transform(data, Method())` and `untransform(data, Method())`.

```@docs; canonical=false
transform
untransform
```

## Methods

The different methods that can be used with the `transform` and `untransform` functions are outlined below.

```@docs; canonical=false
Log
```

```@docs; canonical=false
Log10
```

```@docs; canonical=false
Log2
```

```@docs; canonical=false
Log1p
```

```@docs; canonical=false
Arcsinh
```

```@docs; canonical=false
Linear
```

```@docs; canonical=false
Bound
```

```@docs; canonical=false
Hyperlog
```

```@docs; canonical=false
Logicle
```

```@docs; canonical=false
Identity
```

## Selecting Columns

By default, `transform` and `untransform` are applied to all columns in the data. You can restrict this with the `cols` keyword argument, which accepts a list of column names:

```julia
transform(data, Logicle(), cols=["BL1_H", "BL2_H"])
```

The `id` and `longwing_well` columns are always left untouched, regardless of what you pass to `cols`.

## Implementation Details

If you want to implement a new transform method to be included in the *Longwing Compiler*, you need to:

* Open a pull request with the following code changes
* Define a new function which returns a `Transform` object in `src/flow/transform.jl`
* Document that method in the transformation documentation (this page)

If you are unsure how to do any of these steps, feel free to [open an issue on GitHub](https://github.com/eebio/longwing/issues/new/choose) asking for a new transformation and explaining how the transform should work.
