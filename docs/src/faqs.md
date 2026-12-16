# FAQs

## How do I create new transformations?

If you want to write new transformations, it is important to understand how the underlying data is represented. All of the data using by the *Longwing Compiler* is represented in data frames, but the form they are in can change slightly. The format for the data frame depends on whether the data is population or timeseries, whether it is from a single sample or a group, and whether or not it has been channel indexed. You can see the format for the data easily by using `lw interactive`, and you can use this to test out writing your transformation before adding it to the template/*Longwing File*.

## What units are used for Longwing?

The *Longwing Compiler* will always take inputs from the user and return outputs in a consistent set of units. These units are:

- minutes for time
- nM for concentrations

Internally, the time data is stored in milliseconds, so this is what is seen when you look at `plate_01_time.OD`, for example.

## I have an error when I run a transformation. How can I fix it?

Errors when generating views (this is when the transformations are run), can be a bit tricky to understand. Most of the time, these errors are caused by typos and other minor mistakes in the template file. To try and figure out what is causing the error, it is recommended to use `lw interaactive` and its *Test transform* functionality. You can try calling the whole transform to try to reproduce the error, or its individual arguments (in case one of them is the actual cause of the error). One key thing to look out for is empty data frames (possibly a typo when specifying a group). If you can't figure it out, feel free to open an issue describing what transformation is causing the error and upload your *Longwing File*.

## How does Longwing handle measuring at a timepoint where there is no data?

There are many situations where you need to observe data at a particular timepoint, say 10 minutes, but only neighboring timepoints were observed (say 9.5 and 10.5 minutes). This may be done because the user has requested it (`at_time`) or internally (the Endpoints `growth_rate` method). The *Longwing Compiler* will always use the closest observation before the requested timepoint (sometimes called a constant interpolation). If there is no data before the requested timepoint, an error is normally thrown.

The only exception to this is when taking a window/interval of data. In that case, we take all observations that fall inside that window. 

In both cases, this is defined inclusively.
