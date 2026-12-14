# Growth Rate

There are a variety of methods for calculating growth rates (or doubling times). Each method uses the `growth_rate(data, time_col, Method())` function signature (or `doubling_time(data, time_col, Method())`). These can be used in the transformations in the Excel template. The growth rate described here is specifically maximum growth per capita.

```@docs
Longwing.growth_rate
Longwing.doubling_time
```

!!! tip "Validation of growth curves"
    Make sure you try the `plot_directory` option to ensure your summary statistics are appropriate for your growth curve data. Some methods have adjustments you can make to improve the fit.

## Theory

When considering the choice of growth rate method, there are a few things to consider. The first is how the method may be biased in its growth rate estimates; the second is the variance of the growth rate estimate; thirdly, whether the method has any additional assumptions that need to be satisfied; and finally, how robust is the method to data artifacts.

Bias in the growth rate estimate comes in two forms. Positive bias occurs because methods are trying to find the maximum gradient and are likely to find a point where the realisations of the noise go from low/negative to high/positive (increasing the gradient above the true growth rate). Negative bias occurs in some methods where the data is overly smoothed, for example when a line of best fit is used to find the growth rate, but some data from the lag or saturation phases are included in the fit (resulting in a lower average slope).

Variance in the growth rates is much simpler. In general, the more data points are used to inform the growth rate estimate, the lower the variance.

The main additional assumption to bear in mind is for parametric models. Since the noise around the parametric model is assumed to be i.i.d. (after weighting), the fitted parametric curve should pass through the centre of the data distribution, if the model under-predicts in one region to over-predict in another (common if the data has a decay phase that the model can't account for), then confidence intervals and possible growth rate estimates are likely to be inaccurate.

Data artifacts can come in a variety of forms, but one we would like to discuss is large amounts of noise at low OD levels. As mentioned previously, when the data is log-transformed, noise near OD=0 is amplified, sometimes significantly. The resulting large-amplitude noise can cause some automated methods to think the maximum growth rate occurs during, what is clear to the user as, lag phase. Most methods have some steps that can be taken to account for this problem: smoothing, increased window size, removing data points at low OD, adding an offset or recalibration so that the OD starts slightly above zero\footnote{Although recalibrating or adding an offset can introduce a negative bias to the growth rate.}.

## Recommendations

Generally, the methods that perform well are parametric models (assuming the data can be accurately approximated by the model), a smoothed spline non-parametric fit (which requires a carefully chosen smoothing parameter), or the expanding window method. Outputs should always be validated using the \texttt{plot\_directory} keyword argument, where the fitted gradient should match the gradient of the linear portion of the plot (exponential phase).

## Other functions

Not only are methods available for calculating `growth_rate` and `doubling_time`, but there are also methods for calculating related summary statistics of time and OD at maximum growth, lagtime, and maximum OD. All these use the same function signature and their definitions depend on the specific growth rate method that is being used.

```@docs
max_od
time_to_max_growth
od_at_max_growth
lag_time
```

!!! note "Lagtime"
    Lagtime is always calculated using `growth_rate`, `time_to_max_growth`, and `od_at_max_growth` according to [Zwietering et al. 1990](https://doi.org/10.1128/aem.56.6.1875-1881.1990). This method defines the lagtime as the x intercept of the tangent to the growth curve at maximum growth on a plot of `log(OD/OD_0)` where `OD_0` is the first OD value in the data set. It is calculated as: `time_to_max_growth - (1 / growth_rate) * ln(od_at_max_growth / OD_0)`.
    For the parameteric and smoothed spline methods, `OD_0` is determined from the fitted curve.

## Methods

### Endpoints

The `Endpoints` method estimates growth from the values at the beginning and end of the selected interval, equivalent to fitting an exponential curve through two points.

```math
b = \frac{\ln (od(t_\text{end})) - \ln (od(t_\text{start}))}{t_\text{end} - t_\text{start}}
```

```@docs; canonical=false
Endpoints
```

### LinearOnLog

`LinearOnLog` fits a weighted straight line to log-transformed OD values within the selected time interval.

```@docs; canonical=false
LinearOnLog
```

### MovingWindow

The `MovingWindow` method evaluates consecutive windows of fixed size and returns the maximum growth rate found. Choose the window method to control how each window is evaluated.

```@docs; canonical=false
MovingWindow
```

!!! tip "Help! My growth curve is wrong"
    The most common problem to appear for the growth curve in this method is to have a predicted maximum growth occuring too early, when the data is very noisy. This noise is caused by a calibration that brings the data *too* close to 0 (so the noise then varies over multiple orders of magnitude). This can be reduced by adding a small offset to the data during calibration, or by using an OD threshold to remove data below some small OD.

### ExpandingWindow

`ExpandingWindow` starts with consecutive `LinearOnLog` windows, then expands around the maximum-growth window using neighboring windows above a configurable fraction of that maximum. This method was developed by Hall et al. [^1]

[^1]: Hall B G, Acar H, Nandipati A, Barlow M. Growth rates made easy. Molecular Biology and Evolution. 2014;31(1):232–238. doi: [10.1093/molbev/mst187](https://doi.org/10.1093/molbev/mst187).

```@docs; canonical=false
ExpandingWindow
```

### FiniteDiff

The `FiniteDiff` method estimates local gradients from log-transformed OD values and returns the maximum. It supports central and one-sided finite differences:

```math
\frac{\ln (od(t_{i})) - \ln (od(t_{i-1}))}{t_{i} - t_{i-1}} \quad \text{one-sided} \\
\frac{\ln (od(t_{i+1})) - \ln (od(t_{i-1}))}{t_{i+1} - t_{i-1}} \quad \text{central}
```

```@docs; canonical=false
FiniteDiff
```

!!! tip "Help! My growth curve is wrong"
    The most common problem to appear for the growth curve in this method is to have a predicted maximum growth occuring too early, when the data is very noisy. This noise is caused by a calibration that brings the data *too* close to 0 (so the noise then varies over multiple orders of magnitude). This can be reduced by adding a small offset to the data during calibration, or by using an OD threshold to remove data below some small OD.

### Parametric Models

Parametric models fit the data after transforming it to ``y=\ln(OD/OD_0)`` and removing non-positive OD values.

- `growth_rate` - return the parameter ``\mu``
- `lagtime` - return the parameter ``\lambda``
- `max_od` - return the upper limit ``exp(A)`` of the growth curve (``+OD_0``)
- `time_to_max_growth` - return the fitted time at maximum growth
- `od_at_max_growth` - return the fitted OD at maximum growth

#### Logistic

The `Logistic` method fits the following curve, based on Zwietering et al. 1990[^2].

```math
\frac{A}{1 + \exp(\frac{4\mu}{A} (\lambda - t) + 2)}
```

[^2]: Zwietering MH, Jongenburger I, Rombouts FM, van't Riet K. Modeling of the bacterial growth curve. Appl Environ Microbiol. 1990;56(6):1875-81. doi: [10.1128/aem.56.6.1875-1881.1990](https://doi.org/10.1128/aem.56.6.1875-1881.1990).

```@docs; canonical=false
Logistic
```

#### Gompertz

The `Gompertz` method fits the following curve, based on Zwietering et al. 1990[^2].

```math
A \exp(-\exp(\frac{\mu e}{A} (\lambda - t) + 1))
```

```@docs; canonical=false
Gompertz
```

#### Modified Gompertz

The `ModifiedGompertz` method adds an exponential decay term to the Gompertz curve.

```math
A \exp(-\exp(\frac{\mu e}{A} (\lambda - t) + 1)) + A \exp(\nu (t-t_\text{shift}))
```

The model is based on Kahm et al. 2010[^3].

[^3]: Kahm M, Hasenbrink G, Lichtenberg-Fraté H, Ludwig J, Kschischo M. grofit: Fitting Biological Growth Curves with R. Journal of Statistical Software. 2010;33(7):1–21. doi: [10.18637/jss.v033.i07](https://doi.org/10.18637/jss.v033.i07).

```@docs; canonical=false
ModifiedGompertz
```

#### Richards

The `Richards` method fits the following curve, based on Zwietering et al. 1990[^2].

```math
A \left(\left(1 + \exp(\nu) \exp(1 + \exp(\nu)) \exp\left(\frac{\mu}{A} (1 + \exp(\nu))^{1 + \exp(-\nu)} (\lambda - t)\right)\right) ^ {-\exp(-\nu)}\right)
```

The original form uses ``\nu\in(0,\inf)``. Here, ``\exp(\nu)`` is used instead, so no constraints are needed on ``\nu``.

```@docs; canonical=false
Richards
```

!!! tip "Help! My growth curve is wrong"
    The most common problem to appear for the growth curve in this method is to have a curve fit which is wildly different to the underlying data (the fitting failed). You can try a different parametric curve, or adjust the fitting parameters such as the initial condition for the parameters, the fitting algorithm or the maximum number of iterations.

### Smoothed Spline

The `SmoothedSpline` method fits a weighted spline to log-scaled OD values using [Dierckx.jl](https://github.com/JuliaMath/Dierckx.jl). The maximum derivative of the fitted spline determines the growth rate.

```@docs; canonical=false
SmoothedSpline
```

!!! tip "Help! My growth curve is wrong"
    The most common problem to appear for the growth curve in this method is to have a predicted maximum growth occuring too early, when the data is very noisy. This only happens if the smoothed spline is overfitting the data (following the noise rather than just the general trends). This can fixed by changing the smoothing parameter `smoothness` (the default is `0.01`).

## OD Thresholds

In some cases, you may want to remove some OD data from the growth rate calculation, for example low OD values where the data is very noisy. You can do this with the `between` function.

For example, `between(od; min_value=0.1)` sets all OD values in `od` that are below 0.1 to `missing`.

For more details on the `between` function, check out the [Other Useful Functions](@ref) page.

## Weighted Least Squares

One of the assumptions in least squares fitting is called homoscedasticity - the noise in the data should have constant variance. However, it is easy to see that after log transforming, the variance in the noise is dependent on OD (low OD has higher variance).

```@setup wls
using Random
Random.seed!(123)
```

```@example wls
using GLM
using Plots
using DataFrames

t = 0:0.01:5
od = exp.(t .- 5)
r = randn(length(t))
y = od .+ 0.01*r

# Remove data that drop OD below 0 before log scaling
t = t[y .> 0]
od = od[y .> 0]
y = y[y .> 0]

p = plot(t, od, label="True OD")
plot!(p, t, y, label="Measured OD")
title!(p, "OD after calibration")
```

Above, we have perfect exponential data with a growth rate of 1, with some normally distribution noise. This is going to represent our data after calibration. Some values drop below zero and are removed so that we can log scale the data and fit a line of best fit.

```@example wls
ly = log.(y)

# Fit lm
df = DataFrame(t=t, ly=ly)
model = lm(@formula(ly ~ t), df)

plot(t, ly, label="log(Measured OD)")
plot!(t, predict(model), label="Fitted Line")
```

This line looks like a good fit, but we can clearly see the change in the variance of the residuals over time.

If we plot just residuals, you can see the variance is highest at early times, when OD is low and reduces significantly as the OD increases.

```@example wls
plot(t, ly .- predict(model), label="Residuals")
```

We can also look at our fit after transforming back from log(OD) to OD.

The fitted line slightly underestimates the values at higher OD, because it weights the larger residuals at lower OD to be more important.

```@example wls
plot(t, exp.(predict(model)), label="Fitted OD")
plot!(t, y, label="Noisy OD")
```

We can repeat this whole process but instead using weighted least squares to account for how this changes the variance of the residuals.

```@example wls
weights = exp.(predict(model)) # Weight residuals by OD
weights = weights ./ sum(weights) .* length(weights) # Normalize weights into frequency weights
model = lm(@formula(ly ~ t), df, weights=weights)

p1 = plot(t, ly, label="log(Measured OD)")
plot!(p1, t, predict(model), label="Fitted Line")

p2 = plot(t, ly .- predict(model), label="Residuals")
plot!(p2, t, weights .* (ly .- predict(model)), label="Weighted Residuals")

p3 = plot(t, exp.(predict(model)), label="Fitted OD")
plot!(p3, t, y, label="Noisy OD")

plot(p1, p2, p3)
```

### How to determine the weights

We start off with a hypothetical model of $OD=A\exp(\mu t) + \varepsilon$, where $\varepsilon \sim N(0,\sigma^2)$.

To map this to linear regression, we take the log of both sides.

```math
\log{(OD)}=\log{(A\exp(\mu t) + \varepsilon)} \\
\log{(OD)}=\log{\left( A\exp(\mu t) \times \left(1 + \frac{\varepsilon}{A\exp(\mu t)} \right) \right)} \\
\log{(OD)}=\log{(A\exp(\mu t))} + \log{\left( 1 + \frac{\varepsilon}{A\exp(\mu t)} \right) }
```

Then we can use the Taylor expansion of $\log(1+x) = x - \frac{x^2}{2} + \dots$, taking only the first order term.

```math
\log{(OD)} \approx \log{(A\exp(\mu t))} + \frac{\varepsilon}{A\exp(\mu t)} \\
\log{(OD)} \approx \log{(A)} + \mu t + \frac{\varepsilon}{A\exp(\mu t)} \\
\log{(OD)} \approx \mu t + c + {\varepsilon^\prime}
```

This is the form we fit our linear model in, and where $\varepsilon^\prime = \frac{\varepsilon}{A\exp(\mu t)}$ but ${A\exp(\mu t)}$ is just our fitted OD, $\widehat{OD}$.

This means that $var(\varepsilon^\prime)=\frac{\sigma^2}{\widehat{OD}^2}$. Since we don't have access to the fitted $\widehat{OD}$ during fitting, we instead run one round of fitting without weights, and use the fitted values as weights for a secondary round of fitting (while many iterations would further remove bias, one iteration is almost always sufficient given the bias introduced from the Taylor expansion of $\log(1+x)$). This is why we used `exp.(predict(model))` in the example above (then adjusted into frequency weights to ensure the correct effective sample size).

We apply this weighting to all least squares calculations for growth rates. The weight is always $\frac{OD}{OD_0}$, since that is the value we log-transform. This applies for the parametric methods, LinearOnLog (and MovingWindow of LinearOnLog), ExpandingWindow, and smoothed splines.

## Uncertainty

For some growth rate methods, we allow the ability to calculate a confidence interval for the growth rate. Setting the keyword argument `uncertainty=true` in either `growth_rate` or `doubling_time` will change the reported growth rate/doubling time to be a measurement with uncertainty, e.g. 0.187 ± 0.015. The uncertainty value reports the standard error of the estimate, so can be used to calculate a confidence interval by converting `a ± b` to `a ± 1.96*b`.

For the methods `LinearOnLog`, `ExpandingWindow`, and `MovingWindow(method=:LinearOnLog)`, the standard error is determined from the linear fit. Note that this means it does not consider how the noise may alter the fitting windows identified in `ExpandingWindow` or `MovingWindow`.

For the method parametric methods, the noise is similarly defined from the nonlinear weighted least squares fit.

For the `SmoothedSpline` method, we utilise a residual bootstrap algorithm to determine the standard error. Residuals are determined from the original spline fit, and new bootstrap residuals are calculated by sampling from these residuals with replacement. New splines are fitted with the same knots as the original fit and the growth rate is calculated on these new splines. We derive 1000 bootstrap samples of the growth rate by resampling from the original residuals, and calculate the standard error of these samples. If the smoothed spline fitting fails to converge, it is ignored from the standard error calculation and no new sample is made to replace it (so fewer than 1000 samples may end up being used).

## Implementation Details

If you want to implement a new growth rate method to be included in the *Longwing Compiler*, you need to:

- Open a pull request with the following code changes
- Define a new struct for your method type in `src/methods.jl`
- The type of that struct is a subtype of `AbstractGrowthRateMethod`
- Define a new method dispatch `growth_rate(data, time_col, ::NameOfNewMethodType)`
- Document that method in the growth rate documentation (this page)

If you are unsure how to do any of these steps, feel free to [open an issue on GitHub](https://github.com/eebio/longwing/issues/new/choose) asking for a new growth rate method and explaining how the method should work.
