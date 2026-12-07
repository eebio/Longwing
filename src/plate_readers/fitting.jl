using CurveFit
using NonlinearSolve: solve
using DiffEqParamEstim
using Optim
using Optimization
using Plots
using OrdinaryDiffEqTsit5
using OptimizationOptimJL
using SciMLLogging: None
using DiffEqCallbacks

abstract type AbstractFittingMethod <: AbstractPlateReaderMethod end

"""
    FunctionFit(model::Function, initial_params::Vector{Float64};
        lower_bounds=nothing, upper_bounds=nothing)
    FunctionFit(; model::Function, initial_params::Vector{Float64},
        lower_bounds=nothing, upper_bounds=nothing)

Fit a function to timeseries data.

# Arguments
- `model`: The function to fit. Should be of the form `model(parameters, time)` where `time`
    is in minutes.
- `initial_params`: The initial parameters for starting the fitting.
- `lower_bounds`: The lower bounds for the parameters. Use `nothing` for no lower bounds, or
    a vector of the same length as `initial_params`.
- `upper_bounds`: The upper bounds for the parameters. Use `nothing` for no upper bounds, or
    a vector of the same length as `initial_params`.

"""
struct FunctionFit <: AbstractFittingMethod
    model::Function
    initial_params::Vector{Float64}
    lower_bounds::Union{Nothing,Vector{Float64}}
    upper_bounds::Union{Nothing,Vector{Float64}}
end

function FunctionFit(model::Function, initial_params::Vector{Float64}; lower_bounds::Union{Nothing,Vector{Float64}}=nothing, upper_bounds::Union{Nothing,Vector{Float64}}=nothing)
    return FunctionFit(model, initial_params, lower_bounds, upper_bounds)
end

function FunctionFit(; model::Function, initial_params::Vector{Float64}, lower_bounds::Union{Nothing,Vector{Float64}}=nothing, upper_bounds::Union{Nothing,Vector{Float64}}=nothing)
    return FunctionFit(model, initial_params, lower_bounds, upper_bounds)
end

"""
    fit(data::DataFrame, time::DataFrame, fit_method; plot_directory=nothing)
    fit(data::DataFrame, time::DataFrame, fit_window,
    fit_method::Union{TMSD, HMSD, InternalTMSD};
        saturation_time=nothing, plot_directory=nothing)

Fit a model to timeseries data as specified by `fit_method`.

# Arguments
- `data`: A DataFrame containing the timeseries data to fit. Each column should correspond
    to a different well or sample.
- `time`: A DataFrame containing the time points corresponding to the data.
- `fit_method`: An instance of a fitting method, such as `FunctionFit` or `DiffEqFit`,
    specifying the model and fitting parameters. You can also provide some of the
    `quantification` methods, such as `TMSD`, `HMSD`, or `InternalTMSD`, which will be
    converted to a suitable `DiffEqFit` for inferring the mass action production rate (and
    fitted initial concentration) as used by Clearissa. For HMSD specifically, you must
    provide a `saturation_time` keyword argument which will be used to infer the initial
    substrate complex concentration.
- `fit_window`: A tuple specifying the time window (in minutes) over which to fit the
    model. Only data within this time window will be used for fitting. Only applicable when
    using `TMSD`, `HMSD`, or `InternalTMSD` as the `fit_method`.
- `plot_directory`: Optional. If provided, plots of the fits will be saved to this
    directory.
"""
function fit(data, time, fit_method::FunctionFit; plot_directory=nothing)
    plot_directory = process_plot_directory(plot_directory)
    # Rescale time from ms to minutes
    time = time[!, 1] ./ 60000
    out = DataFrame()
    for name in names(data)
        prob = NonlinearCurveFitProblem(ScalarModel(fit_method.model), fit_method.initial_params, time, data[!, name]; lb=fit_method.lower_bounds, ub=fit_method.upper_bounds)
        result = solve(prob)
        if SciMLBase.successful_retcode(result)
            out[!, name] = coef(result)
        else
            println("Fit for $(name) did not converge. Retcode: $(result.retcode)")
            out[!, name] = fill(NaN, length(fit_method.initial_params))
        end
        out[!, name] = coef(result)
        if !isnothing(plot_directory)
            p = plot(time, data[!, name], label="Data", xlabel="Time (min)", color=:black, linewidth=2)
            plot!(p, time, fitted(result), label="Final Fit", linestyle=:dash, color=:green, linewidth=2)
            plot!(p, time, [fit_method.model(fit_method.initial_params, x) for x in time], label="Initial Guess", linestyle=:dash, color=:red, linewidth=2)
            savefig(p, joinpath(plot_directory, "FunctionFit_$(name).png"))
        end
    end
    return out
end

"""
    DiffEqFit(model, initial_guess, prob_generator;
        lower_bounds=nothing, upper_bounds=nothing, solve_args=NamedTuple(), save_index=1)

Fit a differential equation model to timeseries data.

# Arguments
- `model`: An `ODEProblem` representing the differential equation model to fit.
- `initial_guess`: An initial parameter guess for the fitting. Can be a vector of floats or
    a dictionary mapping well names to vectors of floats.
- `prob_generator`: A function that generates a new `ODEProblem` given the model and
    parameters. Should have the signature `prob_generator(prob, p, name)`.
- `lower_bounds`: Optional lower bounds for the parameters. Use `nothing` for no lower
    bounds, or a vector of the same length as `initial_guess`.
- `upper_bounds`: Optional upper bounds for the parameters. Use `nothing` for no upper
    bounds, or a vector of the same length as `initial_guess`.
- `solve_args`: A named tuple of additional arguments to pass to the ODE solver.
- `save_index`: The index of the ODE state vector that corresponds to the observable being
    fitted. Defaults to 1.
"""
struct DiffEqFit <: AbstractFittingMethod
    model::ODEProblem
    initial_guess::Union{Vector{Float64}, Dict{String, Vector{Float64}}}
    prob_generator::Function
    lower_bounds::Union{Vector{Float64},Nothing}
    upper_bounds::Union{Vector{Float64},Nothing}
    solve_args::NamedTuple
    save_index::Integer
end

function DiffEqFit(model::ODEProblem,
    initial_guess::Union{Vector{Float64}, Dict{String, Vector{Float64}}},
    prob_generator::Function;
    lower_bounds::Union{Vector{Float64},Nothing}=nothing,
    upper_bounds::Union{Vector{Float64},Nothing}=nothing,
    solve_args::NamedTuple=(;),
    save_index::Integer=1)
    return DiffEqFit(model, initial_guess, prob_generator, lower_bounds, upper_bounds, solve_args, save_index)
end

function DiffEqFit(;
    model::ODEProblem,
    initial_guess::Union{Vector{Float64}, Dict{String, Vector{Float64}}},
    prob_generator::Function,
    lower_bounds::Union{Vector{Float64},Nothing}=nothing,
    upper_bounds::Union{Vector{Float64},Nothing}=nothing,
    solve_args::NamedTuple=(;),
    save_index::Integer=1)
    return DiffEqFit(model, initial_guess, prob_generator, lower_bounds, upper_bounds, solve_args, save_index)
end

function fit(data, time, fit_method::FunctionFit; plot_directory=nothing)
    plot_directory = process_plot_directory(plot_directory)
    time = time[!, 1] ./ 60000
    out = DataFrame()
    for name in names(data)
        initial_guess = fit_method.initial_guess isa Dict ? fit_method.initial_guess[name] : fit_method.initial_guess
        prob_generator(prob, p) = fit_method.prob_generator(prob, p, name)
        prob = prob_generator(fit_method.model, initial_guess)
        cost_function = build_loss_objective(prob, Tsit5(), L2Loss(time, data[!, name]), Optimization.AutoForwardDiff(), maxiters=100, prob_generator=prob_generator, verbose=None(), save_idxs=fit_method.save_index, fit_method.solve_args...)

        optprob = Optimization.OptimizationProblem(cost_function, initial_guess; lb=fit_method.lower_bounds, ub=fit_method.upper_bounds)
        sol = solve(optprob, Optim.BFGS())
        out[!, name] = sol.u
        if !isnothing(plot_directory)
            # Fitted values
            pr = prob_generator(prob, sol.u)
            s = solve(pr, Tsit5(), saveat=time)
            p = plot(time, data[!, name], label="Data", xlabel="Time (min)", color=:black, linewidth=2)
            plot!(p, s.t, s[fit_method.save_index, :], label="Final Fit", linestyle=:dash, color=:green, linewidth=2)
            # Initial parameters
            pr = prob_generator(prob, initial_guess)
            s = solve(pr, Tsit5(), saveat=time)
            plot!(p, s.t, s[fit_method.save_index, :], label="Initial Guess", linestyle=:dash, color=:red, linewidth=2)
            savefig(p, joinpath(plot_directory, "DiffEqFit_$(name).png"))
        end
    end
    return out
end

function fit(data, time, fit_window, fit_method::Union{TMSD, HMSD, InternalTMSD}; saturation_time = nothing, plot_directory=nothing)
    # Find Z_0 as average over saturation phase
    if fit_method isa HMSD && isnothing(saturation_time)
        error("Saturation time must be provided for HMSD fitting.")
    elseif isnothing(saturation_time)
        saturation_time = fit_method.saturation_time
    end
    z0 = mean_in_window(data, time, saturation_time)
    function f(u, k, t)
        return k[1] * (k[2] - u) * (k[3] - u)
    end
    data = between_times(data, time; mint = fit_window[1], maxt = fit_window[2])
    time = between_times(time, time; mint = fit_window[1], maxt = fit_window[2])
    # Drop rows with any missing value in data or time, keeping rows aligned
    keep = completecases(data) .& completecases(time)
    data = disallowmissing(data[keep, :])
    time = disallowmissing(time[keep, :])
    affect!(integrator) = (integrator.p[2] = integrator.p[4])
    prob = ODEProblem(f, 0.0, fit_window, [6e-3, 0.0, 1.0, 1.0]; callback = PresetTimeCallback(fit_window[1], affect!)) # Rate is units of nM^-1min^-1 (equivalent to 10^5 M^-1s^-1)
    new_fit_method = DiffEqFit(prob, [6e-3, 1.0], (prob, p, name) -> (remake(prob, p=[p[1], 0, z0[1, name], p[2]])))
    return fit(data, time, new_fit_method; plot_directory=plot_directory)
end
