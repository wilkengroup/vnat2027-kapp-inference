
import COBREXA as X
import DifferentiableMetabolism as D
import ConstraintTrees as C
import NLSolversBase
import Random

using Serialization
using COBREXA, JuMP
using Mosek, MosekTools, CliqueTrees
using DifferentiableMetabolism, ConstraintTrees
using LinearAlgebra
using VibrioNatriegens, EscherichiaColi
using Optim, LineSearches
using DataFrames, DataFramesMeta, CSV
using Dates

# we usually parallelize all of this externally, so thread limit is 1 to avoid
# thrashing over individual threads
#
# (makes sense to increase this for local testing)
num_threads = 1
BLAS.set_num_threads(num_threads)
# end of blas

include("config.jl")

const timeout_minutes = 20.0 # 20 minutes per problem seems sensible
const termination_tolerance = 1e-8

const USE_GUROBI = false

if USE_GUROBI
    using Gurobi
    gurobi_config = Gurobi.Env(
        Dict{String,Any}("NumericFocus" => 3, "OutputFlag" => 0, "ThreadLimit" => num_threads),
    )
    optimizer = () -> Gurobi.Optimizer(gurobi_config)
else
    optimizer = () -> begin
        model = Mosek.Optimizer()

        MOI.set(model, MOI.RawOptimizerAttribute("MSK_IPAR_LOG"), 0)
        MOI.set(model, MOI.RawOptimizerAttribute("MSK_IPAR_NUM_THREADS"), num_threads)
        MOI.set(model, MOI.RawOptimizerAttribute("MSK_DPAR_INTPNT_TOL_PATH"), 1e-7) # numeric stability (increase to 1e-6 if problems occur)

        return model
    end
end

"""
This optimizes and differentiates the given model at the optimum, for the
purpose of higher-level optimization. `G` is rewritten by output gradient in
the process.
 """
function fg!(F, G, pvs, enz_kkt, enz, opt, parameters)
    # collect the expected parameter values for DiffMet
    parameter_values = Dict(k => exp(v) for (k, v) in zip(parameters, pvs))
    # notably, the parameters are optimized in log-space to make the values a
    # bit smoother; so in turn we get them log'd and we have to exp them back
    # for the (linear) solvers.

    optimal_solution = D.optimized_values(
        enz,
        parameter_values;
        objective = enz.loss_total.value,
        optimizer = opt,
        sense = X.Minimal,
    )

    isnothing(optimal_solution) && error(Exception("DiffMet optimization failed"))

    if !isnothing(G)
        # derivative of variables wrt parameters
        dx_dk = D.differentiate_solution(
            enz_kkt,
            optimal_solution.primal_values,
            optimal_solution.equality_dual_values,
            optimal_solution.inequality_dual_values,
            parameter_values,
        )

        # derivative of loss function wrt variables
        dL_dx = D.differentiate_function(
            enz_kkt,
            :loss_total,
            optimal_solution.primal_values,
            optimal_solution.equality_dual_values,
            optimal_solution.inequality_dual_values,
            parameter_values,
        )

        # the above is combined into a derivative of loss function wrt.
        # parameters
        G .= ((dx_dk' * dL_dx) .* exp.(pvs))

    end

    if !isnothing(F)
        return optimal_solution.tree.loss_total
    end
end

"""
This is a callback for the optimization process; we use it to get some stats
out of it.
"""
function cb(
    st,
    enz_basic,
    enz,
    parameters,
    opt,
    iterstate,
    loss_state,
    tstart,
    root_dir;
    save_every = 10,
    config,
)

    # if it looks like we got stuck on a problem (all should be solved roughly
    # under 20 minutes, more like 10) we just bail out
    elapsed_time = now() - tstart
    elapsed_time = elapsed_time.value / 1000.0 / 60.0
    if elapsed_time > timeout_minutes
        @warn "Optimization timeout"
        return true
    end

    # update iteration counter
    iterstate[1] += 1
    iter = first(iterstate)

    # for iterations over 10 we only save every few iterations
    if iter > 10 && iter % save_every != 0
        return false
    end

    # get out the parameters and solve the problem with them to see where we're
    # at
    # parameter_values = Dict(k => exp(v) for (k, v) in zip(parameters, st.x))
        parameter_values = Dict(k => exp(v) for (k, v) in zip(parameters, pvs))

    # this is the "basic growth problem" to see how much the model can grow
    growth_solution = D.optimized_values(
        enz_basic,
        parameter_values;
        objective = enz_basic.objective.value,
        optimizer = opt,
        sense = X.Maximal,
    )
    # if it solves, save the fluxes and protein amounts
    if isnothing(growth_solution)
        mu_flux_res = Dict()
        mu_prot_res = Dict()
    else
        mu_flux_res = Dict(string(k) => v for (k, v) in growth_solution.tree.fluxes)
        mu_prot_res =
            Dict(string(k) => v for (k, v) in growth_solution.tree.gene_product_amounts)
    end

    # this is the "parameter optimization" problem, to see how far we are from
    # the achievable optimum
    loss_solution = D.optimized_values(
        enz,
        parameter_values;
        objective = enz.loss_total.value,
        optimizer = opt,
        sense = X.Minimal,
    )

    # collect the global loss and all possible individual loss factors
    obj = loss_solution.tree.loss_total
    loss_res = Dict(
        string(id) => v for
        (id, v) in loss_solution.tree if startswith(string(id), "loss_")
    )
    loss_res["max_growth_rate"] =
        isnothing(growth_solution) ? 0.0 : growth_solution.tree.objective
    # ... and the least-loss fluxes and protein material amounts
    flux_res = Dict(string(k) => v for (k, v) in loss_solution.tree.fluxes)
    prot_res = Dict(string(k) => v for (k, v) in loss_solution.tree.gene_product_amounts)

    # write all this out
    for (id, res) in [
        ("fluxes.tsv", flux_res),
        ("proteins.tsv", prot_res),
        ("mu_fluxes.tsv", mu_flux_res),
        ("mu_prot_res.tsv", mu_prot_res),
        ("losses.tsv", loss_res),
    ]
        open(joinpath(root_dir, id), "a") do io
            for (k, v) in res
                write(io, join((iter, k, v), "\t"), "\n")
            end
        end
    end

    # and also compute and write out the kapps
    open(joinpath(root_dir, "kapps.tsv"), "a") do io
        for (i, p) in enumerate(parameters)
            write(
                io,
                join(
                    (
                        iter,
                        string(p),
                        st.g_x[i],
                        parameter_values[p] / config.unit_correction,
                    ),
                    "\t",
                ),
                "\n",
            )
        end
    end

    @info "Progress:" iter obj elapsed_time

    # terminate if the optimization progress visibly halts
    push!(loss_state, obj)
    if length(loss_state) > 3
        if abs(loss_state[end] - loss_state[end-1]) <= termination_tolerance &&
           abs(loss_state[end-1] - loss_state[end-2]) <= termination_tolerance
            @warn "Stalled optimization"
            return true
        end
    end

    false
end

"""
This runs a single optimization problem (on a condition variant, and there may
be multiple replicates to avoid collisions with multiple threads)
"""
function run(; replicate, condition, seed, variant, config)

    @info "Run start!" num_threads replicate condition variant seed

    Random.seed!(seed*replicate)

    kapp_lb = 0.05 # 1/s
    kapp_ub = 1e7 # 1/s

    # load the differentiable models
    model_root = "$(config.diff_model_path)/$condition/$seed"

    enz_basic = deserialize(joinpath(model_root, "ecfbamodel_$variant.js"))
    parameter_values = deserialize(joinpath(model_root, "parametervalues_$variant.js"))
    enz = deserialize(joinpath(model_root, "lossmodel_$variant.js"))
    enz_kkt = deserialize(joinpath(model_root, "kkteqns_$variant.js"))
    (_, _, _, parameters, _, _, _) = enz_kkt

    # make space for the outputs
    save_dir = "$(config.results_path_base)/$condition/s$seed/v$variant/r$replicate"
    mkpath(save_dir)

    # initialize the values for optimization
    pvs = [
        log(
            parameter_values[p] * (
                config.replicate_variability * rand() - config.replicate_variability/2 + 1
            ),
        ) for p in parameters
    ] # each replicate varies the initial guess by a factor of 2
    iterstate = [0]
    loss_state = Float64[]
    tstart = now()
    lower_bounds = fill(log(kapp_lb * config.unit_correction), length(pvs))
    upper_bounds = fill(log(kapp_ub * config.unit_correction), length(pvs))

    # set up the optimization pipeline
    loss_optimizer = LBFGS(;
        m = 5,
        # alphaguess = LineSearches.InitialPrevious(),
        # linesearch = LineSearches.MoreThuente(),
    )
    options = Optim.Options(
        iterations = 2_000,
        outer_iterations = 1_000,
        f_abstol = 1e-8,
        g_tol = 1e-8,
        outer_g_abstol = 1e-8,
        # time_limit = timeout_minutes, # this is sent to Optim's timer, rather do this manually
        callback = x -> cb(
            x,
            enz_basic,
            enz,
            parameters,
            optimizer,
            iterstate,
            loss_state,
            tstart,
            save_dir;
            save_every = 10,
            config,
        ),
    )

    # run it
    return Optim.optimize(
        NLSolversBase.only_fg!(
            (F, G, x) -> fg!(F, G, x, enz_kkt, enz, optimizer, parameters),
        ),
        lower_bounds,
        upper_bounds,
        pvs,
        Fminbox(loss_optimizer),
        options,
    )
    # the results are not really returned but instead properly stashed away
    # by the callback function
end

"""
Convenience array starter for `run`.
"""
function run_many(; config, conditions, replicates = 1:1, variants = 1:1, seeds=202601:202603)
    for replicate in replicates
        for condition in conditions
            for seed in seeds
                for variant in variants
                    try
                        run(; replicate, condition, seed, variant, config)
                    catch err
                        @error "optimization failure detected" replicate condition seed variant err
                    end
                end
            end
        end
    end
end
