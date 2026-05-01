
using Serialization
using Gurobi, COBREXA, JuMP
using DifferentiableMetabolism, ConstraintTrees
using LinearAlgebra
using VibrioNatriegens
using Optim, LineSearches
import COBREXA as X
import DifferentiableMetabolism as D
import ConstraintTrees as C
import NLSolversBase
using DataFrames, DataFramesMeta
using Dates

const unit_correction = (3600 * 1e-6)
const num_threads = 1
BLAS.set_num_threads(num_threads)

function fg!(F, G, pvs, enz_kkt, enz, opt, parameters)
    parameter_values = Dict(k => exp(v) for (k, v) in zip(parameters, pvs)) # update

    _sol = D.optimized_values(
        enz,
        parameter_values;
        objective = enz.loss_total.value, 
        optimizer = opt,
        sense = X.Minimal,
    )

    if !isnothing(G)
        dx_dk = D.differentiate_solution(
            enz_kkt,
            _sol.primal_values,
            _sol.equality_dual_values,
            _sol.inequality_dual_values,
            parameter_values,
        ) # derivative of variables wrt parameters

        dL_dx = D.differentiate_function(
            enz_kkt,
            :loss_total,
            _sol.primal_values,
            _sol.equality_dual_values,
            _sol.inequality_dual_values,
            parameter_values,
        ) # derivative of loss function wrt variables

        G .= ((dx_dk' * dL_dx) .* exp.(pvs)) # gradient

    end

    if !isnothing(F)
        return _sol.tree.loss_total
    end
end

function cb(st, enz_basic, enz, parameters, opt, iterstate, loss_state, tstart, root_dir; save_every=10)
    
    # prevent getting stuck
    if now() - tstart > Millisecond(1000 * 60 * 20) # 10 min max per problem
        return true
    end

    # update iteration counter
    iterstate[1] += 1
    iter = first(iterstate)

    if !(iter <= 10 || iter % save_every == 0)
        return false
    end
    
    # solve problem
    parameter_values = Dict(k => exp(v) for (k, v) in zip(parameters, st.x)) # update

    # LP
    _sol_mu = D.optimized_values(
        enz_basic,
        parameter_values;
        objective = enz_basic.objective.value,
        optimizer = opt,
        sense = X.Maximal,
    )
    if isnothing(_sol_mu)
        mu_flux_res = Dict()
        mu_prot_res = Dict()
    else
        mu_flux_res = Dict(
            string(k) => v for
            (k, v) in _sol_mu.tree.fluxes
        )
        mu_prot_res = Dict(
            string(k) => v for
            (k, v) in _sol_mu.tree.gene_product_amounts
        ) 
    end

    _sol = D.optimized_values(
        enz,
        parameter_values;
        objective = enz.loss_total.value,
        optimizer = opt,
        sense = X.Minimal,
    )
    
    obj = _sol.tree.loss_total

    loss_res = Dict(
        id => _sol.tree[id] for
        id in filter(startswith("loss_"), string.(collect(keys(_sol.tree))))
    )
    loss_res["max_growth_rate"] = isnothing(_sol_mu) ? 0.0 : _sol_mu.tree.objective

    flux_res = Dict(string(k) => v for (k, v) in _sol.tree.fluxes)
    prot_res = Dict(string(k) => v for (k, v) in _sol.tree.gene_product_amounts)

    # write flux results
    for (id, res) in [
        ("fluxes.tsv", flux_res), 
        ("proteins.tsv", prot_res), 
        ("mu_fluxes.tsv", mu_flux_res), 
        ("mu_prot_res.tsv", mu_prot_res), 
    ]

        open(joinpath(root_dir, id), "a") do io
            for (k, v) in res
                write(io, join((iter, k, v), "\t"), "\n")
            end
        end
    end
    
    # write losses
    open(joinpath(root_dir, "losses.tsv"), "a") do io
        for (k, v) in loss_res
            write(io, join((iter, k, v), "\t"), "\n")
        end
    end

    # write kapps
    open(joinpath(root_dir, "kapps.tsv"), "a") do io
        for (i, p) in enumerate(parameters)
            write(
                io,
                join(
                    (iter, string(p), st.g_x[i], parameter_values[p] / (3600 * 1e-6)),
                    "\t",
                ),
                "\n",
            )
        end
    end

    @info """Progress:
    Iterations= $iter
    Objective = $obj"""

    # termination
    push!(loss_state, obj)
    if length(loss_state) > 2
        l1 = loss_state[end]
        l2 = loss_state[end-1]
        abs(l1 - l2) <= 1e-8 && return true
    end

    false
end

function run_multiple(session, variant_index)
    n = parse(Int, variant_index)
    total_variants = 200
    total_processes = 10
    depth = Int(total_variants / total_processes)
    ds = collect(0:depth-1)

    conditions = ["Glucose" , "Succinate", "Alanine", "Glutamate", "Ribose", "Acetate"]
    # conditions = ["Acetate", "Alanine"]
    # conditions = ["Acetate",]
    # conditions = ["Alanine",]

    variants = string.([depth*n - d for d in ds])
    
    for condition in conditions
        for variant in variants
            try
                run(session, condition, variant)
            catch err
                @warn "$condition run $variant failed."
            end
        end
    end
end

function run(
    session,
    condition,
    variant;
)

    @info "Threads = " * string(num_threads)
    @info "Session = " * session
    @info "Condition = " * condition
    @info "Variant = " * variant

    kapp_lb = 0.1 # 1/s
    kapp_ub = 1e7 # 1/s

    GRB_ENV = Gurobi.Env(
        Dict{String,Any}(
            "NumericFocus" => 3,
            "OutputFlag" => 0,
            "ThreadLimit" => num_threads,
        ),
    )
    opt = () -> Gurobi.Optimizer(GRB_ENV)

    # diff model
    model_root = "results/parameter_estimation/differentiable_models/$condition"

    enz_basic = deserialize(joinpath(model_root, "ecfbamodel_$variant.js"))
    parameter_values = deserialize(joinpath(model_root, "parametervalues_$variant.js"))
    enz = deserialize(joinpath(model_root, "lossmodel_$variant.js"))
    enz_kkt = deserialize(joinpath(model_root, "kkteqns_$variant.js"))
    (_, _, _, parameters, _, _, _) = enz_kkt;

    results_name = condition * "-" * variant

    save_dir = joinpath("results_descent", session)
    isdir(save_dir) || mkdir(save_dir)

    save_dir = joinpath(save_dir, results_name)
    isdir(save_dir) || mkdir(save_dir)

    # init
    pvs = [log(parameter_values[p]) for p in parameters]
    iterstate = [0,]
    loss_state = Float64[]
    tstart = now()

    lower = fill(log(kapp_lb * unit_correction), length(pvs))
    upper = fill(log(kapp_ub * unit_correction), length(pvs))
    inner_opt = LBFGS(;
        m=5,
        # alphaguess = LineSearches.InitialPrevious(),
        # linesearch = LineSearches.MoreThuente(),
    )
    opts = Optim.Options(
        iterations = 2_000,
        outer_iterations = 1_000,
        f_abstol = 1e-8,
        g_tol = 1e-8,
        outer_g_abstol = 1e-8,
        time_limit  = 60 * 20, # timeout after x minutes
        callback = x -> cb(x, enz_basic, enz, parameters, opt, iterstate, loss_state, tstart, save_dir; save_every = 10),
    )

    res = optimize(
        NLSolversBase.only_fg!(
            (F, G, x) -> fg!(F, G, x, enz_kkt, enz, opt, parameters)
        ),
        lower,
        upper,
        pvs, 
        Fminbox(inner_opt),
        opts
    )

    res
end
