using DataFrames, DataFramesMeta, CSV, Statistics
using Serialization, JSON
using VibrioNatriegens
using Gurobi, COBREXA
import COBREXA as X
import AbstractFBCModels as A
import ConstraintTrees as C
import DifferentiableMetabolism as D
using FastDifferentiation
const scale_kcat = 3600 * 1e-6

carbonsources = Dict(
    "Glucose" => "EX_15903",
    "Succinate" => "EX_30031",
    "Alanine" => "EX_57972",
    "Glutamate" => "EX_29985",
    "Ribose" => "EX_47013",
    "Acetate" => "EX_30089",
)       

dirs = [split(d, "-") for d in readdir("results_descent/Fit")]

df = DataFrame(
    Condition=String[], 
    Variant = String[],
    Objective = String[], 
    Source = String[], 
    Growth = Union{Missing, Float64}[], 
    MembraneCapacity = Union{Missing, Float64}[], 
    TotalCapacity = Union{Missing, Float64}[],
)

for (condition, variant) in dirs

    begin
    kcat_predictions = Dict(CSV.File("results/turnup/kcat_predictions.csv"))
    kcat_predictions["H_ATPsynthase"] = 1000.0
    kcat_predictions["Na_ATPsynthase"] = 1000.0
    kcat_predictions["cyt_bo"] = 200
    kcat_predictions["cyt_bd"] = 200
    kcat_predictions["cyt_cv"] = 200
    kcat_predictions["cyt_bc1"] = 200
    kcat_predictions["nqr"] = 1000
    kcat_predictions["40523"] = 200
    kcat_predictions["12556"] = 100 # PGL
    kcat_predictions["17089"] = 100 # EDA
    kcat_predictions["17277"] = 100 # EDD
    kcat_predictions["10116"] = 30 # GND
    kcat_predictions["33023"] = 30 # GND
    kcat_predictions["12653"] = 72.0 # ME
    kcat_predictions["18253"] = 72.0 # ME
    kcat_predictions["16249"] = 1000 # G6PI
    kcat_predictions["11816"] = 1000 # PGI
    kcat_predictions["16109"] = 1000 # PFK
    kcat_predictions["14729"] = 1000 # FBA
    kcat_predictions["18585"] = 1000 # TPI
    kcat_predictions["14801"] = 1000 # PGK
    kcat_predictions["15901"] = 1000 # PGM
    kcat_predictions["10164"] = 1000 # ENO
    kcat_predictions["18157"] = 1000 # PYK
    kcat_predictions["28042"] = 200 # PDH
    kcat_predictions["17661"] = 1000 # SUCOAS
    for (k, v) in kcat_predictions
        kcat_predictions[k] = v * scale_kcat # M/h
    end
    end

    kapps = CSV.File("best_fit_kapps.csv") |> DataFrame
    @rsubset!(kapps, :Condition == condition, :Rep == parse(Int, variant))
    kapp_dict = Dict(Symbol(r.RID) => r.Kapp for r in eachrow(kapps))

    kmaxs = CSV.File("best_fit_kapps.csv") |> DataFrame
    kmaxs = @by kmaxs :RID begin
        :Kmax = maximum(:Kapp)
    end
    kmax_dict = Dict(Symbol(r.RID) => r.Kmax for r in eachrow(kmaxs))

    modelroot = joinpath("results", "parameter_estimation", "differentiable_models", condition)
    model = deserialize(joinpath(modelroot, "ecfbamodel_$variant.js"))
    parameter_values_kmax = deserialize(joinpath(modelroot, "parametervalues_$variant.js"))
    parameter_values_kapp = deserialize(joinpath(modelroot, "parametervalues_$variant.js"))
    parameter_values_ml = deserialize(joinpath(modelroot, "parametervalues_$variant.js"))
    enz = deserialize(joinpath(modelroot, "lossmodel_$variant.js"))

    for (k, v) in parameter_values_kmax
        parameter_values_kmax[k] = haskey(kmax_dict, k) ? kmax_dict[k] * scale_kcat : v
    end
    for (k, v) in parameter_values_kapp
        parameter_values_kapp[k] = haskey(kapp_dict, k) ? kapp_dict[k] * scale_kcat : v
    end
    for (k, v) in parameter_values_ml
        parameter_values_ml[k] = haskey(kcat_predictions, string(k)) ? kcat_predictions[string(k)] * scale_kcat : v
    end

    memcap = model.gene_product_capacity[:membrane].bound.upper
    totalcap = model.gene_product_capacity[:total].bound.upper

    # model.gene_product_capacity.membrane.bound = C.Between(0, 1000_000.0)

    for (pvname, pvs) in [
        ("kmax",parameter_values_kmax), 
        ("kcat",parameter_values_ml), 
        ("kapp",parameter_values_kapp), 
        ("kapp-unconstrained", parameter_values_kapp),
        ("kmax-unconstrained",parameter_values_kmax), 
    ]
        if pvname == "kapp-unconstrained" || pvname == "kmax-unconstrained" 
            model.fluxes[Symbol(carbonsources[condition])].bound = C.Between(-1000, 0)
        end

        # LP
        sol = D.optimized_values(
            model,
            pvs;
            objective = model.objective.value,
            optimizer = Gurobi.Optimizer,
            sense = X.Maximal,
        )
        push!(df,
            (
                condition,
                variant,
                "Growth",
                pvname,
                isnothing(sol) ? missing : sol.tree.objective,
                isnothing(sol) ? missing : sol.tree.gene_product_capacity.membrane / memcap,
                isnothing(sol) ? missing : sol.tree.gene_product_capacity.total / totalcap,
            )
        )

        pvname == "kapp-unconstrained" && continue
        sol2 = D.optimized_values(
            enz,
            pvs;
            objective = enz.loss_total.value,
            optimizer = Gurobi.Optimizer,
            sense = X.Minimal,
        )
        push!(
            df,
            (
                condition,
                variant,
                "Loss",
                pvname,
                isnothing(sol2) ? missing : sol2.tree.objective,
                isnothing(sol2) ? missing : sol2.tree.gene_product_capacity.membrane / memcap,
                isnothing(sol2) ? missing : sol2.tree.gene_product_capacity.total / totalcap,
            )
        )
    end
end

CSV.write("model_summary.csv", df,)
