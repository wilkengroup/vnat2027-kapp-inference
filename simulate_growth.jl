using DataFrames, DataFramesMeta, CSV, Statistics
using Serialization, JSON
using VibrioNatriegens
using Gurobi, COBREXA
import COBREXA as X
import AbstractFBCModels as A
import ConstraintTrees as C
include("utils_model_builder.jl")

function get_growth_prediction(condition; use_ml = false, use_kapp = false, use_kmax = false)
    model = VibrioNatriegens.build_model()

    # remove default carbon source
    model.reactions["EX_15903"].lower_bound = 0

    # identify blocked reactions
    carbonsources = Dict(
        "Ribose" => "EX_47013",
        "Glucose" => "EX_15903",
        "Glutamate" => "EX_29985",
        "Acetate" => "EX_30089",
        "Succinate" => "EX_30031",
        "Alanine" => "EX_57972",
        "Glycerol" => "EX_17754",
    )

    uptake_fluxes = Dict(
        "Ribose" => -15.963,
        "Glucose" => -21.32,
        "Glutamate" => -14.62,
        "Acetate" => -38.84,
        "Succinate" => -23.43,
        "Alanine" => -30.16,
        "Glycerol" => 0.0,
    )

    # completely remove these transporters
    transporters_to_remove = [
        String(r.RID) for r in
        CSV.File("results/parameter_estimation/transporter_simplification/transporters.tsv")
    ] 

    # helper function to identify transporters
    istransporter(rid) =
        startswith(rid, "SYM_") ||
        startswith(rid, "ANTI_") ||
        startswith(rid, "PERM_") ||
        startswith(rid, "DF_") ||
        startswith(rid, "EX_") ||
        startswith(rid, "ABC_") ||
        startswith(rid, "PTS_")

    # remove transporters and if kept, set GRR to nothing
    for (rid, rxn) in model.reactions
        if istransporter(rid)
            if rid in transporters_to_remove
                delete!(model.reactions, rid)
            end
            # no transporters get GRRs
            rxn.gene_association = nothing
        end
    end

    mw = Dict(
        CSV.File(
            "data/proteomics/vnatriegens/vnat_molar_masses.csv",
            drop = ["Length"],
            types = [String, Float64, Float64],
        ),
    )

    scale_kcat = 3600 * 1e-6

    # get kcat predictions by reaction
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

    # choose kinetics
    if use_ml && !use_kapp && !use_kmax
    elseif !use_ml && use_kapp && !use_kmax
        kapps = CSV.File("best_fit_kapps.csv") |> DataFrame
        
        @rsubset!(kapps, :Condition == condition)
        
        kapps = @by kapps :RID begin
            :Kapp = mean(:Kapp)
        end

        for r in eachrow(kapps)
            kcat_predictions[r.RID] = r.Kapp * scale_kcat
        end

    elseif !use_ml && !use_kapp && use_kmax
        kapps = CSV.File("best_fit_kapps.csv") |> DataFrame
        

        kapps = @by kapps [:Condition, :RID] begin
            :Kapp = mean(:Kapp)
        end

        kmaxs = @by kapps :RID begin
            :Kmax = maximum(:Kapp)
        end

        for r in eachrow(kmaxs)
            kcat_predictions[r.RID] = r.Kmax * scale_kcat
        end

    else
        error("Choose only one set of kinetics.")
    end

    # convert grrs to cobrexa format
    avg_kcat = 300 * scale_kcat
    vx(iso, rid) = COBREXA.Isozyme(
        iso.gene_product_stoichiometry,
        get(kcat_predictions, rid, avg_kcat),
        get(kcat_predictions, rid, avg_kcat),
    )

    condition_ex_rid = carbonsources[condition]
    model.reactions[condition_ex_rid].lower_bound = uptake_fluxes[condition]

    rid_grrs = Dict(
        rid => model.reactions[rid].gene_association for
        rid in A.reactions(model) if !isnothing(model.reactions[rid].gene_association)
    )

    reaction_isozymes = Dict(k => Dict(kk => vx(vv, k) for (kk, vv) in v) for (k, v) in rid_grrs)

    membrane_gids = get_membrane_genes(model)
    all_gids = collect(keys(model.genes))
    total_cap = 0.34 * 0.45 * 1e6 # g/gprot * gprot / gDW * scaling [just to get in the ball park]
    membrane_fraction = 0.12

    ct = enzyme_constrained_flux_balance_constraints(
        model;
        reaction_isozymes,
        gene_product_molar_masses = mw,
        capacity = Dict(:membrane => (Symbol.(membrane_gids), total_cap * membrane_fraction), :total => (Symbol.(all_gids), total_cap)),
    )

    sol = X.optimized_values(
        ct,
        optimizer = Gurobi.Optimizer,
        objective = ct.objective.value,
        sense = X.Maximal,
    )

    isnothing(sol) && return missing
    return sol.objective
end


conditions = ["Glucose", "Succinate", "Alanine", "Ribose", "Glutamate", "Acetate"]
mus = [1.74, 1.05, 0.95, 0.87, 0.67, 0.63]

ml_mus = [get_growth_prediction(condition, use_ml = true, use_kapp = false, use_kmax = false) for condition in conditions]
kapp_mus = [get_growth_prediction(condition, use_ml = false, use_kapp = true, use_kmax = false) for condition in conditions]
kmax_mus = [get_growth_prediction(condition, use_ml = false, use_kapp = false, use_kmax = true) for condition in conditions]

df = DataFrame(
    Condition = repeat(conditions, outer = 4),
    Kinetics = [fill("ML", 6); fill("Kapp", 6); fill("Kmax", 6); fill("Exp.", 6)],
    GrowthRate = float.([ml_mus; kapp_mus; kmax_mus; mus])
)

CSV.write("growth_rate_predictions.csv", df)

using CairoMakie, AlgebraOfGraphics

(
    data(df) * mapping(:Condition, :GrowthRate, dodge_x = :Kinetics, color = :Kinetics) * visual(Scatter)
) |> draw(
    scales(
        DodgeX = (; width = 0.6,),
    ),
)
