using DataFrames, DataFramesMeta, CSV, Statistics
using Serialization, JSON
using VibrioNatriegens, EscherichiaColi
using COBREXA, DifferentiableMetabolism, JSONFBCModels
using Gurobi
using Distributions

import COBREXA as X
import AbstractFBCModels as A
import .A.CanonicalModel as CM
import ConstraintTrees as C
import FastDifferentiation as F
const Ex = F.Node
import DifferentiableMetabolism as D
import Random

include("config.jl")

include("src/utils_model_builder.jl")

include("src/prepare_0_simplify_model_base.jl")
include("src/prepare_1_model_minimal.jl")
include("src/prepare_2_serialize_omics.jl")
include("src/prepare_3_differentiable_model.jl")

function prep_model(model_name, condition; config)
    optimizer = Gurobi.Optimizer
    settings = []

    # need to reload a fresh model here, because the models get modified, cannot store it in the config
    if model_name == "ecoli"
        model = EscherichiaColi.build_model(simplify = true, rename_biomass = true)
        # need to inject additional constraints here to prevent infeasible cycles that are possible from the base model (avoid modifying base model for reproducibility)
        model.reactions["G3PD2"].lower_bound = 0 
        model.reactions["VALTA"].upper_bound = 0 
        model.reactions["VPAMTr"].lower_bound = 0
    elseif model_name == "vnat"
        model = VibrioNatriegens.build_model()
    else
        @error("No such model found.")
    end

    @info "starting model prep" model_name condition config.n_variants

    @info "simplifying model base" condition
    simplify_base_model(model; condition, config, optimizer, settings)

    @info "preparing minimal models" condition
    prepare_minimal_model(; condition, config, optimizer, settings)

    @info "serializing omics" condition
    prepare_omics_models(; condition, config)

    @info "preparing differentiable models" condition
    prepare_diff_models(; condition, config, optimizer, settings)

    @info "done" condition
    nothing
end

available_configs = Dict("vnat" => vnat_config, "ecoli" => ecoli_config)

function prepare_model_condition(model_name, condition)
    Random.seed!(2026)
    config = available_configs[model_name]
    prep_model(model_name, condition; config)
end

function prepare_all()
    for model_name in keys(available_configs)
        for condition in available_configs[model_name].conditions
            prepare_model_condition(model_name, condition)
        end
    end
end
