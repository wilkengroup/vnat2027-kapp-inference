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

function prep_model(model_name, condition, seed; config)
    optimizer = Gurobi.Optimizer
    settings = []

    # need to reload a fresh model here, because the models get modified, cannot store it in the config
    if model_name == "ecoli"
        model = EscherichiaColi.build_model(simplify = true, rename_biomass = true)
    elseif model_name == "vnat"
        model = VibrioNatriegens.build_model()
    else
        @error("No such model found.")
    end

    @info "starting model prep" model_name condition seed config.n_variants

    @info "simplifying model base" condition seed
    simplify_base_model(model; condition, seed, config, optimizer, settings)

    @info "preparing minimal models" condition seed
    prepare_minimal_model(; condition, seed, config, optimizer, settings)

    @info "serializing omics" condition seed
    prepare_omics_models(; condition, seed, config)

    @info "preparing differentiable models" condition seed
    prepare_diff_models(; condition, seed, config, optimizer, settings)

    @info "done" condition
    nothing
end

available_configs = Dict(
    "vnat" => vnat_config, 
    "ecoli" => ecoli_config,  
)

function prepare_model_condition(model_name, condition, seed)
    Random.seed!(seed)
    config = available_configs[model_name]
    prep_model(model_name, condition, seed; config)
end

function prepare_all()
    for model_name in keys(available_configs)
        for condition in available_configs[model_name].conditions
            for seed in [202601:202603]
                prepare_model_condition(model_name, condition, seed)
            end
        end
    end
end
