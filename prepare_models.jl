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

function prep_model(condition, seed; config)
    optimizer = Gurobi.Optimizer
    settings = []

    # need to reload a fresh model here, because the models get modified, cannot store it in the config
    model = EscherichiaColi.build_model(simplify = false, rename_biomass = true, simplify_biomass = true)

    @info "starting model prep" condition seed config.n_variants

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

function prepare_model_condition(condition)
    config = ecoli_config
    for seed in 202601:202603
        Random.seed!(seed)
        prep_model(condition, seed; config)
    end
end

function prepare_all()
    for condition in ecoli_config.conditions
        prepare_model_condition(condition, seed)
    end
end
