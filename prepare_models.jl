using DataFrames, DataFramesMeta, CSV, Statistics
using Serialization, JSON
using VibrioNatriegens
using Gurobi, COBREXA, DifferentiableMetabolism

import COBREXA as X
import AbstractFBCModels as A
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

function prep_model(
    condition;
    membrane_fraction = 0.12,
    prot_mass_fraction = 0.458,
    config,
)

    # TODO n_variants is in config now
    @info "starting model prep" condition config.n_variants membrane_fractrion prot_mass_fraction

    @info "simplifying model base" condition
    simplify_base_model(; condition, config, optimizer = Gurobi.Optimizer)

    @info "preparing minimal models" condition
    prepare_minimal_model(;
        condition,
        membrane_fraction,
        config.n_variants,
        config,
        optimizer = Gurobi.Optimizer,
    )

    @info "serializing omics" condition
    prepare_omics_models(;
        condition,
        prot_mass_fraction,
        membrane_fraction,
        config.n_variants,
        config,
    )

    @info "preparing differentiable models" condition
    prepare_diff_models(;
        condition,
        prot_mass_fraction,
        membrane_fraction,
        config.n_variants,
        config,
        optimizer = Gurobi.Optimizer
    )

    @info "done" condition
    nothing
end

function (@main)(ARGS)
    Random.seed!(2026)
    for condition in global_config.conditions
        prep_model(condition; config = global_config)
    end
end
