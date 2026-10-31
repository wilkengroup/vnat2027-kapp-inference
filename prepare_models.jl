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

function prep_model(model_name, condition; membrane_fraction = 0.12, prot_mass_fraction = 0.458, config)
    optimizer = Gurobi.Optimizer
    settings = []

    if model_name == "vnat"
        model = VibrioNatriegens.build_model()
    elseif model_name == "ecoli"
        model = EscherichiaColi.build_model(simplify_biomass = true)
    else
        @error("No such model!")
    end

    @info "starting model prep" model_name condition config.n_variants membrane_fraction prot_mass_fraction

    @info "simplifying model base" condition
    simplify_base_model(model; condition, config, optimizer, settings)

    @info "preparing minimal models" condition
    prepare_minimal_model(; condition, membrane_fraction, config, optimizer, settings)

    @info "serializing omics" condition
    prepare_omics_models(; condition, prot_mass_fraction, membrane_fraction, config)

    @info "preparing differentiable models" condition
    prepare_diff_models(;
        condition,
        prot_mass_fraction,
        membrane_fraction,
        config,
        optimizer,
        settings,
    )

    @info "done" condition
    nothing
end

function (@main)(ARGS)
    Random.seed!(2026)
    for model_name in ["vnat",]
        for condition in global_config.conditions
            prep_model(model_name, condition; config = global_config)
        end
    end
end
