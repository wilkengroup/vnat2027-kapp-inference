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

include("utils_model_builder.jl")

include("prepare_0_simplify_model_base.jl")
include("prepare_1_model_minimal.jl")
include("prepare_2_serialize_omics.jl")
include("prepare_3_differentiable_model.jl")

function prep_model(condition)

    prot_mass_fraction = 0.458
    membrane_fraction = 0.12
    NVARIANTS = 200

    @info "0] Simplify model base"
    outcome = simplify_base_model(condition, prot_mass_fraction, membrane_fraction, NVARIANTS)
    outcome || error("Could not simplify model for $condition")

    @info "1] Prepare minimal model"
    outcome = prepare_minimal_model(condition, prot_mass_fraction, membrane_fraction, NVARIANTS)
    outcome || error("Could not prepare minimal models for $condition")

    @info "2] Serialize omics"
    outcome = get_omics(condition, prot_mass_fraction, membrane_fraction, NVARIANTS)
    outcome || error("Could not prepare omics for $condition")

    @info "3] Prepare differentiable models"
    outcome = get_diff_models(condition, prot_mass_fraction, membrane_fraction, NVARIANTS)
    outcome || error("Could not prepare differentiable models for $condition")

    @info "DONE!"
    nothing
end

