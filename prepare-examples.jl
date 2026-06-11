using COBREXA
using VibrioNatriegens, Serialization, CSV, DataFrames
using AbstractFBCModels, JSONFBCModels, SBMLFBCModels

example_dir = "/home/stelmo/vibrio-natriegens-apparent-turnover-numbers-example-simulations/data/"

condition_variants = [
    ("Glucose", "2"),
    ("Succinate", "98"),
    ("Alanine", "38"),
    ("Ribose", "3"),
    ("Glutamate", "79"),
    ("Acetate", "72"),
]

for (condition, variant) in condition_variants

    model = deserialize("results/parameter_estimation/models/$(condition)/model_$variant.js")

    # save models
    m = convert(JSONFBCModels.JSONFBCModel, model)
    model_name = "$condition-vibrio-natriegens-model.json"
    AbstractFBCModels.save(m, "examples/"*model_name)
    cp("examples/"*model_name, example_dir*model_name, force=true)

    # get the actual proteome the model captures
    massfd = deserialize(
        "results/parameter_estimation/omics/$(condition)/proteome_massfracs_$variant.js",
    )
    df = DataFrame(Protein = collect(keys(massfd)), MassFraction = collect(values(massfd)))
    mfd_name = "$condition-proteomics-mass-fraction.csv"
    CSV.write("examples/"*mfd_name, df)
    cp("examples/"*mfd_name, example_dir*mfd_name, force=true)

    molfd = deserialize(
        "results/parameter_estimation/omics/$(condition)/proteome_molefracs_$variant.js",
    )
    df = DataFrame(Protein = collect(keys(molfd)), AbsoluteMoleFraction = collect(values(molfd)))
    moldf_name = "$condition-proteomics-absolute-mole-fraction.csv"
    CSV.write("examples/"*moldf_name, df)
    cp("examples/"*moldf_name, example_dir*moldf_name, force=true)


    # load condition specific data
    cond_fluxes_dict = deserialize("results/parameter_estimation/omics/$(condition)/fluxes_$variant.js")
    df = DataFrame(Reaction = collect(keys(cond_fluxes_dict)), Flux = collect(values(cond_fluxes_dict)))
    flux_name = "$condition-fluxes.csv"
    CSV.write("examples/"*flux_name, df)
    cp("examples/"*flux_name, example_dir*flux_name, force=true)

    # get initial parameter values

    reaction_isozymes = deserialize(
    "results/parameter_estimation/models/$condition/reaction_isozymes_$variant.js",
    )
    df = DataFrame(Reaction = String[], Isozyme = String[], Protein = String[], Stoichiometry = Int[], KcatReverse = Float64[], KcatForward = Float64[])
    for (rxn, v1) in reaction_isozymes
        for (iso, v2) in v1
            kr = v2.kcat_reverse
            kf = v2.kcat_forward
            for (g, s) in v2.gene_product_stoichiometry
                push!(
                    df, (
                        rxn,
                        iso,
                        g,
                        s,
                        kr,
                        kf
                    )
                )
            end
        end
    end
    df
    iso_name = "$condition-reaction-isozymes.csv"
    CSV.write("examples/"*iso_name, df)
    cp("examples/"*iso_name, example_dir*iso_name, force=true)


end
