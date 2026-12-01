
"""
This simply glues proteomic measurements to the generated model variants
"""
function prepare_omics_models(; condition, seed, config)
    save_dir = "$(config.omics_path)/$condition/$seed"
    mkpath(save_dir)

    masses = config.gene_product_molar_masses

    for variant in string.(1:config.n_variants)

        # pop the model
        model = deserialize("$(config.model_path)/$condition/$seed/model_$variant.js")

        # this is the proteomic measurement
        qprot = DataFrame(CSV.File(config.quantitative_proteomics_csv))
        @rsubset!(qprot, :Condition == condition)

        # the mass and molefractions come pre-calculated from the sources
        @rename!(qprot, :nmol_gdw = :MoleFraction, :MF = :MassFraction)

        # we select only the genes that were retained in the model variant we use
        gids = collect(keys(model.genes))
        @rsubset!(qprot, :Protein in gids)

        # save molar fractions and mass fractions
        serialize(
            joinpath(save_dir, "proteome_molefracs_$variant.js"),
            Dict(Symbol(row.Protein) => row.nmol_gdw for row in eachrow(qprot)),
        )

        serialize(
            joinpath(save_dir, "proteome_massfracs_$variant.js"),
            Dict(Symbol(row.Protein) => row.MF for row in eachrow(qprot)),
        )
    end
end
