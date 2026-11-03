
"""
This simply glues proteomic measurements to the generated model variants
"""
function prepare_omics_models(; condition, config)
    save_dir = joinpath(config.omics_path, condition)
    mkpath(save_dir)

    masses = config.gene_product_molar_masses

    for variant in string.(1:config.n_variants)

        # pop the model
        model = deserialize(joinpath(config.model_path, condition, "model_$variant.js"))

        # this is the proteomic measurement
        qprot = DataFrame(CSV.File(config.quantitative_proteomics_csv))
        @rsubset!(qprot, :Condition == condition)

        # mass fraction for each protein from proteomics
        qprot = @by qprot :Protein @astable begin
            :MF = mean(:MassFraction)
        end
        qprot.MF ./= sum(qprot.MF) # normalize

        # the measurements are in nmol/gDW so we convert to mmol
        @rtransform!(
            qprot,
            :nmol_gdw = 1e6 * :MF * config.prot_mass_fraction / masses[:Protein]
        )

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
