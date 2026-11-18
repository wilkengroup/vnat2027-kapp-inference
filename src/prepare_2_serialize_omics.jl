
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

        # mass fraction for each protein from proteomics
        if config.allow_proteomic_sampling
            qprot = @by qprot :Protein begin
                :v = var(log.(:MassFraction))
                :m = mean(log.(:MassFraction))
                :r = length(:MassFraction)
            end
            @rsubset!(qprot, !isnan(:v))
            d0 = 4.0 # DoF, assume 4 replicates available (fine for vibrio data)
            s0sq = median(qprot.v) * 1.44 # median across all proteins is biased low, correct 1.44 at R=3, 1.27 at R=4, be conservative here

            @rtransform!(qprot, :s2m = (d0 * s0sq + (:r - 1) * :v) / (d0 + :r - 1))
            @rtransform!(qprot, :MF = exp(:m .+ sqrt(:s2m / :r) .* rand(TDist(d0 + :r - 1))))

            qprot.MF ./= sum(qprot.MF) # normalize
        else
            qprot = @by qprot :Protein @astable begin
                :MF = mean(:MassFraction)
            end
            qprot.MF ./= sum(qprot.MF) # normalize
        end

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
