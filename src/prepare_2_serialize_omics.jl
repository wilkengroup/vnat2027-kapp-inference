

function get_omics(condition, prot_mass_fraction, membrane_fraction, NVARIANTS, flux_tol = 1e-3)
    mw = Dict(
        CSV.File(
            "data/proteomics/vnatriegens/vnat_molar_masses.csv",
            drop = ["Length"],
            types = [String, Float64, Float64],
        ),
    )

    save_dir = "results/parameter_estimation/omics/$condition"
    isdir("results/parameter_estimation/omics") || mkdir("results/parameter_estimation/omics")
    isdir(save_dir) || mkdir(save_dir)

    for variant in string.(1:NVARIANTS)

        model = deserialize("results/parameter_estimation/models/$(condition)/model_$variant.js")
    
        qprot = DataFrame(CSV.File("results/proteomics/quantitative_proteome.csv"))
        @rsubset!(qprot, :Condition == condition)

        qprot = @by qprot :Protein begin
            :MF = mean(:MassFraction)
        end

        @rtransform!(qprot, :nmol_gdw = :MF * prot_mass_fraction / mw[:Protein] * 10^6) # nmol/gDW

        gids = collect(keys(model.genes))
        @rsubset!(qprot, :Protein in gids)

        # get proteomic data
        mfd = Dict(Symbol(row.Protein) => row.nmol_gdw for row in eachrow(qprot))
        serialize(joinpath(save_dir, "proteome_molefracs_$variant.js"), mfd)

        mfd = Dict(row.Protein => row.MF for row in eachrow(qprot))
        serialize(joinpath(save_dir, "proteome_massfracs_$variant.js"), mfd)
    end
    
    return true
end
