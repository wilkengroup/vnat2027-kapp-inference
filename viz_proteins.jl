using CSV, AlgebraOfGraphics, CairoMakie, DataFrames, DataFramesMeta
using Serialization, VibrioNatriegens

condition = "Succinate"
rootdir = "results_descent/Fit-$condition-atpm-obj-reduced-2"

mw = Dict(
    CSV.File(
        "data/proteomics/vnatriegens/vnat_molar_masses.csv",
        drop = ["Length"],
        types = [String, Float64, Float64],
    ),
)

model = deserialize("results/parameter_estimation/models/$(condition)_simplified.js")
gnlu = Dict(gid => g.name for (gid, g) in model.genes)

df_names = CSV.File("data/13C_MFA/carbon_model/reaction_names.csv") |> DataFrame
pset = String[]
for rid in df_names.RID
    haskey(model.reactions, rid) || continue
    isnothing(model.reactions[rid].gene_association) && continue
    for iso in values(model.reactions[rid].gene_association)
        for p in keys(iso.gene_product_stoichiometry)
            push!(pset, p)
        end
    end
end
unique!(pset)

qprot = DataFrame(CSV.File("results/proteomics/quantitative_proteome.csv"))
@rsubset!(qprot, :Condition == condition)

qprot = @by qprot :Protein begin
    :MF = mean(:MassFraction)
end

prot_mass_fraction = 0.458
@rtransform!(qprot, :Measured_nmol_gdw = :MF * prot_mass_fraction / mw[:Protein] * 10^6) # nmol/gDW


df = DataFrame(Iteration = Int[], Protein = String[], nmol_gdw = Float64[], Replicate = String[])
for dir in readdir(rootdir)
    _df =
        CSV.File(
            joinpath(rootdir, dir, "proteins.tsv"),
            header = ["Iteration", "Protein", "nmol_gdw"],
        ) |> DataFrame
    @rsubset!(_df, :Iteration % 10000 == 0 || :Iteration in [1, 10, 100, 1000, 5000, 10000])
    rep = split(dir, "-")[2]
    _df.Replicate .= rep
    append!(df, _df)
end


df = innerjoin(df, qprot, on = :Protein)
df = @orderby(df, :Iteration)
@rtransform!(df, :Measurement = "Proteomics", :Name = get(gnlu, :Protein, "Missing"))
@rsubset!(df, :Protein in pset)

data(df) * mapping(layout = :Name) * (
    mapping(:Measured_nmol_gdw, color = :Measurement => scale(:Color2)) * visual(HLines, linestyle = :dash) +
    mapping(:Iteration, :nmol_gdw, color = :Replicate) * visual(Lines) 
) |>
draw(
    scales(
        Color2 = (; palette = [:black,],),
    );
    figure = (size = (3000, 2000), title = "Protein concentration over iterations"),
    facet = (linkyaxes = :none,),
    axis = (
        xlabelfont = :bold,
        xlabelsize = 18,
        ylabelfont = :bold,
        ylabelsize = 18,
        # xscale = log10,
        yscale = log10,
    ),
)
