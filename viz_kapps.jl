using DataFrames, DataFramesMeta, CSV, CairoMakie, AlgebraOfGraphics, Statistics
include("plot_theme.jl")

condition = "Ribose"
rootdir = "results_descent/Fit-$condition-atpm-obj-reduced-3/"

# focus on some reactions
df_names = CSV.File("data/13C_MFA/carbon_model/reaction_names.csv") |> DataFrame

df = DataFrame(
    Iter = Int[],
    RID = String[],
    Grad = Float64[],
    Kapp = Float64[],
    Rep = String[],
)
for d in readdir(rootdir)
    _df = CSV.File(
            joinpath(rootdir, d, "kapps.tsv"),
            header = ["Iter", "RID", "Grad", "Kapp"],
        ) |> DataFrame
    rep = split(d, "-")[2]
    _df.Rep .= rep
    append!(df, _df)
end
df = innerjoin(df, df_names, on = :RID)

d = @rsubset(df, :Iter % 10_000 == 0 || :Iter in [1, 10, 100, 1000, 10_000])
d = @orderby(d, :Iter)

fig = data(d) * mapping(:Iter, :Kapp, layout = :Name, color = :Rep) * visual(Lines) |> draw(
        scales(Color = (label = "Replicate",)),
        facet = (linkyaxes = :none,),
        figure = (
            size = (2200, 1200),
            # title = "Kapp over gradient descent iterations for central carbon reactions: $rootdir",
            # subtitle = "Replicates are for different kapp initializations (randomized from an ML predicted value). Some initializations led to infeasible simulations, hence the missing replicates.",
        ),
        axis = (
            yscale = log10,
            xlabelfont = :bold,
            xlabelsize = 18,
            ylabelfont = :bold,
            ylabelsize = 18,
            xlabel = "Iteration",
            ylabel = "Kapp [1/s]",
            # xscale = log10,
        ),
    )


# save("imgs/growth-kapps.pdf", fig)
