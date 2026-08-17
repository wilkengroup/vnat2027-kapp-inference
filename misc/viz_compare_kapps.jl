using DataFrames, DataFramesMeta, CSV, CairoMakie, AlgebraOfGraphics, Statistics

function get_kapps(rootdir)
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
        _df =
            CSV.File(
                joinpath(rootdir, d, "kapps.tsv"),
                header = ["Iter", "RID", "Grad", "Kapp"],
            ) |> DataFrame
        rep = split(d, "-")[2]
        _df.Rep .= rep
        append!(df, _df)
    end
    df = innerjoin(df, df_names, on = :RID)
    @rsubset(df, :Iter % 10_000 == 0 || :Iter in [1, 10, 100, 1000,])
end

d1 = get_kapps("results_descent/Fit-membrane-isozymes-thresh02/")
d1.Condition .= "3X"
@subset!(d1, :Rep .== "7")

d2 = get_kapps("results_descent/Fit-membrane-isozymes-thresh02-10X/")
d2.Condition .= "10X"

df = vcat(d1, d2)

@rtransform!(df, :Rep = "R: " * :Rep * " - " * :Condition)
df = @orderby(df, :Iter)

fig =
    data(df) * mapping(:Iter, :Kapp, layout = :Name, color = :Rep) * visual(Lines) |> draw(
        scales(Color = (label = "Replicate",)),
        facet = (linkyaxes = :none,),
        figure = (
            size = (2200, 1200),
            title = "Kapp over gradient descent iterations for central carbon reactions",
            subtitle = "Replicates are for different kapp initializations (randomized from an ML predicted value). Some initializations led to infeasible simulations, hence the missing replicates.",
        ),
        axis = (
            yscale = log10,
            xlabelfont = :bold,
            xlabelsize = 18,
            ylabelfont = :bold,
            ylabelsize = 18,
            xlabel = "Iteration",
            ylabel = "Kapp [1/s]",
            xscale = log10,
        ),
        legend=(position=:bottom,),
    )
# save("imgs/compare_kapps.pdf", fig)
