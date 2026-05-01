using CSV, AlgebraOfGraphics, CairoMakie, DataFrames, DataFramesMeta

condition = "Succinate"
rootdir = "results_descent/Fit-$condition-atpm-obj-reduced"

df = DataFrame(Iteration = Int[], Flux = Float64[], Replicate = String[])
for dir in readdir(rootdir)
    _df =
        CSV.File(
            joinpath(rootdir, dir, "fluxes.tsv"),
            header = ["Iteration", "Reaction", "Flux"],
        ) |> DataFrame
    @rsubset!(_df, :Iteration % 50_000 == 0 || :Iteration in [1, 10, 100, 1000, 5000, 10000], :Reaction .== "ATPM")
    @select!(_df, :Iteration, :Flux)
    rep = split(dir, "-")[2]
    _df.Replicate .= rep
    append!(df, _df)
end

df = @orderby(df, :Iteration)

data(df) * mapping(:Iteration, :Flux, color = :Replicate) * visual(Lines) |> draw(    
    figure = (size = (800, 600), title = "ATPM"),
    axis = (
        xlabelfont = :bold,
        xlabelsize = 18,
        ylabelfont = :bold,
        ylabelsize = 18,
        # xscale = log10,
    ),)

_df = @by df :Iteration begin
    :Flux = mean(:Flux)
end
_df = @orderby(_df, :Iteration)

data(_df) * mapping(:Iteration, :Flux) * visual(Lines) |> draw(    
    figure = (size = (800, 600), title = "ATPM"),
    axis = (
        xlabelfont = :bold,
        xlabelsize = 18,
        ylabelfont = :bold,
        ylabelsize = 18,
        xscale = log10,
    ),)
