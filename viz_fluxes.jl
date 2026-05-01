using CSV, AlgebraOfGraphics, CairoMakie, DataFrames, DataFramesMeta
include("plot_theme.jl")

condition = "Succinate"
rootdir = "results_descent/Fit"

df_fluxes = DataFrame(CSV.File("results/intracellular_fluxes/prepared_mfa_fluxes.tab"))
@rsubset!(df_fluxes, sign(:LB) == sign(:UB), :Condition == condition) # must point in the same direction
@select!(df_fluxes, :MeasuredFlux = :ModeFlux, :Reaction = :RID)
df_names = CSV.File("data/13C_MFA/carbon_model/reaction_names.csv") |> DataFrame
@select!(df_names, :Reaction = :RID, :System, :Name)


df = DataFrame(Iteration = Int[], Reaction = String[], Flux = Float64[], Replicate = String[])
for dir in readdir(rootdir)
    _df =
        CSV.File(
            # joinpath(rootdir, dir, "mu_fluxes.tsv"),
            joinpath(rootdir, dir, "fluxes.tsv"),
            header = ["Iteration", "Reaction", "Flux"],
        ) |> DataFrame
    rep = split(dir, "-")[2]
    _df.Replicate .= rep
    append!(df, _df)
end

@rsubset!(df, :Replicate == "115",) #  :Iteration == 1010)

df = innerjoin(df, df_fluxes, df_names, on = :Reaction)
df = @orderby(df, :Iteration)
@rtransform!(df, :Measurement = "13C flux")

fig_grid = data(df) * mapping(layout = :Name) * (
    mapping(:MeasuredFlux, color = :Measurement => scale(:Color2)) * visual(HLines, linestyle = :dash) +
    mapping(:Iteration, :Flux, color = :Replicate) * visual(Lines) 
) |>
draw(
    scales(
        Color2 = (; palette = [:black,],),
    );
    figure = (size = (3000, 2000), title = "Flux over iterations"),
    facet = (linkyaxes = :none,),
)

@rtransform!(df, :RelError = abs(1 - :Flux/:MeasuredFlux), :Baseline = 0.0)

fig_grid = data(df) * mapping(:Iteration, layout = :Name) * (
    mapping(:RelError, color = :Replicate) * visual(Lines)) |>
draw(
    figure = (size = (3000, 2000), title = "Flux over iterations"),
    axis = (
        xgridvisible = true,
        ygridvisible = true,
    )
)
