using CSV, AlgebraOfGraphics, CairoMakie, DataFrames, DataFramesMeta, JSON
include("plot_theme.jl")

condition = "Alanine"
rep_target = "87"
rootdir = "results_descent/Fit"

df_fluxes = DataFrame(CSV.File("results/intracellular_fluxes/prepared_mfa_fluxes.tab"))
@rsubset!(df_fluxes, sign(:LB) == sign(:UB), :Condition == condition) # must point in the same direction
@select!(df_fluxes, :MeasuredFlux = :ModeFlux, :Reaction = :RID)
df_names = CSV.File("data/13C_MFA/carbon_model/reaction_names.csv") |> DataFrame
@select!(df_names, :Reaction = :RID, :System, :Name)

df = DataFrame(Iteration = Int[], Reaction = String[], Flux = Float64[])
for dir in readdir(rootdir)
    dir == condition*"-"*rep_target || continue
    _df = CSV.File(
            joinpath(rootdir, dir, "fluxes.tsv"),
            header = ["Iteration", "Reaction", "Flux"],
        ) |> DataFrame
    append!(df, _df)
end
df
@rsubset!(df, :Iteration == 1100)

innerjoin(df, df_fluxes, df_names, on = :Reaction)


open(condition*"-"*rep_target*".json", "w") do io
    JSON.print(io, Dict(df.Reaction .=> df.Flux))
end
