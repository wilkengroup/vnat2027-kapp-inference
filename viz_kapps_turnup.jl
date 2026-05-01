using DataFrames, DataFramesMeta, CSV, CairoMakie, AlgebraOfGraphics, Statistics

rootdir = "results_descent/Fit-membrane-isozymes-thresh02/"

df = DataFrame(
    RID = String[],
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
    maxiter = maximum(_df.Iter)
    @subset!(_df, :Iter .== maxiter)
    @select!(_df, :RID, :Kapp, :Rep)
    append!(df, _df)
end

df
@subset!(df, :Rep .== "7")
df_names = CSV.File("data/13C_MFA/carbon_model/reaction_names.csv") |> DataFrame
@select!(df_names, :RID, :Name)

kcats = Dict(CSV.File("results/turnup/kcat_predictions.csv"))
kcat_df = DataFrame(RID = collect(keys(kcats)), Kcat = collect(values(kcats)))

df = innerjoin(df, kcat_df, df_names, on = :RID)

bnds = (0.1, 1e6)

(
    data(df) * mapping(:Kcat, :Kapp, color = :Rep) * visual(Scatter) + 
    data((;x = [bnds...], y = [bnds...])) * mapping(:x, :y) * visual(Lines)
) |> draw(
    axis = (
        yscale = log10,
        xscale = log10,
        limits = (bnds, bnds),
        aspect = 1,
    )
)

d = @by df :Rep begin
    :logkapp = log.(:Kapp)
end

@by d :Rep begin
    :logmean = exp(mean(:logkapp))
end

exp(mean(log.(values(kcats))))


rA = @rsubset(df, :Rep == "6")
@select!(rA, :RID, :KA = :Kapp)
rB = @rsubset(df, :Rep == "11")
@select!(rB, :RID, :KB = :Kapp)
rr = innerjoin(rA, rB, on = :RID)

(
    data(rr) * mapping(:KA, :KB) * visual(Scatter) + 
    data((;x = [bnds...], y = [bnds...])) * mapping(:x, :y) * visual(Lines)
) |> draw(
    axis = (
        yscale = log10,
        xscale = log10,
        limits = (bnds, bnds),
        aspect = 1,
    )
)
