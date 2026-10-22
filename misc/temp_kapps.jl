using DataFrames, DataFramesMeta, CSV, Statistics
using AlgebraOfGraphics, CairoMakie
using Serialization

order_conditions = ["Acetate", "Glutamate", "Ribose", "Alanine", "Succinate", "Glucose"]
rootdir  ="/nfs/qtbscratch/stelmo/cutoffe6/"

# get best descents
best = deserialize("best.js")

# actual analysis
dfs = []
for replicate in readdir(rootdir)
    for condition_variant in readdir(rootdir*"$replicate")
        condition, variant = String.(split(condition_variant, "-"))
        df = CSV.File(rootdir*"$replicate/$condition_variant/kapps.tsv", header = ["Iteration", "RID", "Gradient", "Kapp"]) |> DataFrame
        df.Replicate .= replicate
        df.Condition .= condition
        df.Variant .= variant
        push!(dfs, df)
    end
end

df = vcat(dfs...)

best # 10 best fits
df = innerjoin(df, best, on = [:Condition, :Variant, :Replicate, :Iteration])
@select!(df, Not(:Iteration, :Replicate, :Gradient))

stds = @by df [:Condition, :RID] begin
    :Mean = exp(mean(log.(:Kapp)))
    :Std = exp(std(log.(:Kapp)))
    :Kapps = (:Kapp,)
end
@rsubset!(stds, !isnan(:Std))

(
    data((; X = [1,10,100], Y=[1,10,100])) * mapping(:X, :Y) * visual(Lines,) + 
    data((; X = [10,100,1000], Y=[1,10,100])) * mapping(:X, :Y) * visual(Lines,) + 
    data(stds) * mapping(:Mean, :Std, layout = :Condition) * visual(Scatter, markersize = 4, color = :red)
) |> draw(
    figure = (
        size = (1000,1000),
        fontsize = 26,
    ),
    axis = (
        xscale = log10,
        yscale = log10,
        xlabel = "Geometric mean of Kapp estimates across variants [1/s]",
        ylabel = "St. Dev. of Kapp estimates across variants [1/s]"
    )
)

#across variants, get the geometric kapp
@rsubset!(stds, :Mean/:Std > 5)
@select!(stds, :Condition, :RID)

kapp = @by df [:Condition, :RID] begin
    # :Kapp = mean(:Kapp)
    :Kapp = exp(mean(log.(:Kapp)))
end


kapp = innerjoin(kapp, stds, on = [:Condition, :RID])


data(kapp) * mapping(:Condition => sorter(order_conditions), :Kapp => log10) * visual(RainClouds, violin_limits = (-1, 4), legend = (; markersize = 12)) |> draw(
    axis = (
        limits = ((nothing, nothing), (-1, 6)),
        ytickformat = xs -> [rich("10", superscript(string(x))) for x in xs],
    ),
    figure = (
        size = (800, 600),
        fontsize = 20,
    ),
)


kmax = @by kapp :RID begin
    :kmax = maximum(:Kapp)
end
10^mean(log10.(kmax.kmax))
median(kmax.kmax)


k = @by kapp :Condition begin
    :M = median(:Kapp)
    :Q1 = quantile(:Kapp, 0.25)
    :Q3 = quantile(:Kapp, 0.75)
end
@orderby(k, :M)

mus = CSV.File("data/growthrates.csv") |> DataFrame

k = innerjoin(k, mus, on = :Condition)

data(k) * mapping(:growth_mean, :M) * visual(Scatter) |> draw
@rtransform!(k, :M = :Condition == "Glucose" ? 180.0 : :M)

kmax = @by kapp :RID @astable begin
    idx = argmax(:Kapp)
    :Kmax = :Kapp[idx]
    :Condition = :Condition[idx]
end

kk = @by kmax :Condition begin
    :N = length(:RID)
end
@orderby(kk, :N)
