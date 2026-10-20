using DataFrames, DataFramesMeta, CSV, Statistics
using AlgebraOfGraphics, CairoMakie

# get best descents
dfs = []
for replicate in readdir("results_descent")
    for condition_variant in readdir("results_descent/$replicate")
        condition, variant = String.(split(condition_variant, "-"))
        df = CSV.File("results_descent/$replicate/$condition_variant/losses.tsv", header = ["Iteration", "Loss", "Value"]) |> DataFrame
        df.Replicate .= replicate
        df.Condition .= condition
        df.Variant .= variant
        push!(dfs, df)
    end
end

df = vcat(dfs...)
@rsubset!(df, :Loss in ["loss_total"])

final_val = @by df [:Condition, :Replicate, :Variant, :Loss] @astable begin
    idxs = sortperm(:Iteration)
    :FinalValue = :Value[idxs[end]]
    :InitialValue = :Value[idxs[1]]
end
@rtransform!(final_val, :Improvement = log10(:InitialValue / :FinalValue))
@rsubset!(final_val, :Improvement >= 1.8)
@select!(final_val, :Condition, :Replicate, :Variant,)
final_val = @by final_val [:Condition, :Replicate, :Variant] begin
    :X = 1    
end
@select!(final_val, Not(:X))

# actual analysis
dfs = []
for replicate in readdir("results_descent")
    for condition_variant in readdir("results_descent/$replicate")
        condition, variant = String.(split(condition_variant, "-"))
        df = CSV.File("results_descent/$replicate/$condition_variant/kapps.tsv", header = ["Iteration", "RID", "Gradient", "Kapp"]) |> DataFrame
        df.Replicate .= replicate
        df.Condition .= condition
        df.Variant .= variant
        push!(dfs, df)
    end
end

df = vcat(dfs...)

kapps = @by df [:Condition, :Variant, :Replicate, :RID] begin
    :Kapp = :Kapp[sortperm(:Iteration)[end]]
end

kapps = innerjoin(kapps, final_val, on = [:Condition, :Variant,:Replicate])

kapps = @by kapps [:Condition, :Variant, :RID] begin
    :Kapp_min = minimum(:Kapp)
    :Kapp_max = maximum(:Kapp)
    :Ratio = log10(minimum(:Kapp) / maximum(:Kapp))
end

data(@rsubset(kapps, :Condition == "Acetate")) * mapping(:Ratio, layout = :Variant) * visual(Hist) |> draw(
    figure = (
        size = (1000,1000),
    )
)

#across variants
@rsubset!(kapps, abs(:Ratio) <= 0.1)

d = @by kapps [:Condition, :RID] begin
    :Rm = mean(abs.(:Ratio))
    :Kapp = mean(:Kapp_min)
end

d = @by d [:Condition, :RID] begin
    :Kapp = mean(:Kapp)
end

order_conditions = ["Acetate", "Glutamate", "Ribose", "Alanine", "Succinate", "Glucose"]
data(d) * mapping(:Condition => sorter(order_conditions), :Kapp => log10) * visual(RainClouds) |> draw(
    axis = (
        # yscale = log10,
        limits = ((nothing, nothing), (-1, 6)),
    ),
    figure = (
        size = (800, 600),
    ),
)

kmax = @by d :RID begin
    :kmax = maximum(:Kapp)
end
10^mean(log10.(kmax.kmax))
median(kmax.kmax)


@by d :Condition begin
    :M = median(:Kapp)
end
