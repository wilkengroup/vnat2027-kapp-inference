using DataFrames, DataFramesMeta, CSV
using AlgebraOfGraphics, CairoMakie
using Serialization
rootdir  ="/nfs/qtbscratch/stelmo/cutoffe6/"

dfs = []
for replicate in readdir(rootdir)
    for condition_variant in readdir(rootdir*"$replicate")
        condition, variant = String.(split(condition_variant, "-"))
        df = CSV.File(rootdir*"/$replicate/$condition_variant/losses.tsv", header = ["Iteration", "Loss", "Value"]) |> DataFrame
        df.Replicate .= replicate
        df.Condition .= condition
        df.Variant .= variant
        push!(dfs, df)
    end
end

df = vcat(dfs...)
@rsubset!(df, :Loss in ["loss_flux", "loss_measured_proteome", "loss_total"])
@rtransform!(df, :RepVar =  "V" * string(:Variant) * "-R"*string(:Replicate))

data(df) * mapping(:Iteration, :Value, col = :Loss, row = :Condition, group = :RepVar, color = :Condition) * visual(Lines) |> draw(
    axis = (
        xlabel = "Iteration",
        ylabel = "Loss",
        yscale = log10,
        xscale = log10,
    ),
    figure = (
        size = (1200, 800),
    )
)

# now focus on best performers
loss = @rsubset(df, :Loss == "loss_total")

# find best iteration
df2 = @by df [:Condition, :Variant, :Replicate] @astable begin
    idx_end = argmin(:Value)
    idx_start = argmin(:Iteration)
    :Iteration = :Iteration[idx_end]
    :LossEnd = :Value[idx_end] 
    :LossStart = :Value[idx_start]
end
@rtransform!(df2, :Improvement = :LossEnd / :LossStart)


# find best replicate
df3 = @by df2 [:Condition, :Variant] @astable begin
    idx = argmin(:Improvement)
    :Replicate = :Replicate[idx]
    :Improvement = :Improvement[idx]
    :Iteration = :Iteration[idx]
end

# select the 10 best variants
df4 = @by df3 :Condition @astable begin
    idxs = sortperm(:Improvement)
    :Variant = :Variant[idxs[1:10]]
    :Replicate = :Replicate[idxs[1:10]]
    :Iteration = :Iteration[idxs[1:10]]
end

serialize("best.js", df4)

df5 = innerjoin(df, @select(df4, Not(:Iteration)), on = [:Condition, :Variant, :Replicate])

data(df5) * mapping(:Iteration, :Value, col = :Loss, row = :Condition, group = :RepVar, color = :Condition) * visual(Lines) |> draw(
    axis = (
        xlabel = "Iteration",
        ylabel = "Loss",
        yscale = log10,
        xscale = log10,
    ),
    figure = (
        size = (1200, 800),
    )
)

