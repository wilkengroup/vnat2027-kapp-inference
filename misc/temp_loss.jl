using DataFrames, DataFramesMeta, CSV
using AlgebraOfGraphics, CairoMakie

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
@rsubset!(df, :Loss in ["loss_flux", "loss_measured_proteome", "loss_total"])
@rtransform!(df, :RepVar =  "V" * string(:Variant) * "-R"*string(:Replicate))

final_val = @by df [:Condition, :RepVar, :Loss] @astable begin
    idxs = sortperm(:Iteration)
    :FinalValue = :Value[idxs[end]]
    :InitialValue = :Value[idxs[1]]
end
@rtransform!(final_val, :Improvement = log10(:InitialValue / :FinalValue))
@rsubset!(final_val, :Improvement >= 1.8 && :Loss == "loss_total")
@select!(final_val, :Condition, :RepVar)

df = innerjoin(df, final_val, on = [:Condition, :RepVar])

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
