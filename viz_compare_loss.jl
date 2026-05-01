using CSV, AlgebraOfGraphics, CairoMakie, DataFrames, DataFramesMeta

function get_data_from_root(rootdir)

    df = DataFrame(Iter = Int[], Var = String[], Val = Float64[], Rep = String[])
    for dir in readdir(rootdir)
        _df =
            CSV.File(joinpath(rootdir, dir, "losses.csv"), header = ["Iter", "Var", "Val"]) |>
            DataFrame
        rep = split(dir, "-")[2]
        _df.Rep .= rep
        append!(df, _df)
    end
    @rtransform!(df, :Var = :Var == "loss_measurement" ? "loss_total" : :Var)
    df
end


fitmem = get_data_from_root("results_descent/Fit-membrane-thresh02")
fitmem.Condition .= "Fit"

growthmem = get_data_from_root("results_descent/Growth-membrane-thresh02")
growthmem.Condition .= "Growth"

df = vcat(fitmem, growthmem)
@rsubset!(df, :Iter % 10000 == 0 || :Iter in [1, 10, 100, 1000, 5000, 10000])

@rtransform!(df, :Rep = "R: " * :Rep * " - " * :Condition)

log_ids = [
    "loss_measured_proteome",
    "loss_zero_proteome",
    "loss_total",
    "loss_growth",
    "loss_flux",
]

# ident_ids = ["max_growth_rate", "loss_growth_and_regularization",]
ident_ids = ["max_growth_rate"]

dident = @rsubset(df, :Var in ident_ids)

dlog = @rsubset(df, :Var in log_ids)

fig =
    (
        (
            data(dident) * mapping(:Iter => "Iteration", :Val => "Value") +
            data(dlog) * mapping(:Iter => "Iteration", :Val => "Value" => scale(:logy))
        ) *
        mapping(color = :Rep, ) *
        visual(Lines) +
        (
            data((; Y = [1.7], Var = ident_ids, Target = ["Measured growth rate"])) *
            mapping(:Y, color = :Target => scale(:Ref)) *
            visual(HLines) +
            data((;
                Y = fill(0.1, length(log_ids)),
                Var = log_ids,
                Target = fill("Loss goal", length(log_ids)),
            )) *
            mapping(:Y => scale(:logy), color = :Target => scale(:Ref)) *
            visual(HLines)
        ) * visual(linestyle = :dash, linewidth = 5)
    ) * mapping(layout = :Var) |> draw(
        scales(
            logy = (; scale = log10,),
            Ref = (; palette = [:red, :seagreen1], label = "Target"),
            Color = (; label = "Replicate",),
        ),
        figure = (
            size = (1200, 600),
            title = "Glucose prediction vs. measurement discrepancy",
            subtitle = "Replicates are for different kapp initializations (randomized from an ML predicted value). Some initializations led to infeasible simulations, hence the missing replicates.",
        ),
        facet = (linkyaxes = :none,),
        axis = (
            xlabelfont = :bold,
            xlabelsize = 18,
            ylabelfont = :bold,
            ylabelsize = 18,
            xscale = log10,
        ),
    )
save("imgs/compare_loss.pdf", fig)
