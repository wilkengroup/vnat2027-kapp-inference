using CSV, AlgebraOfGraphics, CairoMakie, DataFrames, DataFramesMeta
include("plot_theme.jl")

condition = "Glucose"
# growth_loss = 0.94 # alanine
# growth_loss = 1.05 # succinate
growth_loss = 1.74 # glucose
# growth_loss = 0.69 # acetate
# growth_loss = 0.89 # ribose
# growth_loss = 0.76 # glycerol
# growth_loss = 0.67 # glutamate

rootdir = "results_descent/Fit-$condition-1/"

df = DataFrame(Iter = Int[], Var = String[], Val = Float64[], Rep = String[])
for dir in readdir(rootdir)
    _df =
        CSV.File(joinpath(rootdir, dir, "losses.tsv"), header = ["Iter", "Var", "Val"]) |>
        DataFrame
    rep = split(dir, "-")[2]
    _df.Rep .= rep
    append!(df, _df)
end

# @rsubset!(df, :Rep in ["3", "17"])

@rsubset!(df, :Iter % 10000 == 0 || :Iter in [1, 10, 100, 1000, 5000, 10000])
@rtransform!(df, :Var = :Var == "loss_measurement" ? "loss_total" : :Var)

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
        visual(; legend = (; markersize = 18, linewidth = 6)) * (
        (
            data(dident) * mapping(:Iter => "Iteration", :Val => "Value") +
            data(dlog) * mapping(:Iter => "Iteration", :Val => "Value" => scale(:logy))
        ) *
        mapping(color = :Rep) *
        visual(Lines) +
        (
            data((; Y = [growth_loss,], Var = ident_ids, Target = ["Measured growth rate"])) *
            mapping(:Y, linestyle = :Target => scale(:Ref)) *
            # mapping(:Y, color = :Target => scale(:Ref)) *
            visual(HLines) +
            data((;
                Y = fill(0.1, length(log_ids)),
                Var = log_ids,
                Target = fill("Loss goal", length(log_ids)),
            )) *
            mapping(:Y => scale(:logy), linestyle = :Target => scale(:Ref)) *
            visual(HLines)
        ) * visual(linewidth = 5)
    ) * mapping(layout = :Var) |> draw(
        scales(
            logy = (; scale = log10,),
            Ref = (; label = "Target", palette = [:dash, :dot],),
            Color = (; label = "Replicate",),
        ),
        figure = (
            size = (1400, 800),
        ),
        facet = (linkyaxes = :none,),
        axis = (
            xlabelfont = :bold,
            xlabelsize = 18,
            ylabelfont = :bold,
            ylabelsize = 18,
            # xscale = log10,
        ),
    )
