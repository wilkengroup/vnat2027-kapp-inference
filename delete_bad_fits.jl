using CSV, DataFrames, DataFramesMeta

rootdir = "results_descent/Fit/"

df = DataFrame(Condition = String[], Iter = Int[], Var = String[], Val = Float64[], Rep = String[], Dir = String[])
for dir in readdir(rootdir)
    condition, rep = split(dir, "-")
    fp = joinpath(rootdir, dir, "losses.tsv")
    isfile(fp) || continue
    _df = CSV.File(fp, header = ["Iter", "Var", "Val"]) |> DataFrame
    _df.Rep .= rep
    _df.Condition .= condition
    _df.Dir .= dir
    append!(df, _df)
end

@rsubset!(df, :Var == "loss_total")

d = @by df [:Condition, :Rep, :Dir] @astable begin
    :nmax = maximum(:Iter)
    idx = argmin(:Val)
    :loss = :Val[idx]
    :nmin = :Iter[idx] 
end

# do each carbon source by itself

dd = @rsubset(d, :Condition == "Alanine")
@orderby(dd, :loss)

dirs = @orderby(dd, :loss).Dir[5:end] # delete all but the top 5

# cutoff = 0.04
# dirs = @rsubset(dd, :loss >= cutoff).Dir # these get deleted

for dir in readdir(rootdir)
    dir in dirs || continue
    # println(joinpath(rootdir, dir))
    rm(joinpath(rootdir, dir), recursive=true)
end
