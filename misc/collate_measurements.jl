using CSV, DataFrames, DataFramesMeta, Serialization

pref = "results_descent/Fit"
dirs = readdir(pref)

flux_all = DataFrame(Condition = String[], Replicate = String[], Reaction = String[], Flux = Float64[])
prot_all = DataFrame(Condition = String[], Replicate = String[], Protein = String[], MoleFraction = Float64[])

for dir in dirs

    condition, replicate = split(dir, "-") 
    dout = joinpath(pref, dir)

    fluxref = "results/parameter_estimation/omics/$condition/fluxes_$replicate.js"
    fluxes = deserialize(fluxref)

    protref = "results/parameter_estimation/omics/$condition/proteome_molefracs_$replicate.js"
    prots = deserialize(protref)

    dp = DataFrame(Protein = string.(keys(prots)), MoleFraction = collect(values(prots)))
    df = DataFrame(Reaction = string.(keys(fluxes)), Flux = collect(values(fluxes)))

    CSV.write(joinpath(dout, "protein_measurements.csv"), dp)
    CSV.write(joinpath(dout, "flux_measurements.csv"), df)

    dp.Replicate .= replicate
    dp.Condition .= condition
    df.Replicate .= replicate
    df.Condition .= condition 
    append!(prot_all, dp)
    append!(flux_all, df)
end

prot_all
flux_all
CSV.write(joinpath(pref, "protein_measurements.csv"), prot_all)
CSV.write(joinpath(pref, "flux_measurements.csv"), flux_all)
