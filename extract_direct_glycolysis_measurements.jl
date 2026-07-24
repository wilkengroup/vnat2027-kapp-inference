using Serialization, DataFrames, DataFramesMeta, CSV

dir = "results/parameter_estimation/omics/"

df = DataFrame(Condition = String[], Reaction = String[], Replicate = String[], MeasurementType = String[], MeasurementValue = Float64[])

fluxes = Dict(
    Symbol("11816") => "PGI",
    Symbol("16109") => "PFK",
    Symbol("14729") => "FBA",
    Symbol("18585") => "TPI",
    Symbol("14801") => "PGK",
    Symbol("15901") => "PGM",
    Symbol("10164") => "ENO",
    Symbol("11364") => "PPS",
    Symbol("16845")  => "CS" ,
    Symbol("25588") => "ICD",
    Symbol("13245") => "ICL",
    Symbol("18181") => "MALS",
    Symbol("12556")  => "PGL",
    Symbol("13677") => "RPE",
    Symbol("14657") => "RPI",
)

prots = Dict(
     Symbol("PN96_RS15130") => "PGI",
     Symbol("PN96_RS14510") => "PFK",
     Symbol("PN96_RS00925") => "FBA",
     Symbol("PN96_RS12250") => "TPI",
     Symbol("PN96_RS00920") => "PGK",
     Symbol("PN96_RS14635") => "PGM",
     Symbol("PN96_RS01105") => "ENO",
     Symbol("PN96_RS17695") => "PPS",
     Symbol("PN96_RS09420") => "CS" ,
     Symbol("PN96_RS08465") => "ICD",
     Symbol("PN96_RS10725") => "ICL",
     Symbol("PN96_RS10730") => "MALS",
     Symbol("PN96_RS05365") => "PGL",
     Symbol("PN96_RS15085") => "RPE",
     Symbol("PN96_RS00955") => "RPI",
)

omic_lu = Dict(
    "Flux" => fluxes,
    "Enzyme" => prots,
)

for cond in readdir(dir)
    for f in readdir(joinpath(dir, cond))
        if startswith(f, "flux")
            mtype = "Flux"
        elseif startswith(f, "proteome_molefracs")
            mtype = "Enzyme"
        else
            continue
        end

        rep = first(split(last(split(f, "_")), "."))
        fp = joinpath(dir, cond, f)
        omic = deserialize(fp)
        
        for (k, v) in omic_lu[mtype]
            val = get(omic, k, nothing)
            isnothing(val) && continue
            push!(
                df, 
                (
                    cond,
                    v,
                    rep,
                    mtype,
                    val
                ),
            )
        end
    end
end

df

CSV.write("direct_measurements.csv", df)
