using VibrioNatriegens, Serialization, CSV, HiGHS, COBREXA

model = deserialize("results/simulations/tmp/simplified_model.js")

istransporter(rid) =
    startswith(rid, "SYM_") ||
    startswith(rid, "ANTI_") ||
    startswith(rid, "PERM_") ||
    startswith(rid, "DF_") ||
    startswith(rid, "EX_") ||
    startswith(rid, "ABC_") ||
    startswith(rid, "PTS_")

open("transporters_tmp.tsv", "w") do io
    for (rid, rxn) in model.reactions
        if istransporter(rid)
            write(io, join([rid, rxn.name], "\t"), "\n")
        end
    end
end
