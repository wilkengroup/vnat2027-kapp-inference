
#=
Simplify transporters to be gaps instead of assigning grrs to them.
These will not get nicely resolved in any event, and add too much bulk to the model.

remove blocked reactions
remove superfluous transporters
prune isozymes
=#

function simplify_base_model(condition, _, _, _, )
    
    model = VibrioNatriegens.build_model()

    # remove default carbon source
    model.reactions["EX_15903"].lower_bound = 0

    # completely remove these transporters
    transporters_to_remove = [
        String(r.RID) for r in
        CSV.File("results/parameter_estimation/transporter_simplification/transporters.tsv")
    ] 

    # helper function to identify transporters
    istransporter(rid) =
        startswith(rid, "SYM_") ||
        startswith(rid, "ANTI_") ||
        startswith(rid, "PERM_") ||
        startswith(rid, "DF_") ||
        startswith(rid, "EX_") ||
        startswith(rid, "ABC_") ||
        startswith(rid, "PTS_")

    # remove transporters and if kept, set GRR to nothing
    for (rid, rxn) in model.reactions
        if istransporter(rid)
            if rid in transporters_to_remove
                delete!(model.reactions, rid)
            end
            # no transporters get GRRs
            rxn.gene_association = nothing
        end
    end

    # these transporters match the experimental observations for the carbon source condition
    transporters_to_keep = [
        String(r.RID) for r in
        CSV.File("results/parameter_estimation/transporter_simplification/$condition.tsv")
    ]

    # keep the above transporters but delete all the other ones
    for rid in keys(model.reactions)
        if istransporter(rid)
            rid in transporters_to_keep || delete!(model.reactions, rid)
        end
    end
    
    # house keeping on condition specific reactions
    if condition == "Glucose"
    end
    if condition == "Ribose"
    end
    if condition == "Alanine"
    end
    if condition == "Succinate"
    end
    if condition == "Glutamate"
    end
    if condition == "Acetate"
        # uptake of acetate does not happen through this pathway
        delete!(model.reactions, "11352") # ACKr
        delete!(model.reactions, "19521") # PTAr
    end

    # delete reactions that should not be active
    delete!(model.reactions, "11844") # PFL - anaerobic
    delete!(model.reactions, "51616") # ATP:formate 2'-oxidoreductase" - anaerobic
    delete!(model.reactions, "51620") # CTP:formate 2'-oxidoreductase" - anaerobic
    delete!(model.reactions, "51624") # GTP:formate 2'-oxidoreductase" - anaerobic
    delete!(model.reactions, "51628") # UTP:formate 2'-oxidoreductase" - anaerobic
    delete!(model.reactions, "16601") # L-aspartate ammonia-lyase (fumarate-forming) - weak proteomic evidence
    delete!(model.reactions, "46012") # MQO (quinol) - bad proteomic evidence for this reaction
    delete!(model.reactions, "18229") # GLYCLTDx
    delete!(model.reactions, "18169") # HOG
    delete!(model.reactions, "14369") # PGLYCP

    # identify blocked reactions
    carbonsources = Dict(
        "Ribose" => "EX_47013",
        "Glucose" => "EX_15903",
        "Glutamate" => "EX_29985",
        "Acetate" => "EX_30089",
        "Succinate" => "EX_30031",
        "Alanine" => "EX_57972",
        "Glycerol" => "EX_17754",
    )
    rid = carbonsources[condition]
    model.reactions[rid].lower_bound = -20.0
    vsols = flux_variability_analysis(model, optimizer = Gurobi.Optimizer)
    blocked_rxns = [string(k) for (k, (lb, ub)) in vsols if lb ≈ 0 && ub ≈ 0]
    model.reactions[rid].lower_bound = 0

    for rid in blocked_rxns
        delete!(model.reactions, rid)
    end

    qprot = DataFrame(CSV.File("results/proteomics/quantitative_proteome.csv"))
    @rsubset!(qprot, :Condition == condition)

    qprot = @by qprot :Protein begin
        :MF = mean(:MassFraction)
    end

    qd = Dict(r.Protein => r.MF for r in eachrow(qprot))

    # remove reactions where most of the enzymes are not measured
    presence_factor = 0.25
    ignore_list = ["28094", "25213", "28386", "15009", "23864",] # these are needed in the biomass reaction
    for (rid, rxn) in model.reactions

        isnothing(rxn.gene_association) && continue
        grrs = rxn.gene_association
        gid_presence = []
        
        for grr in values(grrs)
            push!(gid_presence, [haskey(qd, g) ? 1 : 0 for g in keys(grr.gene_product_stoichiometry)])
        end

        ttt = [sum(t)/length(t) for t in gid_presence]
        gid_test = count(ttt .>= presence_factor)
        if gid_test == 0
            rid in ignore_list && continue
            delete!(model.reactions, rid)
        end
    end

    # also prune away isozymes, only keep bigger ones
    for (rid, rxn) in model.reactions
        isnothing(rxn.gene_association) && continue
        grrs = rxn.gene_association
        grr_ids = String[]
        grr_masses = Float64[]
        
        for (id, grr) in grrs
            push!(grr_masses, sum(get(qd, g, 0) for g in keys(grr.gene_product_stoichiometry)))
            push!(grr_ids, id)
        end

        grr_masses ./= (sum(grr_masses) + 1e-8) # to prevent NaNs
        keep_idxs = findall(grr_masses .>= 0.05)
        if isempty(keep_idxs)
            keep_ids = [grr_ids[argmax(grr_masses)],]
        else
            keep_ids = grr_ids[keep_idxs] 
        end

        for id in setdiff(grr_ids, keep_ids)
            delete!(model.reactions[rid].gene_association, id)
        end
    end

    # metabolites and genes
    remove_orphans!(model)

    # check if model can grow in each condition
    rid = carbonsources[condition]
    model.reactions[rid].lower_bound = -20.0
    sol = flux_balance_analysis(model, optimizer = Gurobi.Optimizer)
    isnothing(sol) && return false 
    @info "$condition: $(sol.objective)"
    model.reactions[rid].lower_bound = 0.0
    
    model

    isdir("results/parameter_estimation/models/") || mkdir("results/parameter_estimation/models/")
    isdir("results/parameter_estimation/models/$condition") || mkdir("results/parameter_estimation/models/$condition")

    serialize("results/parameter_estimation/models/$(condition)/simplified.js", model)
    return true
end 
