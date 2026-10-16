
"""
Simplifies transporters to become gaps instead of assigning grrs to them. These
will not get nicely resolved in any event, and add too much bulk to the model.

Remove blocked reactions.

Remove superfluous transporters.

Prunes isozymes.
"""
function simplify_base_model(; condition, config, optimizer, settings)

    model = VibrioNatriegens.build_model()

    # disable the default carbon source
    model.reactions[config.default_carbon_source].lower_bound = 0

    # remove transporters; if kept set GRR to nothing
    for (rid, rxn) in model.reactions
        if is_transporter_name(rid)
            if rid in config.transporters_to_remove
                delete!(model.reactions, rid)
            end
            # no transporters get GRRs
            rxn.gene_association = nothing
        end
    end

    # Some transporters match the experimental observations for the carbon
    # source condition. Keep these but delete all the other ones.
    for rid in keys(model.reactions)
        if is_transporter_name(rid)
            if !(rid in config.transporters_to_keep[condition])
                delete!(model.reactions, rid)
            end
        end
    end

    # Remove known nonexistent reactions (specific to condition and general in
    # the used growth setup
    for rid in get(config.quirks_remove_reactions_in_condition, condition, [])
        delete!(model.reactions, rid)
    end
    for rid in config.quirks_remove_reactions
        delete!(model.reactions, rid)
    end

    # Enable the goal carbon source for a moment (gratuitously) and identify
    # blocked reactions
    carbon_source_rid = config.carbon_sources[condition]
    model.reactions[carbon_source_rid].lower_bound = config.test_carbon_source_lb
    vsols = flux_variability_analysis(model; optimizer, settings)
    blocked_rxns = [string(k) for (k, (lb, ub)) in vsols if lb ≈ 0 && ub ≈ 0]
    model.reactions[carbon_source_rid].lower_bound = 0

    for rid in blocked_rxns
        delete!(model.reactions, rid)
    end

    # Get the measured amount of proteome and make means out of it
    qprot = DataFrame(CSV.File(config.quantitative_proteomics_csv))
    @rsubset!(qprot, :Condition == condition)
    qprot = @by qprot :Protein begin
        :MF = mean(:MassFraction)
    end
    protein_mean_fraction = Dict(r.Protein => r.MF for r in eachrow(qprot))

    # remove reactions where most of the protein (subunits) are not measured
    for (rid, rxn) in model.reactions
        rid in config.reaction_enzymes_always_present && continue
        isnothing(rxn.gene_association) && continue
        grrs = rxn.gene_association
        gid_presence = [
            [
                haskey(protein_mean_fraction, g) ? 1 : 0 for
                g in keys(grr.gene_product_stoichiometry)
            ] for grr in values(grrs)
        ]

        gid_mean_presence = [sum(t)/length(t) for t in gid_presence]
        if count(gid_mean_presence .>= config.reaction_enzyme_presence_threshold) > 0
            continue
        end

        # at this point we know that presence is insufficient, remove the
        # reaction
        delete!(model.reactions, rid)
    end

    # Now prune isozymes and only keep the bigger ones.
    for (rid, rxn) in model.reactions
        isnothing(rxn.gene_association) && continue
        grrs = rxn.gene_association
        grr_ids = String[]
        grr_masses = Float64[]

        for (id, grr) in grrs
            push!(
                grr_masses,
                sum(
                    get(protein_mean_fraction, g, 0) for
                    g in keys(grr.gene_product_stoichiometry)
                ),
            )
            push!(grr_ids, id)
        end

        grr_masses ./= (sum(grr_masses) + 1e-8) # to prevent NaNs
        keep_idxs = findall(grr_masses .>= 0.05)
        if isempty(keep_idxs)
            keep_ids = [grr_ids[argmax(grr_masses)]]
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
    carbon_source_rid = config.carbon_sources[condition]
    model.reactions[carbon_source_rid].lower_bound = config.test_carbon_source_lb
    sol = flux_balance_analysis(model; optimizer, settings)
    isnothing(sol) &&
        error(Exception("Producing a simplified model for $condition has failed."))
    @info "$condition solves with objective: $(sol.objective)"
    model.reactions[carbon_source_rid].lower_bound = 0.0

    mkpath("$(config.model_path)/$(condition)")
    serialize("$(config.model_path)/$(condition)/simplified.js", model)
end
