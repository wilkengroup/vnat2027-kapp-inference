
"""
A helper function to identify transporter reactions.
"""
function is_transporter_name(model, rid) 
    startswith(rid, "EX_") && return true 
    mids = model.reactions[rid].stoichiometry |> keys |> collect 
    any(occursin("_", string(x)) for x in mids) || return false

   unique(x -> last.(split.(x, "_")), mids) |> length != 1
end

"""
Find genes that visibly occur on membranes (their associated reactions look
like membrane reactions and they transport stuff between compartments)
"""
function get_membrane_genes(model)
    is_membrane_reaction(model, rid) = begin
        cs = unique([
            model.metabolites[m].compartment for
            m in keys(model.reactions[rid].stoichiometry)
        ])
        length(cs) != 1
    end

    rids = [rid for rid in keys(model.reactions) if is_membrane_reaction(model, rid)]
    gids = String[]
    for rid in rids
        isos = model.reactions[rid].gene_association
        isnothing(isos) && continue
        for iso in values(isos)
            for gid in keys(iso.gene_product_stoichiometry)
                push!(gids, gid)
            end
        end
    end
    unique(gids)
end


"""
This is like `enzyme_constrained_...` from COBREXA but knows that all reactions
ARE STRICTLY forward or reverse only, thus there's no need to create 2
constraint/variable groups for reactions and connect them.
"""
function unidirectional_enzyme_constrained_flux_balance_constraints(
    model::A.AbstractFBCModel;
    reaction_isozymes::Dict{String,Dict{String,X.IsozymeT{R}}},
    gene_product_molar_masses::Dict{String,Float64},
    capacity,
) where {R<:Real}
    function isozyme_forward_ids(rid)
        haskey(reaction_isozymes, String(rid)) || return nothing
        return [
            Symbol(k) for
            (k, i) in reaction_isozymes[String(rid)] if !isnothing(i.kcat_forward)
        ]
    end
    function isozyme_reverse_ids(rid)
        haskey(reaction_isozymes, String(rid)) || return nothing
        return [
            Symbol(k) for
            (k, i) in reaction_isozymes[String(rid)] if !isnothing(i.kcat_reverse)
        ]
    end
    kcat_forward(rid, iso_id) = reaction_isozymes[String(rid)][String(iso_id)].kcat_forward
    kcat_reverse(rid, iso_id) = reaction_isozymes[String(rid)][String(iso_id)].kcat_reverse
    isozyme_gene_product_stoichiometry(rid, iso_id) = Dict(
        Symbol(k) => v for (k, v) in
        reaction_isozymes[String(rid)][String(iso_id)].gene_product_stoichiometry
    )
    gene_ids = Symbol.(keys(gene_product_molar_masses))
    gene_product_molar_mass(gid) = get(gene_product_molar_masses, String(gid), 0.0)

    # TODO might be better to have a sanity check here to scream if a
    # bidirectional reaction comes in.
    isforward(c) = c.bound.lower >= 0

    # allocate all variables and build the system
    constraints = X.flux_balance_constraints(model)

    constraints *=
        :fluxes_forward^C.ConstraintTree(
            k => c for
            (k, c) in constraints.fluxes if !(k in [:BIOMASS, :ATPM]) && isforward(c)
        )
    constraints *=
        :fluxes_reverse^C.ConstraintTree(
            k => C.Constraint(-c.value, C.Between(0, 1000)) for
            (k, c) in constraints.fluxes if !(k in [:BIOMASS, :ATPM]) && !isforward(c)
        )

    constraints += enzyme_variables(;
        fluxes_forward = constraints.fluxes_forward,
        fluxes_reverse = constraints.fluxes_reverse,
        isozyme_forward_ids,
        isozyme_reverse_ids,
    )

    return constraints * enzyme_constraints(;
        fluxes_forward = constraints.fluxes_forward,
        fluxes_reverse = constraints.fluxes_reverse,
        isozyme_forward_amounts = constraints.isozyme_forward_amounts,
        isozyme_reverse_amounts = constraints.isozyme_reverse_amounts,
        kcat_forward,
        kcat_reverse,
        isozyme_gene_product_stoichiometry,
        gene_product_molar_mass,
        capacity_limits = expand_enzyme_capacity(capacity, gene_ids),
    )
end


"""
Remove genes and metabolites that are not used by any reactions in the model
"""
function remove_orphans!(model)
    mids_in_model = unique(
        vcat([collect(keys(rxn.stoichiometry)) for rxn in values(model.reactions)]...),
    )

    gids_in_model = unique(
        vcat(
            [
                vcat(
                    [
                        collect(keys(iso.gene_product_stoichiometry)) for
                        iso in values(rxn.gene_association)
                    ]...,
                ) for rxn in values(model.reactions) if !isnothing(rxn.gene_association)
            ]...,
        ),
    )

    for gid in setdiff(collect(keys(model.genes)), gids_in_model)
        delete!(model.genes, gid)
    end
    for mid in setdiff(collect(keys(model.metabolites)), mids_in_model)
        delete!(model.metabolites, mid)
    end
end

"""
Find all reactions that use a given gene
"""
function find_rxns_with_gene(model, gid)
    rxns = Set{String}()

    for (rid, rxn) in model.reactions
        grrs = rxn.gene_association
        isnothing(grrs) && continue
        for grr in values(grrs)
            for g in keys(grr.gene_product_stoichiometry)
                if gid == g
                    push!(rxns, rid)
                end
            end
        end
    end

    collect(rxns)
end
