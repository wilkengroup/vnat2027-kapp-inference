

function get_membrane_genes(model)
    is_membrane_reaction(model, rid) = begin
        cs = unique([
            model.metabolites[m].compartment for m in keys(model.reactions[rid].stoichiometry)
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


function unidirectional_enzyme_constrained_flux_balance_constraints(
    model::A.AbstractFBCModel;
    reaction_isozymes::Dict{String,Dict{String,X.IsozymeT{R}}},
    gene_product_molar_masses::Dict{String,Float64},
    capacity,
) where {R<:Real}
    # prepare some accessor functions for the later stuff
    # TODO: might be nicer to somehow parametrize the fwd/rev directions out.
    # Also there is a lot of conversion between symbols and strings, might be
    # nicer to have that sorted out in some better way.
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

    isforward(c) = c.bound.lower >= 0

    # allocate all variables and build the system
    constraints = X.flux_balance_constraints(model)

    constraints *=
        :fluxes_forward^C.ConstraintTree(
            k => c for (k, c) in constraints.fluxes if k ∉ [:BIOMASS, :ATPM] && isforward(c)
        )
    constraints *=
        :fluxes_reverse^C.ConstraintTree(
            k => C.Constraint(-c.value, C.Between(0, 1000)) for
            (k, c) in constraints.fluxes if k ∉ [:BIOMASS, :ATPM] && !isforward(c)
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


function remove_orphans!(model)

    # remove genes and metabolites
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

function find_rxns_with_gene(model, gid)
    rxns = String[]
    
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

    unique!(rxns)
    rxns
end
