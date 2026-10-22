
"""
Runs `prepare_diff_model` for all variants.
"""
function prepare_diff_models(; condition, config, kwargs...)
    save_dir = joinpath(config.diff_model_path, condition)
    mkpath(save_dir)

    for variant in string.(1:config.n_variants)
        prepare_diff_model(variant; condition, config, save_dir, kwargs...)
    end
end


"""
Take a minimal model with omics information and prepare all material for
differentiating it.
"""
function prepare_diff_model(
    variant;
    condition,
    prot_mass_fraction,
    membrane_fraction,
    config,
    optimizer,
    settings,
    save_dir,
)

    # load the model variant and the associated proteome measurement
    model = deserialize(joinpath(config.model_path, condition, "model_$variant.js"))

    massfd = deserialize(
        joinpath(config.omics_path, condition, "proteome_massfracs_$variant.js"),
    )
    molfd = deserialize(
        joinpath(config.omics_path, condition, "proteome_molefracs_$variant.js"),
    )


    # compute the total capacity in ug/gDW
    # NB: this will overestimate total if small proteins are ignored
    total_proteome_in_model = sum(get(massfd, Symbol(gid), 0) for gid in keys(model.genes))
    total_capacity = prot_mass_fraction * total_proteome_in_model * 1e6

    # load condition-specific data
    cond_fluxes_dict = deserialize(joinpath(config.omics_path, condition, "fluxes_$variant.js"))
    mu = cond_fluxes_dict[:BIOMASS]
    delete!(cond_fluxes_dict, :BIOMASS)

    # get the number of available flux observations in the data
    n_flux_observations = count(haskey.(Ref(model.reactions), string.(keys(cond_fluxes_dict))))

    # load the initial parameter values
    reaction_isozymes = deserialize(joinpath(config.model_path, condition, "reaction_isozymes_$variant.js"))

    # find the gene IDs of membrane proteins for the membrane bound
    membrane_gids = get_membrane_genes(model)

    # collect all observed protein abundances related to the model
    measured_prots = filter(keys(molfd)) do gid
        haskey(model.genes, string(gid))
    end

    # find proteins that are not measured but involved in a complex that
    # is recorded
    unmeasured_prots = setdiff(Symbol.(collect(keys(model.genes))), measured_prots)

    # collect the list of proteins in isozymes that are active
    get_stoich(iso) = Symbol.(collect(keys(iso.gene_product_stoichiometry)))
    protein_in_active_isozymes = unique(
        i for isos in values(reaction_isozymes) for
        iso in values(isos) if any(in.(get_stoich(iso), Ref(measured_prots))) for
        i in get_stoich(iso)
    )

    # Now we make a collection of "biggest" proteins for each isozyme (or
    # otherwise relevant) that are going to be taken as most
    # representative for the computation. (This prevents having too many
    # proteins for each isozyme.)
    #
    # As an invariant, at least one protein from an isozyme must be
    # present, which is ideally the largest one.
    #
    # If there's a subunit of the protein used in other enzymes, then we
    # use the next biggest one, to make sure each isozyme is represented.
    measured_biggest = Set{Symbol}()
    for isos in values(reaction_isozymes)
        for iso in values(isos)
            gids = get_stoich(iso)
            mfs = [get(massfd, gid, 0) for gid in gids]
            idxs = sortperm(mfs, rev = true)
            for idx in idxs
                mfs[idx] == 0 && break
                gid = gids[idx]
                if !(gid in measured_biggest)
                    push!(measured_biggest, gid)
                    break
                end
            end
        end
    end

    # we also add proteins that are really big (in the upper quartile)
    pthresh = quantile(collect(values(massfd)), 0.75)
    for (gid, mass) in massfd
        if mass >= pthresh
            push!(measured_biggest, gid)
        end
    end

    # and we add proteins that are known to cause issues (they are not
    # identified by the above but cause issues if missing)
    for (rid, prot) in config.missing_protein_quirks
        if haskey(model.reactions, rid)
            push!(measured_biggest, Symbol(prot))
        end
    end

    # finally, the proteins that do not belong to this "relevant" set are
    # pruned from the measured ones
    measured_prots = collect(intersect(measured_prots, measured_biggest))

    # update the unmeasured things
    unmeasured_prots = intersect(unmeasured_prots, setdiff(Symbol.(collect(keys(model.genes))), measured_prots))

    # Some proteins were not detected but seem to be present in active
    # isozymes, so we avoid them in the descent computation later.
    #
    # Technically, these are OK to include in the model (they're moreless
    # unbounded and don't contribute to anything so they don't cause any
    # harm to actual model solution), but the gradient descent is not
    # very happy about the lack of information on these.
    for gid in setdiff(unmeasured_prots, protein_in_active_isozymes)
        for rid in find_rxns_with_gene(model, string(gid))
            delete!(reaction_isozymes, rid)
        end
    end

    # Add a quality control step where enzymes that have a very small mass
    # fraction are not descended on since there is larger uncertainty in their
    # proteomics
    for (rid, isos) in reaction_isozymes
        for (iso_id, iso) in isos
            mtot = sum(get(massfd, Symbol(gid), 0.0) for gid in keys(iso.gene_product_stoichiometry))
            mtot < config.isozyme_mass_fraction_threshold && delete!(isos, iso_id)
        end
        isempty(isos) && delete!(reaction_isozymes, rid)
    end

    # get final set of measured proteins
    measured_prots = setdiff(measured_prots, [massfd[Symbol(gid)] for (gid, mf) in massfd if mf < config.isozyme_mass_fraction_threshold])

    # We can start building the model.
    #
    # First, make a group of symbols (expressions) for parameterizing the
    # model.
    parameter_symbols = Dict(Symbol(rid) => Ex(Symbol(rid)) for rid in keys(reaction_isozymes))

    # Initial values of parameters are taken from the known kcats (again,
    # only a single isozyme is considered, more isozymes shouldn't occur
    # here)
    parameter_values = Dict(
        Symbol(rid) => begin
            kf = first(values(iso)).kcat_forward
            kr = first(values(iso)).kcat_reverse
            isnothing(kf) ? kr : kf
        end for (rid, iso) in reaction_isozymes
    )

    # Build the isozyme information
    parameter_reaction_isozymes = Dict(
        rid => Dict(
            iso_id => COBREXA.IsozymeT{Ex}(
                iso.gene_product_stoichiometry,
                isnothing(iso.kcat_forward) ? nothing : parameter_symbols[Symbol(rid)],
                isnothing(iso.kcat_reverse) ? nothing : parameter_symbols[Symbol(rid)],
            ) for (iso_id, iso) in isos
        ) for (rid, isos) in reaction_isozymes
    )

    # We know that all enzymatic reactions are simulated in a single
    # direction only, so we can use the unidirectional version of ecFBA
    # for (much!) efficiency.
    enz = unidirectional_enzyme_constrained_flux_balance_constraints(
        model;
        reaction_isozymes = parameter_reaction_isozymes,
        gene_product_molar_masses = config.gene_product_molar_masses,
        capacity = Dict(
            :total => (Symbol.(A.genes(model)), C.Between(0.0, total_capacity)),
            :membrane => (
                Symbol.(membrane_gids),
                C.Between(0.0, membrane_fraction * total_capacity),
            ),
        ),
    )
    # Remove the requirement for ATP maintenance (the original one from
    # the model is void at this point, and the leftovers after accounting
    # for protein cost are ignored)
    enz.fluxes.ATPM.bound = C.Between(0, 1000)

    # Take the constraints and make a "basic" model for later use, with
    # exact values of known measured exchanges:
    basic_model = deepcopy(enz)
    basic_model.fluxes.ATPM.bound = C.Between(config.condition_measured_atpm[condition], 1000)
    for (k, v) in cond_fluxes_dict
        startswith(string(k), "EX_") || continue
        basic_model.fluxes[k].bound = C.EqualTo(v)
    end
    serialize(joinpath(save_dir, "ecfbamodel_$variant.js"), basic_model)

    # Now convert the ecFBA model to a loss model that can be optimized.
    #
    # First we account for 13C MFA special cases, in case they're still
    # in the model:
    mfa_quirk_lookup=Dict(
        Symbol(k) => Symbol(v) for (k, v) in config.reaction_13c_mfa_quirks
    )
    function fixed_flux_value(enz, rid)
        ret = C.value(enz.fluxes[rid])
        if haskey(mfa_quirk_lookup, rid) && haskey(enz.fluxes, mfa_quirk_lookup[rid])
            ret += C.value(enz.fluxes[mfa_quirk_lookup[rid]])
        end
        return ret
    end

    # connect the computation of MSE for relative measured flux differences:
    enz *=
        :loss_flux^C.Constraint(;
            value = sum(
                C.squared(1 - fixed_flux_value(enz, vid) / vhat) for
                (vid, vhat) in cond_fluxes_dict if haskey(enz.fluxes, vid)
            ) / n_flux_observations,
            bound = nothing,
        )

    # ...same for relative growth difference:
    enz *=
        :loss_growth^C.Constraint(; # squared relative error mean
            value = C.squared(1 - C.value(enz.fluxes.BIOMASS) / mu),
            bound = nothing,
        )

    # ... and for the relative proteome measurements:
    enz *=
        :loss_measured_proteome^C.Constraint(;
            value = sum(
                C.squared(1 - C.value(enz.gene_product_amounts[gid]) / molfd[gid]) for
                gid in measured_prots if haskey(enz.gene_product_amounts, gid)
            ) / length(measured_prots),
            bound = nothing,
        )

    # ... and the ATPM relative loss:
    enz *=
        :loss_atpm^C.Constraint(;
            value = C.squared(
                1 - enz.fluxes.ATPM.value / config.condition_measured_atpm[condition],
            ),
            bound = nothing,
        )

    # ... which all sum up to the total loss:
    enz *=
        :loss_total^C.Constraint(;
            value = enz.loss_flux.value +
                    enz.loss_measured_proteome.value +
                    enz.loss_growth.value +
                    enz.loss_atpm.value,
            bound = nothing,
        )

    @info "testing if loss model solves" condition variant
    # check if everything is able to solve itself so far
    sol = D.optimized_values(
        enz,
        parameter_values;
        objective = enz.loss_total.value,#
        sense = X.Minimal,
        optimizer,
        settings,
    )
    isnothing(sol) && (
        @warn("descent is infeasible in model $condition/$variant");
        return nothing
    )

    # Finally we prepare the base for the differentiable model
    # construction
    #
    # (this additionally accounts for the "outer" problem of total loss
    # optimization)
    parameters = collect(keys(parameter_symbols))

    enz_kkt, _ = D.differentiate_prepare_kkt(
        enz,
        enz.loss_total.value,
        parameters;
        additional_derivatives = Dict(:loss_total => enz.loss_total.value),
    )

    serialize(joinpath(save_dir, "parametervalues_$variant.js"), parameter_values)
    serialize(joinpath(save_dir, "lossmodel_$variant.js"), enz)
    serialize(joinpath(save_dir, "kkteqns_$variant.js"), enz_kkt)
end
