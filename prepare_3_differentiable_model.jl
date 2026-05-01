

function get_diff_models(condition, prot_mass_fraction, membrane_fraction, NVARIANTS)

    # import molar masses
    mw = Dict(
        CSV.File(
            "data/proteomics/vnatriegens/vnat_molar_masses.csv",
            drop = ["Length"],
            types = [String, Float64, Float64],
        ),
    )

    if condition == "Glucose"
        ex_rid = "EX_15903"
        atpm_measured = 88.675
    end
    if condition == "Succinate"
        ex_rid = "EX_30031"
        atpm_measured = 54.7155
    end
    if condition == "Alanine"
        condition_ex_rid = "EX_57972"
        atpm_measured = 96.217 # from 13C
    end
    if condition == "Glutamate"
        condition_ex_rid = "EX_29985"
        atpm_measured = 101.82 # from 13C
    end
    if condition == "Ribose"
        condition_ex_rid = "EX_47013"
        atpm_measured = 141.54 # from 13C
    end
    if condition == "Acetate"
        condition_ex_rid = "EX_30089"
        atpm_measured = 105.708 # from 13C
    end

    save_dir = joinpath("results", "parameter_estimation", "differentiable_models", condition)

    isdir("results/parameter_estimation/differentiable_models") || mkdir("results/parameter_estimation/differentiable_models")    
    isdir(save_dir) || mkdir(save_dir)

    ncorr = 0
    success = true
    for variant in string.(1:NVARIANTS)

        model = deserialize("results/parameter_estimation/models/$(condition)/model_$variant.js")

        # get the actual proteome the model captures
        massfd = deserialize(
            "results/parameter_estimation/omics/$(condition)/proteome_massfracs_$variant.js",
        )
        molfd = deserialize(
            "results/parameter_estimation/omics/$(condition)/proteome_molefracs_$variant.js",
        )

        total_proteome_in_model = sum(massfd[gid] for gid in keys(model.genes) if haskey(massfd, gid))
        total_capacity = prot_mass_fraction * total_proteome_in_model * 10^6 # ug/gDW NB: this will overestimate total if you ignore small proteins!

        # load condition specific data
        cond_fluxes_dict = deserialize("results/parameter_estimation/omics/$(condition)/fluxes_$variant.js")
        mu = cond_fluxes_dict[:BIOMASS]
        delete!(cond_fluxes_dict, :BIOMASS)

        # flux observations
        Nfluxes = count(
            true for (vid, vhat) in cond_fluxes_dict if
            haskey(model.reactions, string(vid))
        )

        # get initial parameter values
        reaction_isozymes = deserialize(
            "results/parameter_estimation/models/$condition/reaction_isozymes_$variant.js",
        )

        # membrane bound
        membrane_gids = get_membrane_genes(model)

        # protein observations
        measured_prots = collect(gid for (gid, molf) in molfd if haskey(model.genes, string(gid)))

        # find unmeasured and not involved in a complex that is recorded
        unmeasured_prots = setdiff(Symbol.(collect(keys(model.genes))), measured_prots)

        get_stoich(iso) = Symbol.(collect(keys(iso.gene_product_stoichiometry)))

        protein_in_active_isozymes = unique(
            vcat(
                [
                    get_stoich(iso) for isos in values(reaction_isozymes) for
                    iso in values(isos) if any(in.(get_stoich(iso), Ref(measured_prots)))
                ]...,
            ),
        )
        
        # at least one protein from an isozyme must be present, ideally the largest.
        # If a subunit is used in other enzymes, then use the next biggest one to make sure each isozyme is represented
        measured_biggest = Symbol[]
        for isos in values(reaction_isozymes)
            for iso in values(isos)
                gids = get_stoich(iso)
                mfs = [get(massfd, string(gid), 0) for gid in gids]
                idxs = sortperm(mfs, rev=true)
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
        
        # to this measured_biggest group, also add the proteins in the upper quartile
        pthresh = quantile(collect(values(massfd)), 0.75)
        append!(measured_biggest, [Symbol(k) for (k, v) in massfd if v >= pthresh])

        # add these specifically - problem causers
        if haskey(model.reactions, "27758") # glycine:NAD+ 2-oxidoreductase
            push!(measured_biggest, Symbol("PN96_RS21250"))
        end
        unique!(measured_biggest) 

        measured_prots = intersect(measured_prots, measured_biggest)

        zero_prots = setdiff(unmeasured_prots, protein_in_active_isozymes) # these should not be descended on
        rxns_no_descent = vcat([find_rxns_with_gene(model, string(gid)) for gid in zero_prots]...) 
        for rid in rxns_no_descent # these are freebies for the model, but it causes problems when they are not excluded
            delete!(reaction_isozymes, rid)
        end
        
        Nprots_nonzeros = length(measured_prots)

        # make parameterized version
        parameter_symbols = Dict(Symbol(rid) => Ex(Symbol(rid)) for rid in keys(reaction_isozymes))

        parameter_values = Dict(
            Symbol(rid) => begin
                kf = first(values(iso)).kcat_forward
                kr = first(values(iso)).kcat_reverse
                isnothing(kf) ? kr : kf
            end for (rid, iso) in reaction_isozymes
        )

        parameter_reaction_isozymes = Dict(
            rid => Dict(
                iso_id => COBREXA.IsozymeT{Ex}(
                    iso.gene_product_stoichiometry,
                    isnothing(iso.kcat_forward) ? nothing : parameter_symbols[Symbol(rid)],
                    isnothing(iso.kcat_reverse) ? nothing : parameter_symbols[Symbol(rid)],
                ) for (iso_id, iso) in isos
            ) for (rid, isos) in reaction_isozymes
        )

        # simplify constraint tree model to get rid of bidirectional hangovers
        enz = unidirectional_enzyme_constrained_flux_balance_constraints(
            model;
            reaction_isozymes = parameter_reaction_isozymes,
            gene_product_molar_masses = mw,
            capacity = Dict(
                :total => (Symbol.(A.genes(model)), C.Between(0.0, total_capacity)),
                :membrane => (Symbol.(membrane_gids), C.Between(0.0, membrane_fraction * total_capacity)),
            ),
        )
        enz.fluxes.ATPM.bound = C.Between(0, 1000)

        # constrain exchanges to observations for growth max problem
        basic_model = deepcopy(enz)
        basic_model.fluxes.ATPM.bound = C.Between(atpm_measured, 1000)
        for (k, v) in cond_fluxes_dict
            !startswith(string(k), "EX_") && continue
            basic_model.fluxes[k].bound = C.EqualTo(v)
        end    
        serialize(joinpath(save_dir, "ecfbamodel_$variant.js"), basic_model)
        
        # add loss function in pieces
        
        # add a function to account for 13c mfa special cases in case they are still in model
        special_fluxes(enz, rid) = begin
            if rid == Symbol("15841") # ZWF
                if haskey(enz.fluxes, Symbol("38215"))
                    C.value(enz.fluxes[rid]) + C.value(enz.fluxes[Symbol("38215")])
                else
                    C.value(enz.fluxes[rid])
                end
            elseif rid == Symbol("10116") # GND
                if haskey(enz.fluxes, Symbol("33023"))
                    C.value(enz.fluxes[rid]) + C.value(enz.fluxes[Symbol("33023")])
                else
                    C.value(enz.fluxes[rid])
                end
            elseif rid == Symbol("18253") # ME
                if haskey(enz.fluxes, Symbol("12653"))
                    C.value(enz.fluxes[rid]) + C.value(enz.fluxes[Symbol("12653")])
                else
                    C.value(enz.fluxes[rid])
                end
            else
                C.value(enz.fluxes[rid])
            end
        end

        enz *=
            :loss_flux^C.Constraint(; # squared relative error mean
                value = 1 / Nfluxes * sum(
                    C.squared(1 -  special_fluxes(enz, vid) / vhat) for
                    (vid, vhat) in cond_fluxes_dict if
                    haskey(enz.fluxes, vid)
                ),
                bound = nothing,
            )

        enz *=
            :loss_growth^C.Constraint(; # squared relative error mean
                value = C.squared(1 - C.value(enz.fluxes.BIOMASS) / mu),
                bound = nothing,
            )

        enz *= :loss_measured_proteome^C.Constraint(; # squared relative error mean
                value = 1 / Nprots_nonzeros * sum(
                    C.squared(
                        1 - C.value(enz.gene_product_amounts[gid]) / molfd[gid]
                    ) for # bigger enzymes more important than smaller ones
                    gid in measured_prots
                ),
                bound = nothing,
            )

        enz *= :loss_atpm^C.Constraint(;
            value = C.squared(1 - enz.fluxes.ATPM.value / atpm_measured),
            bound = nothing, 
        )

        enz *=
            :loss_total^C.Constraint(;
                value = enz.loss_flux.value +
                        enz.loss_measured_proteome.value +
                        enz.loss_growth.value + 
                        enz.loss_atpm.value,
                bound = nothing,
            )

        # test if everything works
        sol = D.optimized_values(
            enz,
            parameter_values;
            objective = enz.loss_total.value,#
            optimizer = Gurobi.Optimizer,
            sense = X.Minimal,
        )
        isnothing(sol) && (@warn "Descent infeasibility $variant"; success = false; continue)

        parameters = collect(keys(parameter_symbols))

        enz_kkt, _ = D.differentiate_prepare_kkt(
            enz,
            enz.loss_total.value, 
            parameters;
            additional_derivatives = Dict(:loss_total => enz.loss_total.value), # outer problem
        );

        (f_A, f_B, fs, parameters, _A, _B, _xs) = enz_kkt;

        serialize(joinpath(save_dir, "parametervalues_$variant.js"), parameter_values)
        serialize(joinpath(save_dir, "lossmodel_$variant.js"), enz)
        serialize(joinpath(save_dir, "kkteqns_$variant.js"), enz_kkt)
        ncorr +=1
    end
    @info "Num models written = $ncorr"

    return success
end
