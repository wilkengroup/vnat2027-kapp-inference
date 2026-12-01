
"""
This generates many (`n_variants`) trial enzyme models.
"""
function prepare_minimal_model(; condition, seed, optimizer, settings, config)

    # kcats are saved in 1/s; we convert this to protein flux in umol/h (this
    # is to prevent various nasty scaling issues if we did mmol/h)
    scale_kcat = config.unit_correction

    # here we load kcat predictions by reaction and convert them to umol/h. The
    # additional scale of `3` is to prevent issues with the base
    # machine-learning-based estimation (many of these don't allow the model to
    # solve).
    kcat_predictions = Dict(
        k => 3 * v * scale_kcat for
        (k, v) in merge(config.kcat_predictions, config.kcat_prediction_quirks)
    )

    kcat_lb = 0.1 * scale_kcat
    kcat_ub = 1e6 * scale_kcat

    # convert grrs to COBREXA format, add some random initialization (add
    # roughly +- 1 order of magnitude without going down to much, so more like
    # -0.5 +1.5 orders)
    rr() = 9^(2 * rand() - 0.5)
    default_kcat = config.default_expectable_kcat * scale_kcat
    cap(k) = k > kcat_ub ? kcat_ub : k < kcat_lb ? kcat_lb : k
    vx(iso, rid) = COBREXA.Isozyme(
        iso.gene_product_stoichiometry,
        cap(rr() * get(kcat_predictions, rid, default_kcat)),
        cap(rr() * get(kcat_predictions, rid, default_kcat)),
    )

    # prepare space for saving stuff
    save_dir = "$(config.model_path)/$condition/$seed"
    mkpath(save_dir)

    omics_save_dir = "$(config.omics_path)/$condition/$seed"
    mkpath(omics_save_dir)

    # try to generate n_variants of models
    k = 0
    kiter = 0
    while k < config.n_variants
        kiter += 1

        kiter > config.base_fluxes_iterations && error(
            "Iteration limit hit, could not prepare sufficient minimal models ($k/$(config.n_variants)",
        )

        fluxes = DataFrame(CSV.File(config.base_fluxes_csv))
        @rsubset!(fluxes, :Condition == condition, abs(:Flux) >= config.flux_tol)

        # Ignore some flux measurements
        for rid in config.ignore_flux_measurements
            @rsubset!(fluxes, :RID != rid)
        end

        # pick the i-th iteration from the somewhat holey numbering in the
        # table
        flux_iters = unique(sort(fluxes.Iteration))[kiter]
        @rsubset!(fluxes, :Iteration == flux_iters)

        fd = Dict(r.RID => r.Flux for r in eachrow(fluxes))

        # get the target growth
        mu = fd["BIOMASS"]
        delete!(fd, "BIOMASS")

        # apply condition-specific quirks
        for rid in get(config.quirks_remove_reactions_in_condition, condition, [])
            delete!(fd, rid)
        end

        initializing_model_attempts = 0
        while initializing_model_attempts <= config.max_model_init_attempts # try at most this many times to get random initial conditions
            initializing_model_attempts += 1
            
            # load model, feed it with the desired carbon source
            model = deserialize(joinpath(save_dir, "simplified.js"))
            model.reactions[config.carbon_sources[condition]].lower_bound = -1000.0

            # assemble various stuff
            rid_grrs = Dict(
                rid => model.reactions[rid].gene_association for
                rid in A.reactions(model) if !isnothing(model.reactions[rid].gene_association)
            )

            reaction_isozymes = Dict(k => Dict(kk => vx(vv, k) for (kk, vv) in v) for (k, v) in rid_grrs)

            membrane_gids = get_membrane_genes(model)
            all_gids = collect(keys(model.genes))
            # total capacity is:
            # g/gprot * gprot/gDW * un-scaling
            # (the scaling needs to be synced with scale_kcat!)
            total_cap = config.metabolic_proteome_fraction * config.prot_mass_fraction * 1e6

            # make a CT of the model
            ct = enzyme_constrained_flux_balance_constraints(
                model;
                reaction_isozymes,
                gene_product_molar_masses = config.gene_product_molar_masses,
                capacity = Dict(
                    :membrane => (Symbol.(membrane_gids), total_cap * config.membrane_fraction),
                    :total => (Symbol.(all_gids), total_cap),
                ),
            )

            # add constraints that make sure that the reactions are within the
            # allowed flux error from the measurements
            #
            # (bnd can be negative so we need the minmax treatment)
            for (rid, bnd) in fd
                haskey(ct.fluxes, Symbol(rid)) || continue
                interval = bnd .* [1-config.allowed_flux_error, 1+config.allowed_flux_error]
                ct.fluxes[Symbol(rid)].bound = C.Between(min(interval...), max(interval...))
            end

            # get a preliminary solution
            sol = X.optimized_values(
                ct;
                optimizer,
                settings,
                objective = ct.objective.value,
                sense = X.Maximal,
            )

            # if it doesn't solve or the solution doesn't grow too much, try another model
            if isnothing(sol)
                continue
            end
            if sol.objective <= 0.1
                continue
            end

            # purge out all inactive reactions
            for (k, v) in sol.fluxes
                abs(v) < config.prune_flux_tol || continue
                rid = string(k)
                delete!(model.reactions, rid)
                delete!(reaction_isozymes, rid)
            end

            # sanity test that the usual futile cycles are gone
            check_ok=true
            for (check, rids) in config.minimal_model_cycle_checks
                if all(haskey.(Ref(model.reactions), rids))
                    @warn "Model contains a futile cycle" kiter check rids
                    check_ok=false
                end
            end
            check_ok || continue

            # make all model reactions unidirectional
            for (rid, rxn) in model.reactions
                flux = sol.fluxes[Symbol(rid)]
                if !(string(rid) in ["BIOMASS", "ATPM"])
                    if flux < 0
                        # reverse reaction
                        model.reactions[rid].lower_bound = -1000
                        model.reactions[rid].upper_bound = 0
                    else
                        # forward reaction
                        model.reactions[rid].lower_bound = 0
                        model.reactions[rid].upper_bound = 1000
                    end
                end
            end

            # remove genes and metabolites
            remove_orphans!(model)

            # So now we have a `k`-th model, so bump `k` and save it with that id
            k += 1

            cond_fluxes_dict = Dict(
                Symbol.(k) .=> v for
                (k, v) in zip(fluxes.RID, fluxes.Flux) if haskey(model.reactions, k)
            )
            cond_fluxes_dict[Symbol("BIOMASS")] = mu
            serialize(joinpath(omics_save_dir, "fluxes_$k.js"), cond_fluxes_dict)

            serialize(joinpath(save_dir, "model_$k.js"), model)
            serialize(joinpath(save_dir, "reaction_isozymes_$k.js"), reaction_isozymes)
            break
        end

        if initializing_model_attempts >= config.max_model_init_attempts
            @warn("Unable to find feasible initial conditions for variant: $kiter and $condition")
        end
    end

    @info "Iterations finished" kiter
end
