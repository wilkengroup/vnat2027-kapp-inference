
#=
generate trial enzyme models
=#

function prepare_minimal_model(condition, prot_mass_fraction, membrane_fraction, NVARIANTS, flux_tol = 1e-3)

    mw = Dict(
        CSV.File(
            "data/proteomics/vnatriegens/vnat_molar_masses.csv",
            drop = ["Length"],
            types = [String, Float64, Float64],
        ),
    )

    # get kcat predictions by reaction
    kcat_predictions = Dict(CSV.File("results/turnup/kcat_predictions.csv"))
    kcat_predictions["H_ATPsynthase"] = 1000.0
    kcat_predictions["Na_ATPsynthase"] = 1000.0
    kcat_predictions["cyt_bo"] = 200
    kcat_predictions["cyt_bd"] = 200
    kcat_predictions["cyt_cv"] = 200
    kcat_predictions["cyt_bc1"] = 200
    kcat_predictions["nqr"] = 1000
    kcat_predictions["40523"] = 200

    kcat_predictions["12556"] = 100 # PGL
    kcat_predictions["17089"] = 100 # EDA
    kcat_predictions["17277"] = 100 # EDD
    kcat_predictions["15841"] # G6PDH2r NADPH
    kcat_predictions["38215"] # G6PDH2r NADH

    kcat_predictions["10116"] = 30 # GND
    kcat_predictions["33023"] = 30 # GND

    kcat_predictions["12653"] = 72.0 # ME
    kcat_predictions["18253"] = 72.0 # ME

    kcat_predictions["21432"] # MDH
    kcat_predictions["46012"] # MQO membrane bound, probably slower
    
    # increase kcats of central metabolism
    kcat_predictions["16249"] = 1000 # G6PI
    kcat_predictions["11816"] = 1000 # PGI
    kcat_predictions["16109"] = 1000 # PFK
    kcat_predictions["14729"] = 1000 # FBA
    kcat_predictions["18585"] = 1000 # TPI
    kcat_predictions["14801"] = 1000 # PGK
    kcat_predictions["15901"] = 1000 # PGM
    kcat_predictions["10164"] = 1000 # ENO
    kcat_predictions["18157"] = 1000 # PYK
    kcat_predictions["28042"] = 200 # PDH
    kcat_predictions["17661"] = 1000 # SUCOAS

    scale_kcat = 3600 * 1e-6
    for (k, v) in kcat_predictions
        kcat_predictions[k] = 3 * v * scale_kcat # M/h
    end

    if condition == "Glucose"
        condition_ex_rid = "EX_15903"
        allowed_flux_error = 0.4
    end
    if condition == "Succinate"
        condition_ex_rid = "EX_30031"
        allowed_flux_error = 0.4 
    end
    if condition == "Alanine"
        condition_ex_rid = "EX_57972"
        allowed_flux_error = 0.4
    end
    if condition == "Ribose"
        condition_ex_rid = "EX_47013"
        allowed_flux_error = 0.4
    end
    if condition == "Glutamate"
        condition_ex_rid = "EX_29985"
        allowed_flux_error = 0.4
    end
    if condition == "Acetate"
        condition_ex_rid = "EX_30089"
        allowed_flux_error = 0.4
    end

    kcat_lb = 0.1 * scale_kcat
    kcat_ub = 1e6 * scale_kcat
  
    # convert grrs to cobrexa format
    rr() = 9^(2 * rand() - 0.5) # smaller/larger
    avg_kcat = 300 * scale_kcat
    cap(k) = k > kcat_ub ? kcat_ub : k < kcat_lb ? kcat_lb : k
    vx(iso, rid) = COBREXA.Isozyme(
        iso.gene_product_stoichiometry,
        cap(rr() * get(kcat_predictions, rid, avg_kcat)),
        cap(rr() * get(kcat_predictions, rid, avg_kcat)),
    )

    save_dir = "results/parameter_estimation/models/$condition"
    isdir(save_dir) || mkdir(save_dir)

    omics_save_dir = "results/parameter_estimation/omics/$condition"
    isdir("results/parameter_estimation/omics") || mkdir("results/parameter_estimation/omics")
    isdir(omics_save_dir) || mkdir(omics_save_dir)

    k = 1
    kvariants = NVARIANTS
    kiter = 1
    kmaxiter = 1000
    success = false
    while true
        kiter > kmaxiter && (@warn "Iteration limit"; success = false; break)

        fluxes = DataFrame(CSV.File("results/intracellular_fluxes/sampled_directional_fluxes.csv"))
        @rsubset!(fluxes, :Condition == condition, abs(:Flux) >= flux_tol)
        @rsubset!(fluxes, :RID != "10508") # TKT this reaction is modeled as a lumped reaction in 13C, ignore
        flux_iters = unique(sort(fluxes.Iteration))[kiter]
        @rsubset!(fluxes, :Iteration == flux_iters)

        fd = Dict(r.RID => r.Flux for r in eachrow(fluxes))
        mu = fd["BIOMASS"]
        delete!(fd, "BIOMASS")

        # specific changes
        if condition == "Acetate"
            delete!(fd, "19521") # PTA
            delete!(fd, "11352") # ACK
        end

        model = deserialize("results/parameter_estimation/models/$(condition)/simplified.js")
        model.reactions[condition_ex_rid].lower_bound = -1000.0

        rid_grrs = Dict(
            rid => model.reactions[rid].gene_association for
            rid in A.reactions(model) if !isnothing(model.reactions[rid].gene_association)
        )

        reaction_isozymes = Dict(k => Dict(kk => vx(vv, k) for (kk, vv) in v) for (k, v) in rid_grrs)

        membrane_gids = get_membrane_genes(model)
        all_gids = collect(keys(model.genes))
        total_cap = 0.30 * 0.45 * 1e6 # g/gprot * gprot / gDW * scaling [just to get in the ball park]

        ct = enzyme_constrained_flux_balance_constraints(
            model;
            reaction_isozymes,
            gene_product_molar_masses = mw,
            capacity = Dict(:membrane => (Symbol.(membrane_gids), total_cap * membrane_fraction), :total => (Symbol.(all_gids), total_cap)),
        )

        # must be able to hit measured fluxes
        for (rid, bnd) in fd
            if bnd > 0
                ct.fluxes[Symbol(rid)].bound = C.Between(bnd * (1 - allowed_flux_error), bnd * (1 + allowed_flux_error))
            else
                ct.fluxes[Symbol(rid)].bound = C.Between(bnd * (1 + allowed_flux_error), bnd * (1 - allowed_flux_error))
            end
        end

        sol = X.optimized_values(
            ct,
            optimizer = Gurobi.Optimizer,
            objective = ct.objective.value,
            sense = X.Maximal,
        )

        isnothing(sol) && (kiter += 1; continue)
        sol.objective > 0.1 || (kiter += 1; @warn("Failure to find a minimal model..."); continue)

        # delete inactive reactions
        rids = [string(k) for (k, v) in sol.fluxes if abs(v) < flux_tol]
        for rid in rids
            delete!(model.reactions, rid)
            delete!(reaction_isozymes, rid)
        end

        # sanity test that futile cycles are gone
        haskey(model.reactions, "16109") && haskey(model.reactions, "11064") && (@warn("FBP && PFK present"); continue)
        haskey(model.reactions, "18157") && haskey(model.reactions, "11364") && (@warn("PYK && PPS present"); continue)
        haskey(model.reactions, "28370") && haskey(model.reactions, "18617") && (@warn("PPC && PPCK present"); continue)
         
        # make model reactions one directional
        forward_rxns = String[]
        reverse_rxns = String[]
        for (rid, rxn) in model.reactions
            flux = sol.fluxes[Symbol(rid)]
            if string(rid) ∉ ["BIOMASS", "ATPM"]
                if flux < 0 # reverse reaction
                    model.reactions[string(rid)].lower_bound = -1000
                    model.reactions[string(rid)].upper_bound = 0
                    push!(reverse_rxns, string(rid))
                else # forward reaction
                    model.reactions[string(rid)].lower_bound = 0
                    model.reactions[string(rid)].upper_bound = 1000
                    push!(forward_rxns, string(rid))
                end
            end
        end

        # remove genes and metabolites
        remove_orphans!(model)

        # serialize flux data
        cond_fluxes_dict = Dict(
            Symbol.(k) .=> v for
            (k, v) in zip(fluxes.RID, fluxes.Flux) if haskey(model.reactions, k)
        )
        cond_fluxes_dict[Symbol("BIOMASS")] = mu
        serialize(joinpath(omics_save_dir, "fluxes_$k.js"), cond_fluxes_dict)

        # save model
        serialize(joinpath(save_dir, "model_$k.js"), model)
        serialize(joinpath(save_dir, "reaction_isozymes_$k.js"), reaction_isozymes)
        k += 1
        kiter += 1
        k > kvariants && (success = true; break)
    end

    @info "Attempted = " * string(kiter)
    return success
end
