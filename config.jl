
"""
Listing of growth conditions used in the analysis
"""
vn_all_conditions = ["Glucose", "Succinate", "Alanine", "Ribose", "Glutamate", "Acetate"]

"""
A helper function to identify transporter reactions.
"""
is_transporter_name(model, rid) = startswith(rid, "EX_") || model.reactions[rid].stoichiometry |> keys |> collect |> x -> last.(split.(x, "_")) |> unique |> length != 1

"""
A huge configuration object for the whole reconstruction and analysis for V. natriegens.
"""
vnat_config = (
    model_name = "vnat",
    conditions = vn_all_conditions,
    n_variants = 100,
    default_carbon_source = "EX_15903",
    transporters_to_keep = Dict(
        condition => [
            String(r.RID) for r in CSV.File(
                "data/transporter_simplification/vnat/$condition.tsv",
            )
        ] for condition in vn_all_conditions
    ),
    quirks_remove_reactions_in_condition = Dict(
        # Acetate uptake does not happen through this pathway, fix it.
        "Acetate" => [
            "11352",
            "19521", # PTAr
        ],
    ),
    quirks_remove_reactions = [
        # Some reactions that we know to be inactive in the environment
        "11844", # PFL - anaerobic
        "51616", # ATP:formate 2'-oxidoreductase" - anaerobic
        "51620", # CTP:formate 2'-oxidoreductase" - anaerobic
        "51624", # GTP:formate 2'-oxidoreductase" - anaerobic
        "51628", # UTP:formate 2'-oxidoreductase" - anaerobic
        "16601", # L-aspartate ammonia-lyase (fumarate-forming) - weak proteomic evidence
        "46012", # MQO (quinol) - bad proteomic evidence for this reaction
        "18229", # GLYCLTDx
        "18169", # HOG
        "14369", # PGLYCP
    ],
    test_carbon_source_lb = -20.0,
    carbon_sources = Dict(
        "Acetate" => "EX_30089",
        "Alanine" => "EX_57972",
        "Glucose" => "EX_15903",
        "Glutamate" => "EX_29985",
        "Glycerol" => "EX_17754",
        "Ribose" => "EX_47013",
        "Succinate" => "EX_30031",
    ),
    # TODO this is more of actual data than a config.
    condition_measured_atpm = Dict(
        "Acetate" => 105.708, # from 13C
        "Alanine" => 96.217, # 13C
        "Glucose" => 88.675,
        "Glutamate" => 101.82, # 13C
        # "Glycerol" => , # no glycerol here
        "Ribose" => 141.54, # 13C
        "Succinate" => 54.7155,
    ),
    quantitative_proteomics_csv = "data/proteomics/vnat/quantitative_proteome.csv",
    reaction_enzyme_presence_threshold = 0.25, # some reactions don't have decent coverage, we ignore those
    reaction_enzymes_always_present = ["28094", "25213", "28386", "15009", "23864"], # ...except for the ones that are required for biomass production
    model_path = "parameter_estimation/models/vnat",
    omics_path = "parameter_estimation/omics/vnat",
    diff_model_path = "parameter_estimation/differentiable_models/vnat",
    results_path_base = "results_descent/vnat",
    gene_product_molar_masses = Dict(
        CSV.File(
            "data/proteomics/vnat/vnat_molar_masses.csv",
            drop = ["Length"],
            types = [String, Float64, Float64],
        ),
    ),
    kcat_predictions = Dict(CSV.File("data/kinetics/vnat/kcat_predictions.csv")),
    kcat_prediction_quirks = Dict(
        "H_ATPsynthase" => 1000.0,
        "Na_ATPsynthase" => 1000.0,
        "cyt_bo" => 200,
        "cyt_bd" => 200,
        "cyt_cv" => 200,
        "cyt_bc1" => 200,
        "nqr" => 1000,
        "40523" => 200,
        "12556" => 100, # PGL
        "17089" => 100, # EDA
        "17277" => 100, # EDD
        # "15841" # G6PDH2r NADPH
        # "38215" # G6PDH2r NADH

        "10116" => 30,# GND
        "33023" => 30,# GND
        "12653" => 72.0,# ME
        "18253" => 72.0,# ME

        # "21432" # MDH
        # "46012" # MQO membrane bound, probably slower

        # increase kcats of central metabolism
        "16249" => 1000, # G6PI
        "11816" => 1000, # PGI
        "16109" => 1000, # PFK
        "14729" => 1000, # FBA
        "18585" => 1000, # TPI
        "14801" => 1000, # PGK
        "15901" => 1000, # PGM
        "10164" => 1000, # ENO
        "18157" => 1000, # PYK
        "28042" => 200, # PDH
        "17661" => 1000, # SUCOAS
    ),
    allowed_flux_error = 0.4,
    default_expectable_kcat = 300, # used as a default for missing data
    base_fluxes_csv = "data/intracellular_fluxes/vnat/sampled_directional_fluxes.csv",
    base_fluxes_iterations = 1000,
    minimal_model_cycle_checks = Dict(
        "FBP and PFK" => ["16109", "11064"],
        "PYK and PPS" => ["18157", "11364"],
        "PPC and PPCK" => ["28370", "18617"],
    ),
    missing_protein_quirks = Dict(
        "27758" => "PN96_RS21250", # glycine:NAD+ 2-oxidoreductase
    ),
    reaction_13c_mfa_quirks = Dict(
        "15841" => "38215", # ZWF
        "10116" => "33023", # GND
        "18253" => "12653", # ME
    ),
    isozyme_mass_fraction_threshold = 1e-6,
    replicate_variability = 0.1, # how much wiggle room to give initial kapp guesses
    ignore_flux_measurements = ["10508",], # TKT is lumped in MFA estimate
    membrane_fraction = 0.12, #gprot/gprottotal
    prot_mass_fraction = 0.458, # g/gDW
    metabolic_proteome_fraction = 0.3, # gprot/gprottotal
    flux_tol = 1e-3,
    unit_correction = 3600 * 1e-6,
)

ecoli_conditions = [
    # "pgi1"
    # "pgi2"
    # "pgi3"
    # "pgi4"
    # "pgi5"
    # "pgi6"
    # "pgi7"
    # "pgi8"
    # "WT1"
    # "WT2"
    # "sdh1"
    # "sdh2"
    # "sdh3"
    # "tpi1"
    # "tpi2"
    # "tpi3"
    # "tpi4"
    # "pts1"
    # "pts2"
    # "pts3"
    # "pts4"
    "Acetate"
    "Fructose"
    "Galactose"
    "Glucose"
    "Glycerol"
    "Pyruvate"
    "Succinate" 
]

"""
A huge configuration object for the whole reconstruction and analysis for E.
coli, based on Heckman et al. 2020 (MG1655), as well as Gerosa et al. 2015 and
Schmidt et al. 2016 (BW25113).
"""
ecoli_config = (
    model_name = "ecoli",
    conditions = ecoli_conditions,
    n_variants = 1, # no Bayesian posteriors available
    default_carbon_source = "EX_glc__D_e",
    transporters_to_keep = Dict(
        condition => [
            String(r.RID) for r in CSV.File(
                "data/transporter_simplification/ecoli/$condition.tsv",
            )
        ] for condition in ecoli_conditions
    ),
    metabolic_transporters = [
        String(r.RID) for r in CSV.File(
            "data/transporter_simplification/ecoli/metabolic_transporters.csv",
        )
    ],
    quirks_remove_reactions_in_condition = Dict(
        # Acetate uptake does not happen through this pathway, fix it.
        "Acetate" => [
            "PFK",
            "PYK",  
            "ACKr",
            "PTAr",
        ], # get rid of futile cycles below
        "Glycerol" => [
            "PFK",
            "PPS",
        ],
        "Glucose" => [
            "FBP",
            "PPS"
        ],
        "Fructose" => [
            "PFK",
            "PPS"
        ],
        "Galactose" => [
            "FBP",
            "PPS"
        ],
        "Pyruvate" => [
            "PFK",
            "PYK",
        ],
        "Succinate" => [
            "PFK",
            "PYK",
        ],
    ),
    quirks_remove_reactions = [
        # Some reactions that we know to be inactive in the environment
        "PFL", # PFL - anaerobic
    ],
    test_carbon_source_lb = -20.0,
    carbon_sources = Dict(
        "pgi1" => "EX_glc__D_e",
        "pgi2" => "EX_glc__D_e",
        "pgi3" => "EX_glc__D_e",
        "pgi4" => "EX_glc__D_e",
        "pgi5" => "EX_glc__D_e",
        "pgi6" => "EX_glc__D_e",
        "pgi7" => "EX_glc__D_e",
        "pgi8" => "EX_glc__D_e",
        "WT1" => "EX_glc__D_e",
        "WT2" => "EX_glc__D_e",
        "sdh1" => "EX_glc__D_e",
        "sdh2" => "EX_glc__D_e",
        "sdh3" => "EX_glc__D_e",
        "tpi1" => "EX_glc__D_e",
        "tpi2" => "EX_glc__D_e",
        "tpi3" => "EX_glc__D_e",
        "tpi4" => "EX_glc__D_e",
        "pts1" => "EX_glc__D_e",
        "pts2" => "EX_glc__D_e",
        "pts3" => "EX_glc__D_e",
        "pts4" => "EX_glc__D_e",
        "Acetate" => "EX_ac_e",
        "Fructose" => "EX_fru_e",
        "Galactose" => "EX_gal_e",
        "Glucose" => "EX_glc__D_e",
        "Glycerol" => "EX_glyc_e",
        "Pyruvate" => "EX_pyr_e",
        "Succinate" => "EX_succ_e", 
    ),
    # TODO this is more of actual data than a config.
    condition_measured_atpm = Dict(rid => 6.86 for rid in ecoli_conditions),
    quantitative_proteomics_csv = "data/proteomics/ecoli/ecoli_quantitative_proteome.csv",
    reaction_enzyme_presence_threshold = 0.25, # some reactions don't have decent coverage, we ignore those
    reaction_enzymes_always_present = [], 
    model_path = "parameter_estimation/models/ecoli",
    omics_path = "parameter_estimation/omics/ecoli",
    results_path_base = "results_descent/ecoli",
    diff_model_path = "parameter_estimation/differentiable_models/ecoli",
    gene_product_molar_masses = Dict(
        CSV.File(
            "data/proteomics/ecoli/ecoli_molar_masses.csv",
            types = [String, Float64],
        ),
    ),
    kcat_predictions = Dict(CSV.File("data/kinetics/ecoli/heckman_kmaxs.csv")),
    kcat_prediction_quirks = Dict(),
    allowed_flux_error = 0.5, # pyruvate condition needs this
    default_expectable_kcat = 50, # used as a default for missing data
    base_fluxes_csv = "data/intracellular_fluxes/ecoli/ecoli_fluxes.csv",
    base_fluxes_iterations = 1, # no Bayesian estimates
    minimal_model_cycle_checks = Dict(
        "FBP and PFK" => ["FBP", "PFK"],
        "PYK and PPS" => ["PYK", "PPS"],
    ),
    missing_protein_quirks = Dict(),
    reaction_13c_mfa_quirks = Dict(),
    isozyme_mass_fraction_threshold = 1e-6,
    replicate_variability = 0.1, # how much wiggle room to give initial kapp guesses
    ignore_flux_measurements = [],
    membrane_fraction = 0.12, #gprot/gprottotal
    prot_mass_fraction = 0.55, # g/gDW
    metabolic_proteome_fraction = 0.3, # gprot/gprottotal
    flux_tol = 1e-3,
    unit_correction = 3600 * 1e-6,
)
