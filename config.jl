
# These are all the e coli conditions

ecoli_conditions = [
    # "pgi1-1"
    # "pgi2-1"
    # "pgi3-1"
    # "pgi4-1"
    # "pgi5-1"
    # "pgi6-1"
    # "pgi7-1"
    # "pgi8-1"
    "WT1-1"
    # "WT2-1"
    # "sdh1-1"
    # "sdh2-1"
    # "sdh3-1"
    # "tpi1-1"
    # "tpi2-1"
    # "tpi3-1"
    # "tpi4-1"
    # "pts1-1"
    # "pts2-1"
    # "pts3-1"
    # "pts4-1"
    # "pgi1-2"
    # "pgi2-2"
    # "pgi3-2"
    # "pgi4-2"
    # "pgi5-2"
    # "pgi6-2"
    # "pgi7-2"
    # "pgi8-2"
    # "WT1-2"
    # "WT2-2"
    # "sdh1-2"
    # "sdh2-2"
    # "sdh3-2"
    # "tpi1-2"
    # "tpi2-2"
    # "tpi3-2"
    # "tpi4-2"
    # "pts1-2"
    # "pts2-2"
    # "pts3-2"
    # "pts4-2"
    # "Glucose"
    # "Glycerol"
    # "Succinate"
    # "Acetate"
    # "Pyruvate"
]

"""
A huge configuration object for the whole reconstruction and analysis for E.
coli, based on Heckman et al. 2020 (MG1655), as well as Gerosa et al. 2015 and
Schmidt et al. 2016 (BW25113).
"""
ecoli_config = (
    conditions = ecoli_conditions,
    n_variants = 1, # no Bayesian posteriors available
    default_carbon_source = "EX_glc__D_e",
    transporters_to_keep = Dict(
        condition => [
            String(r.RID) for
            r in CSV.File("data/transporter_simplification/ecoli/$condition.tsv")
        ] for condition in ecoli_conditions
    ),
    metabolic_transporters = [
        String(r.RID) for r in
        CSV.File("data/transporter_simplification/ecoli/metabolic_transporters.csv")
    ],
    quirks_remove_reactions_in_condition = Dict(
        "Acetate" => ["PFK", "PYK",], # get rid of futile cycles below
        "Glycerol" => ["PFK", "PPS"],
        "Glucose" => ["FBP", "PPS"],
        "Fructose" => ["PFK", "PPS"],
        "Galactose" => ["FBP", "PPS"],
        "Pyruvate" => ["PFK", "PYK"],
        "Succinate" => ["PFK", "PYK"],
    ),
    quirks_remove_reactions = [
    ],
    test_carbon_source_lb = -20.0,
    carbon_sources = Dict(
        "pgi1-1" => "EX_glc__D_e",
        "pgi2-1" => "EX_glc__D_e",
        "pgi3-1" => "EX_glc__D_e",
        "pgi4-1" => "EX_glc__D_e",
        "pgi5-1" => "EX_glc__D_e",
        "pgi6-1" => "EX_glc__D_e",
        "pgi7-1" => "EX_glc__D_e",
        "pgi8-1" => "EX_glc__D_e",
        "WT1-1" => "EX_glc__D_e",
        "WT2-1" => "EX_glc__D_e",
        "sdh1-1" => "EX_glc__D_e",
        "sdh2-1" => "EX_glc__D_e",
        "sdh3-1" => "EX_glc__D_e",
        "tpi1-1" => "EX_glc__D_e",
        "tpi2-1" => "EX_glc__D_e",
        "tpi3-1" => "EX_glc__D_e",
        "tpi4-1" => "EX_glc__D_e",
        "pts1-1" => "EX_glc__D_e",
        "pts2-1" => "EX_glc__D_e",
        "pts3-1" => "EX_glc__D_e",
        "pts4-1" => "EX_glc__D_e",
        "pgi1-2" => "EX_glc__D_e",
        "pgi2-2" => "EX_glc__D_e",
        "pgi3-2" => "EX_glc__D_e",
        "pgi4-2" => "EX_glc__D_e",
        "pgi5-2" => "EX_glc__D_e",
        "pgi6-2" => "EX_glc__D_e",
        "pgi7-2" => "EX_glc__D_e",
        "pgi8-2" => "EX_glc__D_e",
        "WT1-2" => "EX_glc__D_e",
        "WT2-2" => "EX_glc__D_e",
        "sdh1-2" => "EX_glc__D_e",
        "sdh2-2" => "EX_glc__D_e",
        "sdh3-2" => "EX_glc__D_e",
        "tpi1-2" => "EX_glc__D_e",
        "tpi2-2" => "EX_glc__D_e",
        "tpi3-2" => "EX_glc__D_e",
        "tpi4-2" => "EX_glc__D_e",
        "pts1-2" => "EX_glc__D_e",
        "pts2-2" => "EX_glc__D_e",
        "pts3-2" => "EX_glc__D_e",
        "pts4-2" => "EX_glc__D_e",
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
        CSV.File("data/proteomics/ecoli/ecoli_molar_masses.csv", types = [String, Float64]),
    ),
    kcat_predictions = Dict(CSV.File("data/kinetics/ecoli/heckman_kmaxs.csv")),
    kcat_prediction_quirks = Dict(),
    allowed_flux_error = 2., # larger starting errors are needed here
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
    membrane_fraction = 0.2, #gprot/gprottotal
    prot_mass_fraction = 0.55, # g/gDW
    metabolic_proteome_fraction = 0.5, # gprot/gprottotal
    flux_tol = 1e-3,
    prune_flux_tol = 1e-6,
    unit_correction = 3600 * 1e-6,
    max_model_init_attempts = 50,
    allow_proteomic_sampling = false,
)
