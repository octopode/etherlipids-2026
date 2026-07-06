ANALYSIS_ENV = "../envs/analysis.yaml"


rule all:
    input:
        config["outputs"]["central_tsv"],
        config["outputs"]["peg_central_tsv"],
        config["outputs"]["pure_lipids_plot"],
        config["outputs"]["pure_lipids_h_eff_plot"],
        config["outputs"]["dope_host_plot"],
        config["outputs"]["dope_host_h_eff_plot"],
        config["outputs"]["host_regression_tsv"],
        config["outputs"]["guest_tsv"],
        config["outputs"]["hosted_guest_plot"],
        config["outputs"]["hosted_h_eff_plot"],
        config["outputs"]["local_models_tsv"],
        config["outputs"]["global_models_tsv"],
        config["outputs"]["global_fit_coeffs_tsv"],
        config["outputs"]["global_model_summary_tsv"],
        config["outputs"]["h_eff_model_comparison_tsv"],
        config["outputs"]["manuscript_main_plot"],
        config["outputs"]["manuscript_kc_panel_plot"],
        config["outputs"]["manuscript_fig1a_asset"],
        config["outputs"]["diagnostic_fig1a_plot"],
        config["outputs"]["manuscript_fig1b_asset"],
        config["outputs"]["manuscript_fig1c_plot"],
        config["outputs"]["manuscript_fig2b_plot"],
        config["outputs"]["manuscript_fig2c_plot"],
        config["outputs"]["manuscript_fig2e_plot"],
        config["outputs"]["manuscript_fig3d_plot"],
        config["outputs"]["manuscript_fig4_bc_plot"],
        config["outputs"]["manuscript_fig4_luzzatti_plot"],
        config["outputs"]["manuscript_fig4d_plot"],
        config["outputs"]["diagnostic_local_c_plot"],
        config["outputs"]["diagnostic_local_c_by_lipid_plot"],
        config["outputs"]["diagnostic_local_h_eff_plot"],
        config["outputs"]["diagnostic_local_c_guest_plot"],
        config["outputs"]["diagnostic_global_c_plot"],
        config["outputs"]["diagnostic_global_h_eff_plot"],
        config["outputs"]["peg_kc_prepared_rowwise_tsv"],
        config["outputs"]["peg_kc_branch_summary_tsv"],
        config["outputs"]["peg_kc_branch_coeffs_tsv"],
        config["outputs"]["peg_kc_branch_predictions_tsv"],
        config["outputs"]["peg_kc_branch_rowwise_tsv"],
        config["outputs"]["peg_kc_percent_diff_tsv"],
        config["outputs"]["peg_kc_branch_ic_plot"],
        config["outputs"]["kc_heff_fit_tsv"],
        config["outputs"]["kc_heff_points_tsv"],
        expand(config["outputs"]["hii_la_transition_kc_tsv_pattern"], branch=config["transition_analysis"]["kc_branches"]),
        expand(config["outputs"]["hii_la_transition_absolute_tsv_pattern"], branch=config["transition_analysis"]["kc_branches"]),
        expand(config["outputs"]["hii_la_transition_pairwise_tsv_pattern"], branch=config["transition_analysis"]["kc_branches"]),
        expand(config["outputs"]["hii_la_transition_profile_tsv_pattern"], branch=config["transition_analysis"]["kc_branches"]),
        expand(config["outputs"]["hii_la_transition_pairwise_plot_pattern"], branch=config["transition_analysis"]["kc_branches"]),
        config["outputs"]["manuscript_fig5_de_plot"],
        config["outputs"]["manuscript_figs5_transition_decomp_plot"],
        config["outputs"]["manuscript_figs3_plot"],
        config["outputs"]["supp_table_s1_tsv"],
        config["outputs"]["supp_table_s1_docx"],
        config["outputs"]["supp_table_s2_tsv"],
        config["outputs"]["supp_table_s2_docx"],
        config["outputs"]["supp_table_s3_tsv"],
        config["outputs"]["supp_table_s3_docx"],
        config["outputs"]["supp_table_s4_tsv"],
        config["outputs"]["supp_table_s4_docx"],
        config["outputs"]["supp_table_s5_tsv"],
        config["outputs"]["supp_table_s5_docx"],
        config["outputs"]["claim_values_json"],
        config["outputs"]["claims_text"],
        config["outputs"]["claims_docx"],
        config["outputs"]["peg_d_spacing_combined_plot"],


rule compute_central_estimates:
    input:
        data_tsv=config["raw_data_tsv"],
        params_yaml=config["params_file"],
    output:
        tsv=config["outputs"]["central_tsv"],
    log:
        "logs/compute_central_estimates.log",
    conda:
        ANALYSIS_ENV
    shell:
        "MPLCONFIGDIR=.snakemake/mplconfig "
        "python workflow/scripts/calc_total_curvature.py "
        "--input {input.data_tsv} "
        "--params {input.params_yaml} "
        "--output {output.tsv} "
        "> {log} 2>&1"


rule plot_pure_lipids:
    input:
        tsv=config["outputs"]["central_tsv"],
    output:
        pdf=config["outputs"]["pure_lipids_plot"],
    params:
        temperature=config["plotting"]["pure_lipids_temperature_c"],
    log:
        "logs/plot_pure_lipids.log",
    conda:
        ANALYSIS_ENV
    shell:
        "MPLCONFIGDIR=.snakemake/mplconfig "
        "python workflow/scripts/plot_pure_lipids.py "
        "--input {input.tsv} "
        "--output {output.pdf} "
        "--temperature {params.temperature} "
        "> {log} 2>&1"


rule plot_dope_host_samples:
    input:
        tsv=config["outputs"]["central_tsv"],
    output:
        pdf=config["outputs"]["dope_host_plot"],
    params:
        temperature=config["host_regression"]["temperature_c"],
        host_samples=" ".join(config["host_regression"]["host_sample_ids"]),
    log:
        "logs/plot_dope_host_samples.log",
    conda:
        ANALYSIS_ENV
    shell:
        "MPLCONFIGDIR=.snakemake/mplconfig "
        "python workflow/scripts/plot_dope_host_samples.py "
        "--input {input.tsv} "
        "--output {output.pdf} "
        "--temperature {params.temperature} "
        "--host-samples {params.host_samples} "
        "> {log} 2>&1"
