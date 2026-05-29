ANALYSIS_ENV = "../envs/analysis.yaml"


rule analyze_hii_la_transition:
    input:
        central_tsv=config["outputs"]["central_tsv"],
        global_models_tsv=config["outputs"]["global_models_tsv"],
        kc_branch_predictions_tsv=config["outputs"]["peg_kc_branch_predictions_tsv"],
        transition_tsv=config["transition_data_tsv"],
    output:
        kc_tsv=config["outputs"]["hii_la_transition_kc_tsv_pattern"],
        absolute_tsv=config["outputs"]["hii_la_transition_absolute_tsv_pattern"],
        pairwise_tsv=config["outputs"]["hii_la_transition_pairwise_tsv_pattern"],
    params:
        temperature=config["transition_analysis"]["temperature_c"],
        relaxed_ts_threshold=config["transition_analysis"]["relaxed_ts_threshold"],
        kc_sem_branch=lambda wc: wc.branch,
        sweep_min=config["transition_analysis"]["sweep_min"],
        sweep_max=config["transition_analysis"]["sweep_max"],
        sweep_points=config["transition_analysis"]["sweep_points"],
        n_draws=config["transition_analysis"]["n_draws"],
        seed=config["transition_analysis"]["seed"],
    wildcard_constraints:
        branch="shared_fraction_pressure_fraction",
    log:
        "logs/analyze_hii_la_transition_{branch}.log",
    conda:
        ANALYSIS_ENV
    shell:
        "python workflow/scripts/analyze_hii_la_transition.py "
        "--central {input.central_tsv} "
        "--global-models {input.global_models_tsv} "
        "--kc-branches {input.kc_branch_predictions_tsv} "
        "--transitions {input.transition_tsv} "
        "--kc-output {output.kc_tsv} "
        "--absolute-output {output.absolute_tsv} "
        "--pairwise-output {output.pairwise_tsv} "
        "--temperature {params.temperature} "
        "--relaxed-ts-threshold {params.relaxed_ts_threshold} "
        "--kc-branch-label {wildcards.branch} "
        "--kc-sem-branch-label {params.kc_sem_branch} "
        "--sweep-min {params.sweep_min} "
        "--sweep-max {params.sweep_max} "
        "--sweep-points {params.sweep_points} "
        "--n-draws {params.n_draws} "
        "--seed {params.seed} "
        "> {log} 2>&1"


rule analyze_hii_la_transition_profile:
    input:
        central_tsv=config["outputs"]["central_tsv"],
        global_models_tsv=config["outputs"]["global_models_tsv"],
        kc_branch_predictions_tsv=config["outputs"]["peg_kc_branch_predictions_tsv"],
        transition_tsv=config["transition_data_tsv"],
    output:
        profile_tsv=config["outputs"]["hii_la_transition_profile_tsv_pattern"],
    params:
        temperature=config["transition_analysis"]["temperature_c"],
        relaxed_ts_threshold=config["transition_analysis"]["relaxed_ts_threshold"],
        kc_sem_branch=lambda wc: wc.branch,
        sweep_min=config["transition_analysis"]["sweep_min"],
        sweep_max=config["transition_analysis"]["sweep_max"],
        sweep_points=config["transition_analysis"]["sweep_points"],
        n_draws=config["transition_analysis"]["n_draws"],
        seed=config["transition_analysis"]["seed"],
        profile_pressure_min=config["transition_analysis"]["profile_pressure_min"],
        profile_pressure_max=config["transition_analysis"]["profile_pressure_max"],
        profile_pressure_step=config["transition_analysis"]["profile_pressure_step"],
    wildcard_constraints:
        branch="shared_fraction_pressure_fraction",
    log:
        "logs/analyze_hii_la_transition_profile_{branch}.log",
    conda:
        ANALYSIS_ENV
    shell:
        "python workflow/scripts/analyze_hii_la_transition_profile.py "
        "--central {input.central_tsv} "
        "--global-models {input.global_models_tsv} "
        "--kc-branches {input.kc_branch_predictions_tsv} "
        "--transitions {input.transition_tsv} "
        "--profile-output {output.profile_tsv} "
        "--temperature {params.temperature} "
        "--relaxed-ts-threshold {params.relaxed_ts_threshold} "
        "--kc-branch-label {wildcards.branch} "
        "--kc-sem-branch-label {params.kc_sem_branch} "
        "--sweep-min {params.sweep_min} "
        "--sweep-max {params.sweep_max} "
        "--sweep-points {params.sweep_points} "
        "--n-draws {params.n_draws} "
        "--seed {params.seed} "
        "--profile-pressure-min {params.profile_pressure_min} "
        "--profile-pressure-max {params.profile_pressure_max} "
        "--profile-pressure-step {params.profile_pressure_step} "
        "> {log} 2>&1"


rule plot_hii_la_transition_pairwise:
    input:
        tsv=config["outputs"]["hii_la_transition_pairwise_tsv_pattern"],
        percent_diff_tsv=config["outputs"]["peg_kc_percent_diff_tsv"],
    output:
        pdf=config["outputs"]["hii_la_transition_pairwise_plot_pattern"],
    wildcard_constraints:
        branch="shared_fraction_pressure_fraction",
    log:
        "logs/plot_hii_la_transition_pairwise_{branch}.log",
    conda:
        ANALYSIS_ENV
    shell:
        "MPLCONFIGDIR=.snakemake/mplconfig "
        "python workflow/scripts/plot_hii_la_transition_pairwise.py "
        "--input {input.tsv} "
        "--percent-diff {input.percent_diff_tsv} "
        "--branch {wildcards.branch} "
        "--output {output.pdf} "
        "> {log} 2>&1"


rule plot_manuscript_fig5_de:
    input:
        tsv=config["outputs"]["hii_la_transition_pairwise_tsv_pattern"].format(
            branch=config["transition_analysis"]["manuscript_branch"]
        ),
        percent_diff_tsv=config["outputs"]["peg_kc_percent_diff_tsv"],
        predictions_tsv=config["outputs"]["peg_kc_branch_predictions_tsv"],
    output:
        pdf=config["outputs"]["manuscript_fig5_de_plot"],
    params:
        branch=config["transition_analysis"]["manuscript_branch"],
        sweep_value=config["transition_analysis"]["manuscript_sweep_value"],
    log:
        "logs/plot_manuscript_fig5_de.log",
    conda:
        ANALYSIS_ENV
    shell:
        "MPLCONFIGDIR=.snakemake/mplconfig "
        "python workflow/scripts/plot_manuscript_fig5_de.py "
        "--input {input.tsv} "
        "--percent-diff {input.percent_diff_tsv} "
        "--predictions {input.predictions_tsv} "
        "--branch {params.branch} "
        "--sweep-value {params.sweep_value} "
        "--output {output.pdf} "
        "> {log} 2>&1"


rule plot_manuscript_figs5_transition_decomp:
    input:
        profile_tsv=config["outputs"]["hii_la_transition_profile_tsv_pattern"].format(
            branch=config["transition_analysis"]["manuscript_branch"]
        ),
        absolute_tsv=config["outputs"]["hii_la_transition_absolute_tsv_pattern"].format(
            branch=config["transition_analysis"]["manuscript_branch"]
        ),
        pairwise_tsv=config["outputs"]["hii_la_transition_pairwise_tsv_pattern"].format(
            branch=config["transition_analysis"]["manuscript_branch"]
        ),
        percent_diff_tsv=config["outputs"]["peg_kc_percent_diff_tsv"],
        central_tsv=config["outputs"]["central_tsv"],
        global_predictions_tsv=config["outputs"]["global_models_tsv"],
    output:
        pdf=config["outputs"]["manuscript_figs5_transition_decomp_plot"],
    params:
        branch=config["transition_analysis"]["manuscript_branch"],
    log:
        "logs/plot_manuscript_figs5_transition_decomp.log",
    conda:
        ANALYSIS_ENV
    shell:
        "MPLCONFIGDIR=.snakemake/mplconfig "
        "python workflow/scripts/plot_manuscript_figs5_transition_decomp.py "
        "--central {input.central_tsv} "
        "--profile {input.profile_tsv} "
        "--absolute {input.absolute_tsv} "
        "--pairwise {input.pairwise_tsv} "
        "--percent-diff {input.percent_diff_tsv} "
        "--global-predictions {input.global_predictions_tsv} "
        "--branch {params.branch} "
        "--output {output.pdf} "
        "> {log} 2>&1"
