ANALYSIS_ENV = "../envs/analysis.yaml"


rule compute_peg_central_estimates:
    input:
        data_tsv=config["peg_data_tsv"],
        params_yaml=config["params_file"],
    output:
        tsv=config["outputs"]["peg_central_tsv"],
    log:
        "logs/compute_peg_central_estimates.log",
    conda:
        ANALYSIS_ENV
    shell:
        "MPLCONFIGDIR=.snakemake/mplconfig "
        "python workflow/scripts/calc_total_curvature.py "
        "--input {input.data_tsv} "
        "--params {input.params_yaml} "
        "--output {output.tsv} "
        "> {log} 2>&1"


rule plot_peg_d_spacing_combined:
    input:
        tsv=config["outputs"]["peg_central_tsv"],
        fit_tsv=config["outputs"]["kc_heff_fit_tsv"],
        points_tsv=config["outputs"]["kc_heff_points_tsv"],
    output:
        pdf=config["outputs"]["peg_d_spacing_combined_plot"],
    params:
        branch=config["peg_analysis"]["primary_branch"],
    log:
        "logs/plot_peg_d_spacing_combined.log",
    conda:
        ANALYSIS_ENV
    shell:
        "MPLCONFIGDIR=.snakemake/mplconfig "
        "python workflow/scripts/plot_peg_d_spacing_combined.py "
        "--input {input.tsv} "
        "--fit {input.fit_tsv} "
        "--points {input.points_tsv} "
        "--branch {params.branch} "
        "--output {output.pdf} "
        "> {log} 2>&1"


rule prepare_peg_kc_rowwise:
    input:
        tsv=config["outputs"]["peg_central_tsv"],
    output:
        rowwise_tsv=config["outputs"]["peg_kc_prepared_rowwise_tsv"],
    params:
        temperature=config["peg_analysis"]["temperature_c"],
    log:
        "logs/prepare_peg_kc_rowwise.log",
    conda:
        ANALYSIS_ENV
    shell:
        "python workflow/scripts/prepare_peg_kc_rowwise.py "
        "--input {input.tsv} "
        "--rowwise-output {output.rowwise_tsv} "
        "--temperature {params.temperature} "
        "> {log} 2>&1"


rule fit_peg_kc_branches:
    input:
        rowwise_tsv=config["outputs"]["peg_kc_prepared_rowwise_tsv"],
    output:
        summary_tsv=config["outputs"]["peg_kc_branch_summary_tsv"],
        coeffs_tsv=config["outputs"]["peg_kc_branch_coeffs_tsv"],
        predictions_tsv=config["outputs"]["peg_kc_branch_predictions_tsv"],
        rowwise_tsv=config["outputs"]["peg_kc_branch_rowwise_tsv"],
        percent_diff_tsv=config["outputs"]["peg_kc_percent_diff_tsv"],
    params:
        kbt_temperature=config["peg_analysis"]["kbt_temperature_c"],
    log:
        "logs/fit_peg_kc_branches.log",
    conda:
        ANALYSIS_ENV
    shell:
        "python workflow/scripts/fit_peg_kc_branches.py "
        "--input {input.rowwise_tsv} "
        "--summary-output {output.summary_tsv} "
        "--coeffs-output {output.coeffs_tsv} "
        "--predictions-output {output.predictions_tsv} "
        "--rowwise-output {output.rowwise_tsv} "
        "--percent-diff-output {output.percent_diff_tsv} "
        "--kbt-temperature {params.kbt_temperature} "
        "> {log} 2>&1"


rule plot_peg_kc_branch_ic:
    input:
        summary_tsv=config["outputs"]["peg_kc_branch_summary_tsv"],
    output:
        pdf=config["outputs"]["peg_kc_branch_ic_plot"],
    log:
        "logs/plot_peg_kc_branch_ic.log",
    conda:
        ANALYSIS_ENV
    shell:
        "MPLCONFIGDIR=.snakemake/mplconfig "
        "python workflow/scripts/plot_peg_kc_branch_ic.py "
        "--summary {input.summary_tsv} "
        "--output {output.pdf} "
        "> {log} 2>&1"


rule fit_kc_from_heff:
    input:
        heff_tsv=config["outputs"]["global_models_tsv"],
        kc_tsv=config["outputs"]["peg_kc_branch_predictions_tsv"],
    output:
        fit_tsv=config["outputs"]["kc_heff_fit_tsv"],
        points_tsv=config["outputs"]["kc_heff_points_tsv"],
    params:
        temperature=config["peg_analysis"]["temperature_c"],
    log:
        "logs/fit_kc_from_heff.log",
    conda:
        ANALYSIS_ENV
    shell:
        "python workflow/scripts/fit_kc_from_heff.py "
        "--heff {input.heff_tsv} "
        "--kc {input.kc_tsv} "
        "--fit-output {output.fit_tsv} "
        "--points-output {output.points_tsv} "
        "--temperature {params.temperature} "
        "> {log} 2>&1"


rule plot_peg_kc_panel:
    input:
        predictions_tsv=config["outputs"]["peg_kc_branch_predictions_tsv"],
        bilayer_csv="data/raw/kcbi_petr.csv",
    output:
        pdf=config["outputs"]["manuscript_kc_panel_plot"],
    params:
        branch=config["peg_analysis"]["primary_branch"],
    log:
        "logs/plot_peg_kc_panel.log",
    conda:
        ANALYSIS_ENV
    shell:
        "MPLCONFIGDIR=.snakemake/mplconfig "
        "python workflow/scripts/plot_peg_kc_panel.py "
        "--predictions {input.predictions_tsv} "
        "--bilayer {input.bilayer_csv} "
        "--branch {params.branch} "
        "--output {output.pdf} "
        "> {log} 2>&1"
