ANALYSIS_ENV = "../envs/analysis.yaml"


rule fit_local_and_global_models:
    input:
        central_tsv=config["outputs"]["central_tsv"],
        guest_tsv=config["outputs"]["guest_tsv"],
    output:
        local_tsv=config["outputs"]["local_models_tsv"],
        global_tsv=config["outputs"]["global_models_tsv"],
        coeffs_tsv=config["outputs"]["global_fit_coeffs_tsv"],
        summary_tsv=config["outputs"]["global_model_summary_tsv"],
    log:
        "logs/fit_local_and_global_models.log",
    conda:
        ANALYSIS_ENV
    shell:
        "python workflow/scripts/fit_manuscript_models.py "
        "--central {input.central_tsv} "
        "--guest {input.guest_tsv} "
        "--local-output {output.local_tsv} "
        "--global-output {output.global_tsv} "
        "--coeff-output {output.coeffs_tsv} "
        "--summary-output {output.summary_tsv} "
        "> {log} 2>&1"


rule plot_manuscript_figure:
    input:
        local_tsv=config["outputs"]["local_models_tsv"],
        global_tsv=config["outputs"]["global_models_tsv"],
    output:
        pdf=config["outputs"]["manuscript_main_plot"],
    log:
        "logs/plot_manuscript_figure.log",
    conda:
        ANALYSIS_ENV
    shell:
        "MPLCONFIGDIR=.snakemake/mplconfig "
        "python workflow/scripts/plot_manuscript_figure.py "
        "--local-models {input.local_tsv} "
        "--global-models {input.global_tsv} "
        "--output {output.pdf} "
        "> {log} 2>&1"


rule plot_manuscript_diagnostics:
    input:
        central_tsv=config["outputs"]["central_tsv"],
        guest_tsv=config["outputs"]["guest_tsv"],
        local_tsv=config["outputs"]["local_models_tsv"],
        coeffs_tsv=config["outputs"]["global_fit_coeffs_tsv"],
    output:
        local_c_pdf=config["outputs"]["diagnostic_local_c_plot"],
        local_h_eff_pdf=config["outputs"]["diagnostic_local_h_eff_plot"],
        local_c_guest_pdf=config["outputs"]["diagnostic_local_c_guest_plot"],
        global_c_pdf=config["outputs"]["diagnostic_global_c_plot"],
        global_h_eff_pdf=config["outputs"]["diagnostic_global_h_eff_plot"],
    log:
        "logs/plot_manuscript_diagnostics.log",
    conda:
        ANALYSIS_ENV
    shell:
        "MPLCONFIGDIR=.snakemake/mplconfig "
        "python workflow/scripts/plot_manuscript_diagnostics.py "
        "--central {input.central_tsv} "
        "--guest {input.guest_tsv} "
        "--local-models {input.local_tsv} "
        "--global-coeffs {input.coeffs_tsv} "
        "--local-c-output {output.local_c_pdf} "
        "--local-h-eff-output {output.local_h_eff_pdf} "
        "--local-c-guest-output {output.local_c_guest_pdf} "
        "--global-c-output {output.global_c_pdf} "
        "--global-h-eff-output {output.global_h_eff_pdf} "
        "> {log} 2>&1"


rule plot_diagnostic_local_c_by_lipid:
    input:
        central_tsv=config["outputs"]["central_tsv"],
    output:
        pdf=config["outputs"]["diagnostic_local_c_by_lipid_plot"],
    log:
        "logs/plot_diagnostic_local_c_by_lipid.log",
    conda:
        ANALYSIS_ENV
    shell:
        "MPLCONFIGDIR=.snakemake/mplconfig "
        "python workflow/scripts/plot_diagnostic_local_c_by_lipid.py "
        "--central {input.central_tsv} "
        "--output {output.pdf} "
        "> {log} 2>&1"


rule summarize_h_eff_model_comparison:
    input:
        summary_tsv=config["outputs"]["global_model_summary_tsv"],
    output:
        tsv=config["outputs"]["h_eff_model_comparison_tsv"],
    log:
        "logs/summarize_h_eff_model_comparison.log",
    conda:
        ANALYSIS_ENV
    shell:
        "python workflow/scripts/summarize_h_eff_model_comparison.py "
        "--summary {input.summary_tsv} "
        "--output {output.tsv} "
        "> {log} 2>&1"
