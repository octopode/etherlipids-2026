ANALYSIS_ENV = "../envs/analysis.yaml"


rule build_supp_table_s1:
    input:
        summary_tsv="results/tables/sensitivity/sensitivity_oat_summary.tsv",
        sensitivity_yaml=config["sensitivity_params_file"],
    output:
        tsv=config["outputs"]["supp_table_s1_tsv"],
        docx=config["outputs"]["supp_table_s1_docx"],
    log:
        "logs/build_supp_table_s1.log",
    conda:
        ANALYSIS_ENV
    shell:
        "python workflow/scripts/build_supp_table_s1.py "
        "--summary {input.summary_tsv} "
        "--sensitivity-config {input.sensitivity_yaml} "
        "--tsv-output {output.tsv} "
        "--docx-output {output.docx} "
        "> {log} 2>&1"


rule build_supp_table_s2:
    input:
        summary_tsv="results/tables/sensitivity/sensitivity_tier2_summary.tsv",
        sensitivity_yaml=config["sensitivity_params_file"],
    output:
        tsv=config["outputs"]["supp_table_s2_tsv"],
        docx=config["outputs"]["supp_table_s2_docx"],
    log:
        "logs/build_supp_table_s2.log",
    conda:
        ANALYSIS_ENV
    shell:
        "python workflow/scripts/build_supp_table_s2_sensitivity.py "
        "--summary {input.summary_tsv} "
        "--sensitivity-config {input.sensitivity_yaml} "
        "--tsv-output {output.tsv} "
        "--docx-output {output.docx} "
        "> {log} 2>&1"


rule build_supp_table_s3:
    input:
        coeffs_tsv=config["outputs"]["global_fit_coeffs_tsv"],
        predictions_tsv=config["outputs"]["global_models_tsv"],
        local_tsv=config["outputs"]["local_models_tsv"],
        summary_tsv=config["outputs"]["global_model_summary_tsv"],
    output:
        tsv=config["outputs"]["supp_table_s3_tsv"],
        docx=config["outputs"]["supp_table_s3_docx"],
    log:
        "logs/build_supp_table_s3.log",
    conda:
        ANALYSIS_ENV
    shell:
        "python workflow/scripts/build_supp_table_s2.py "
        "--coeffs {input.coeffs_tsv} "
        "--predictions {input.predictions_tsv} "
        "--local-models {input.local_tsv} "
        "--summary {input.summary_tsv} "
        "--tsv-output {output.tsv} "
        "--docx-output {output.docx} "
        "> {log} 2>&1"


rule build_supp_table_s4:
    input:
        local_tsv=config["outputs"]["local_models_tsv"],
        global_tsv=config["outputs"]["global_models_tsv"],
        kc_tsv=config["outputs"]["peg_kc_branch_predictions_tsv"],
    output:
        tsv=config["outputs"]["supp_table_s4_tsv"],
        docx=config["outputs"]["supp_table_s4_docx"],
    log:
        "logs/build_supp_table_s4.log",
    conda:
        ANALYSIS_ENV
    shell:
        "python workflow/scripts/build_supp_table_s3.py "
        "--local-models {input.local_tsv} "
        "--global-models {input.global_tsv} "
        "--kc-branches {input.kc_tsv} "
        "--tsv-output {output.tsv} "
        "--docx-output {output.docx} "
        "> {log} 2>&1"


rule build_supp_table_s5:
    input:
        tcb_tsv="data/raw/tcb_c0_kc_35C.tsv",
        md_locs_csv="data/raw/md_locs_1bar.csv",
        local_tsv=config["outputs"]["local_models_tsv"],
        global_tsv=config["outputs"]["global_models_tsv"],
        kc_tsv=config["outputs"]["peg_kc_branch_predictions_tsv"],
    output:
        tsv=config["outputs"]["supp_table_s5_tsv"],
        docx=config["outputs"]["supp_table_s5_docx"],
    log:
        "logs/build_supp_table_s5.log",
    conda:
        ANALYSIS_ENV
    shell:
        "python workflow/scripts/build_supp_table_s4.py "
        "--tcb {input.tcb_tsv} "
        "--md-locs {input.md_locs_csv} "
        "--local-models {input.local_tsv} "
        "--global-models {input.global_tsv} "
        "--kc-branches {input.kc_tsv} "
        "--tsv-output {output.tsv} "
        "--docx-output {output.docx} "
        "> {log} 2>&1"
