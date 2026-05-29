ANALYSIS_ENV = "../envs/analysis.yaml"


rule build_claim_values:
    input:
        spec=config["claims_spec_file"],
        percent_diff_tsv=config["outputs"]["peg_kc_percent_diff_tsv"],
        kc_predictions_tsv=config["outputs"]["peg_kc_branch_predictions_tsv"],
        peg_rowwise_tsv=config["outputs"]["peg_kc_prepared_rowwise_tsv"],
        transition_pairwise_shared_fraction_tsv=config["outputs"]["hii_la_transition_pairwise_tsv_pattern"].format(branch=config["transition_analysis"]["manuscript_branch"]),
        bilayer_csv="data/raw/kcbi_petr.csv",
    output:
        json=config["outputs"]["claim_values_json"],
    log:
        "logs/build_claim_values.log",
    conda:
        ANALYSIS_ENV
    shell:
        "python workflow/scripts/build_claim_values.py "
        "--spec {input.spec} "
        "--percent-diff {input.percent_diff_tsv} "
        "--kc-predictions {input.kc_predictions_tsv} "
        "--peg-rowwise {input.peg_rowwise_tsv} "
        "--transition-pairwise {input.transition_pairwise_shared_fraction_tsv} "
        "--bilayer {input.bilayer_csv} "
        "--output {output.json} "
        "> {log} 2>&1"


rule render_claims:
    input:
        spec=config["claims_spec_file"],
        values_json=config["outputs"]["claim_values_json"],
    output:
        txt=config["outputs"]["claims_text"],
        docx=config["outputs"]["claims_docx"],
    log:
        "logs/render_claims.log",
    conda:
        ANALYSIS_ENV
    shell:
        "python workflow/scripts/render_claims.py "
        "--spec {input.spec} "
        "--values {input.values_json} "
        "--txt-output {output.txt} "
        "--docx-output {output.docx} "
        "> {log} 2>&1"
