ANALYSIS_ENV = "../envs/analysis.yaml"


rule fit_dope_host_regression:
    input:
        tsv=config["outputs"]["central_tsv"],
    output:
        tsv=config["outputs"]["host_regression_tsv"],
    params:
        temperature=config["host_regression"]["temperature_c"],
        host_samples=" ".join(config["host_regression"]["host_sample_ids"]),
    log:
        "logs/fit_dope_host_regression.log",
    conda:
        ANALYSIS_ENV
    shell:
        "python workflow/scripts/fit_host_regression.py "
        "--input {input.tsv} "
        "--output {output.tsv} "
        "--temperature {params.temperature} "
        "--host-samples {params.host_samples} "
        "> {log} 2>&1"


rule compute_guest_curvatures:
    input:
        central_tsv=config["outputs"]["central_tsv"],
        host_tsv=config["outputs"]["host_regression_tsv"],
    output:
        tsv=config["outputs"]["guest_tsv"],
    params:
        temperature=config["host_regression"]["temperature_c"],
    log:
        "logs/compute_guest_curvatures.log",
    conda:
        ANALYSIS_ENV
    shell:
        "python workflow/scripts/calc_guest_curvature.py "
        "--input {input.central_tsv} "
        "--host-regression {input.host_tsv} "
        "--output {output.tsv} "
        "--temperature {params.temperature} "
        "> {log} 2>&1"


rule plot_hosted_guest_curvatures:
    input:
        tsv=config["outputs"]["guest_tsv"],
    output:
        pdf=config["outputs"]["hosted_guest_plot"],
    params:
        temperature=config["host_regression"]["temperature_c"],
    log:
        "logs/plot_hosted_guest_curvatures.log",
    conda:
        ANALYSIS_ENV
    shell:
        "MPLCONFIGDIR=.snakemake/mplconfig "
        "python workflow/scripts/plot_hosted_guest_curvatures.py "
        "--input {input.tsv} "
        "--output {output.pdf} "
        "--temperature {params.temperature} "
        "> {log} 2>&1"
