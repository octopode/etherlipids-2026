R_FIG_ENV = "../envs/r-figures.yaml"


rule build_peaks_fit_r:
    input:
        script="workflow/scripts/r/build_peaks_fit.R",
        metadata="data/cache/gsheets/metadata.csv",
        profiles_dir="data/raw/profiles",
    output:
        tsv="data/processed/tidydata/peaks_fit.tsv",
    log:
        "logs/build_peaks_fit_r.log",
    conda:
        R_FIG_ENV
    shell:
        "SMK_INPUT_metadata={input.metadata:q} "
        "SMK_INPUT_profiles_dir={input.profiles_dir:q} "
        "SMK_OUTPUT_tsv={output.tsv:q} "
        "SMK_LOG_1={log:q} "
        "\"$CONDA_PREFIX/bin/Rscript\" --vanilla {input.script:q}"


rule build_qvals_hii_purewater_r:
    input:
        script="workflow/scripts/r/build_qvals_hii_purewater.R",
        peaks_fit="data/processed/tidydata/peaks_fit.tsv",
    output:
        tsv="data/processed/tidydata/qvals_hii_purewater.tsv",
    log:
        "logs/build_qvals_hii_purewater_r.log",
    conda:
        R_FIG_ENV
    shell:
        "SMK_INPUT_peaks_fit={input.peaks_fit:q} "
        "SMK_OUTPUT_tsv={output.tsv:q} "
        "SMK_LOG_1={log:q} "
        "\"$CONDA_PREFIX/bin/Rscript\" --vanilla {input.script:q}"


rule build_qvals_hii_peg_r:
    input:
        script="workflow/scripts/r/build_qvals_hii_peg.R",
        metadata="data/cache/gsheets/metadata.csv",
        profiles_dir="data/raw/profiles",
        osmolality="data/raw/osmolality.tsv",
    output:
        tsv="data/processed/tidydata/qvals_hii_peg.tsv",
    log:
        "logs/build_qvals_hii_peg_r.log",
    conda:
        R_FIG_ENV
    shell:
        "SMK_INPUT_metadata={input.metadata:q} "
        "SMK_INPUT_profiles_dir={input.profiles_dir:q} "
        "SMK_INPUT_osmolality={input.osmolality:q} "
        "SMK_OUTPUT_tsv={output.tsv:q} "
        "SMK_LOG_1={log:q} "
        "\"$CONDA_PREFIX/bin/Rscript\" --vanilla {input.script:q}"


rule build_hii_la_presstrans_r:
    input:
        script="workflow/scripts/r/build_hii_la_presstrans.R",
        peaks_fit="data/processed/tidydata/peaks_fit.tsv",
    output:
        tsv="data/processed/tidydata/hii-la_presstrans.tsv",
    log:
        "logs/build_hii_la_presstrans_r.log",
    conda:
        R_FIG_ENV
    shell:
        "SMK_INPUT_peaks_fit={input.peaks_fit:q} "
        "SMK_OUTPUT_tsv={output.tsv:q} "
        "SMK_LOG_1={log:q} "
        "\"$CONDA_PREFIX/bin/Rscript\" --vanilla {input.script:q}"
