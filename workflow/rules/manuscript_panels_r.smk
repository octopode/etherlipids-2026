R_FIG_ENV = "../envs/r-figures.yaml"
ANALYSIS_ENV = "../envs/analysis.yaml"


rule sanitize_manuscript_fig1b_tree:
    input:
        tree="data/raw/metaanalysis/tree_nometamdiscoba.nwk",
        matches="data/raw/metaanalysis/matches.tsv",
        taxa="data/raw/metaanalysis/euk_taxa.txt",
        script="workflow/scripts/sanitize_euk_tree.py",
    output:
        tree="data/processed/metaanalysis/euk_tree_sanitized.nwk",
    log:
        "logs/sanitize_manuscript_fig1b_tree.log",
    shell:
        "python {input.script:q} "
        "--input {input.tree:q} "
        "--matches {input.matches:q} "
        "--taxa {input.taxa:q} "
        "--output {output.tree:q} "
        "> {log:q} 2>&1"


rule plot_manuscript_fig1a_r:
    input:
        script="workflow/scripts/r/plot_manuscript_fig1a_tree.R",
        helpers="workflow/scripts/r/plot_helpers.R",
        tree="data/raw/metaanalysis/gtdb_all_families_tree_class_labeled.nwk",
        phylum="data/raw/metaanalysis/gtdb_collapsed_classes_phylum_ladderized.tsv",
        annot="data/raw/metaanalysis/gtdb_all_classes_itol_binary.txt",
    output:
        pdf=config["outputs"]["manuscript_fig1a_asset"],
    log:
        "logs/plot_manuscript_fig1a_r.log",
    params:
        entry_script="workflow/scripts/r/plot_manuscript_fig1a_tree.R",
        variant="main",
    conda:
        R_FIG_ENV
    shell:
        "SMK_LOG_1={log:q} "
        "SMK_INPUT_tree={input.tree:q} "
        "SMK_INPUT_phylum={input.phylum:q} "
        "SMK_INPUT_annot={input.annot:q} "
        "SMK_OUTPUT_pdf={output.pdf:q} "
        "SMK_PARAM_entry_script={params.entry_script:q} "
        "SMK_PARAM_variant={params.variant:q} "
        "\"$CONDA_PREFIX/bin/Rscript\" --vanilla workflow/scripts/run_r_entrypoint.R"


rule plot_fig1a_scratch_r:
    input:
        script="workflow/scripts/r/plot_manuscript_fig1a_tree.R",
        helpers="workflow/scripts/r/plot_helpers.R",
        tree="data/raw/metaanalysis/gtdb_all_families_tree_class_labeled.nwk",
        phylum="data/raw/metaanalysis/gtdb_collapsed_classes_phylum_ladderized.tsv",
        annot="data/raw/metaanalysis/gtdb_all_classes_itol_binary.txt",
    output:
        pdf=config["outputs"]["diagnostic_fig1a_plot"],
    log:
        "logs/plot_fig1a_scratch_r.log",
    params:
        entry_script="workflow/scripts/r/plot_manuscript_fig1a_tree.R",
        variant="scratch",
    conda:
        R_FIG_ENV
    shell:
        "SMK_LOG_1={log:q} "
        "SMK_INPUT_tree={input.tree:q} "
        "SMK_INPUT_phylum={input.phylum:q} "
        "SMK_INPUT_annot={input.annot:q} "
        "SMK_OUTPUT_pdf={output.pdf:q} "
        "SMK_PARAM_entry_script={params.entry_script:q} "
        "SMK_PARAM_variant={params.variant:q} "
        "\"$CONDA_PREFIX/bin/Rscript\" --vanilla workflow/scripts/run_r_entrypoint.R"


rule plot_manuscript_fig1b_r:
    input:
        script="workflow/scripts/r/plot_manuscript_fig1b_tree.R",
        helpers="workflow/scripts/r/plot_helpers.R",
        tree="data/processed/metaanalysis/euk_tree_sanitized.nwk",
    output:
        pdf=config["outputs"]["manuscript_fig1b_asset"],
    log:
        "logs/plot_manuscript_fig1b_r.log",
    params:
        entry_script="workflow/scripts/r/plot_manuscript_fig1b_tree.R",
    conda:
        R_FIG_ENV
    shell:
        "SMK_LOG_1={log:q} "
        "SMK_INPUT_tree={input.tree:q} "
        "SMK_OUTPUT_pdf={output.pdf:q} "
        "SMK_PARAM_entry_script={params.entry_script:q} "
        "\"$CONDA_PREFIX/bin/Rscript\" --vanilla workflow/scripts/run_r_entrypoint.R"


rule plot_manuscript_fig1c_r:
    input:
        "workflow/scripts/r/arrg_fig1.R",
        "workflow/scripts/r/misc_helpers.R",
        "data/processed/tidydata/pcpethers.csv",
        "data/cache/gsheets/metadata.csv",
    output:
        pdf=config["outputs"]["manuscript_fig1c_plot"],
    log:
        "logs/plot_manuscript_fig1c_r.log",
    params:
        entry_script="workflow/scripts/r/arrg_fig1.R",
    conda:
        R_FIG_ENV
    shell:
        "SMK_LOG_1={log:q} "
        "SMK_OUTPUT_pdf={output.pdf:q} "
        "SMK_PARAM_entry_script={params.entry_script:q} "
        "\"$CONDA_PREFIX/bin/Rscript\" --vanilla workflow/scripts/run_r_entrypoint.R"


rule plot_manuscript_fig2c_r:
    input:
        "workflow/scripts/r/plot_manuscript_fig2c_fusion.R",
        "workflow/scripts/r/plot_helpers.R",
        "data/processed/tidydata/ethers_POPE_SOPE_37C_fusion_rates_precut_timeresolved_prescaled_c_only_postfit_transnorm_050s_nonlinear_Ak.csv",
    output:
        pdf=config["outputs"]["manuscript_fig2c_plot"],
    log:
        "logs/plot_manuscript_fig2c_r.log",
    params:
        entry_script="workflow/scripts/r/plot_manuscript_fig2c_fusion.R",
    conda:
        R_FIG_ENV
    shell:
        "SMK_LOG_1={log:q} "
        "SMK_OUTPUT_pdf={output.pdf:q} "
        "SMK_PARAM_entry_script={params.entry_script:q} "
        "\"$CONDA_PREFIX/bin/Rscript\" --vanilla workflow/scripts/run_r_entrypoint.R"


rule plot_manuscript_fig2b_r:
    input:
        fit_params="data/processed/tidydata/fusion_variants/precut_timeresolved_prescaled_c_only_postfit_transnorm/fit_param_points.tsv",
        cut1="data/raw/fusion/precut_POPE-DAG-AEG-DEG_SOPE-DEG/POPE-DAG_cut.csv",
        cut2="data/raw/fusion/precut_POPE-DAG-AEG-DEG_SOPE-DEG/POPE-AEG_cut.csv",
        cut3="data/raw/fusion/precut_POPE-DAG-AEG-DEG_SOPE-DEG/POPE-DEG_cut.csv",
        cut4="data/raw/fusion/precut_POPE-DAG-AEG-DEG_SOPE-DEG/SOPE-APG_cut.csv",
        cut5="data/raw/fusion/precut_POPE-DAG-AEG-DEG_SOPE-DEG/xPE_cut.csv",
        cut6="data/raw/fusion/precut_POPE-DAG_SOPE-DAG/POPE-DAG_cut.csv",
        cut7="data/raw/fusion/precut_POPE-DAG_SOPE-DAG/SOPE-DAG_cut.csv",
        script="workflow/scripts/r/plot_manuscript_fig2b_fusion.R",
        helpers="workflow/scripts/r/plot_helpers.R",
    output:
        pdf=config["outputs"]["manuscript_fig2b_plot"],
    log:
        "logs/plot_manuscript_fig2b_r.log",
    params:
        entry_script="workflow/scripts/r/plot_manuscript_fig2b_fusion.R",
        fusion_dir="data/raw/fusion",
    conda:
        R_FIG_ENV
    shell:
        "SMK_LOG_1={log:q} "
        "SMK_OUTPUT_pdf={output.pdf:q} "
        "SMK_PARAM_fusion_dir={params.fusion_dir:q} "
        "SMK_PARAM_entry_script={params.entry_script:q} "
        "\"$CONDA_PREFIX/bin/Rscript\" --vanilla workflow/scripts/run_r_entrypoint.R"


rule plot_manuscript_fig2e_r:
    input:
        "workflow/scripts/r/plot_manuscript_fig2e_phase_diagram.R",
        "workflow/scripts/r/prep_phases.R",
        "workflow/scripts/r/plot_helpers.R",
        "data/processed/tidydata/peaks_fit.tsv",
    output:
        pdf=config["outputs"]["manuscript_fig2e_plot"],
    log:
        "logs/plot_manuscript_fig2e_r.log",
    params:
        entry_script="workflow/scripts/r/plot_manuscript_fig2e_phase_diagram.R",
    conda:
        R_FIG_ENV
    shell:
        "SMK_LOG_1={log:q} "
        "SMK_OUTPUT_pdf={output.pdf:q} "
        "SMK_PARAM_entry_script={params.entry_script:q} "
        "\"$CONDA_PREFIX/bin/Rscript\" --vanilla workflow/scripts/run_r_entrypoint.R"


rule plot_manuscript_fig3d_r:
    input:
        "workflow/scripts/r/plot_manuscript_fig3d_dsc.R",
        "workflow/scripts/r/dsc.R",
        "workflow/scripts/r/plot_helpers.R",
        expand("data/raw/dsc/{fname}", fname=[
            "POPE-AEG_20250511.txt",
            "POPE-DAG_20250509.txt",
            "POPE-DAG_20250511.txt",
            "POPE-DEG_20250512.txt",
            "POPE-DEG_20250513.txt",
            "SOPE-APG_20250514.txt",
            "SOPE-DAG_20250511.txt",
        ]),
    output:
        pdf=config["outputs"]["manuscript_fig3d_plot"],
    log:
        "logs/plot_manuscript_fig3d_r.log",
    params:
        entry_script="workflow/scripts/r/plot_manuscript_fig3d_dsc.R",
        dsc_dir="data/raw/dsc",
    conda:
        R_FIG_ENV
    shell:
        "SMK_LOG_1={log:q} "
        "SMK_OUTPUT_pdf={output.pdf:q} "
        "SMK_PARAM_entry_script={params.entry_script:q} "
        "SMK_PARAM_dsc_dir={params.dsc_dir:q} "
        "\"$CONDA_PREFIX/bin/Rscript\" --vanilla workflow/scripts/run_r_entrypoint.R"


rule plot_manuscript_figs3_r:
    input:
        "workflow/scripts/r/arrg_figS3.R",
        "workflow/scripts/r/hpfs.R",
        "data/processed/tidydata/hpfs-smooth/pslice_grid_series_gam_aic_20260410d.tsv",
        "data/processed/tidydata/hpfs-smooth/surface_residuals_gam_20260409f.tsv",
        "data/cache/gsheets/metadata.csv",
    output:
        pdf=config["outputs"]["manuscript_figs3_plot"],
    log:
        "logs/plot_manuscript_figs3_r.log",
    params:
        entry_script="workflow/scripts/r/arrg_figS3.R",
    conda:
        R_FIG_ENV
    shell:
        "SMK_LOG_1={log:q} "
        "SMK_OUTPUT_pdf={output.pdf:q} "
        "SMK_PARAM_entry_script={params.entry_script:q} "
        "\"$CONDA_PREFIX/bin/Rscript\" --vanilla workflow/scripts/run_r_entrypoint.R"


rule plot_manuscript_fig4_md_r:
    input:
        "workflow/scripts/r/arrg_fig5.R",
        "workflow/scripts/r/plot_md.R",
        "data/processed/tidydata/md_locs.csv",
    output:
        pdf=config["outputs"]["manuscript_fig4_bc_plot"],
        luzzatti=config["outputs"]["manuscript_fig4_luzzatti_plot"],
    log:
        "logs/plot_manuscript_fig4_md_r.log",
    params:
        entry_script="workflow/scripts/r/arrg_fig5.R",
    conda:
        R_FIG_ENV
    shell:
        "SMK_LOG_1={log:q} "
        "SMK_OUTPUT_pdf={output.pdf:q} "
        "SMK_OUTPUT_luzzatti={output.luzzatti:q} "
        "SMK_PARAM_entry_script={params.entry_script:q} "
        "\"$CONDA_PREFIX/bin/Rscript\" --vanilla workflow/scripts/run_r_entrypoint.R"


rule plot_manuscript_fig4d_r:
    input:
        "workflow/scripts/r/plot_manuscript_fig4d_hpfs.R",
        "workflow/scripts/r/hpfs.R",
        "workflow/scripts/r/plot_helpers.R",
        "data/processed/tidydata/hpfs-smooth/pslice_grid_series_gam_aic_20260410d.tsv",
        "data/processed/tidydata/hpfs-smooth/surface_residuals_gam_20260409f.tsv",
        "data/cache/gsheets/metadata.csv",
    output:
        pdf=config["outputs"]["manuscript_fig4d_plot"],
    log:
        "logs/plot_manuscript_fig4d_r.log",
    params:
        entry_script="workflow/scripts/r/plot_manuscript_fig4d_hpfs.R",
    conda:
        R_FIG_ENV
    shell:
        "SMK_LOG_1={log:q} "
        "SMK_OUTPUT_pdf={output.pdf:q} "
        "SMK_PARAM_entry_script={params.entry_script:q} "
        "\"$CONDA_PREFIX/bin/Rscript\" --vanilla workflow/scripts/run_r_entrypoint.R"
