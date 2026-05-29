library(here)
library(tidyverse)
library(ggplot2)

source(here("workflow", "scripts", "r", "plot_helpers.R"))

file_out = smk_path("output", "pdf", here("results", "figures", "main", "manuscript_Fig2_B_fusion_traces.pdf"))
fusion_dir = smk_path("params", "fusion_dir", here("data", "raw", "fusion"))
fit_file = smk_path(
  "input",
  "fit_params",
  here(
    "data",
    "processed",
    "tidydata",
    "fusion_variants",
    "precut_timeresolved_prescaled_c_only_postfit_transnorm",
    "fit_param_points.tsv"
  )
)
dir.create(dirname(file_out), recursive = TRUE, showWarnings = FALSE)

lipid_order = c("xPE", "POPE-DAG", "POPE-AEG", "POPE-DEG", "SOPE-APG")
chroma_lipid = c(
  "xPE" = "grey60",
  "POPE-DAG" = chroma_bbone[["DAG"]],
  "POPE-AEG" = chroma_bbone[["AEG"]],
  "POPE-DEG" = chroma_bbone[["DEG"]],
  "SOPE-APG" = chroma_bbone[["APG"]]
)
production_reps = tribble(
  ~session, ~lipid, ~rep,
  "precut_POPE-DAG-AEG-DEG_SOPE-DEG", "xPE", "b",
  "precut_POPE-DAG-AEG-DEG_SOPE-DEG", "POPE-DAG", "c",
  "precut_POPE-DAG-AEG-DEG_SOPE-DEG", "POPE-AEG", "c",
  "precut_POPE-DAG-AEG-DEG_SOPE-DEG", "POPE-DEG", "c",
  "precut_POPE-DAG-AEG-DEG_SOPE-DEG", "SOPE-APG", "c"
)
file_map = tribble(
  ~session, ~lipid, ~relpath,
  "precut_POPE-DAG-AEG-DEG_SOPE-DEG", "xPE", file.path("precut_POPE-DAG-AEG-DEG_SOPE-DEG", "xPE_cut.csv"),
  "precut_POPE-DAG-AEG-DEG_SOPE-DEG", "POPE-DAG", file.path("precut_POPE-DAG-AEG-DEG_SOPE-DEG", "POPE-DAG_cut.csv"),
  "precut_POPE-DAG-AEG-DEG_SOPE-DEG", "POPE-AEG", file.path("precut_POPE-DAG-AEG-DEG_SOPE-DEG", "POPE-AEG_cut.csv"),
  "precut_POPE-DAG-AEG-DEG_SOPE-DEG", "POPE-DEG", file.path("precut_POPE-DAG-AEG-DEG_SOPE-DEG", "POPE-DEG_cut.csv"),
  "precut_POPE-DAG-AEG-DEG_SOPE-DEG", "SOPE-APG", file.path("precut_POPE-DAG-AEG-DEG_SOPE-DEG", "SOPE-APG_cut.csv")
)

read_cut_trace = function(session, lipid, relpath){
  raw = read_csv(file.path(fusion_dir, relpath), show_col_types = FALSE, name_repair = "minimal")
  original_names = names(raw)
  internal_names = c("t", str_c("v", seq_len(ncol(raw) - 1)))
  names(raw) = internal_names

  col_key = tibble(col_id = internal_names[-1], colname = original_names[-1]) %>%
    mutate(
      trace = case_when(
        str_detect(colname, "^C_?\\d|^C\\d") ~ "C",
        str_detect(colname, "^FU_?\\d|^FU\\d") ~ "FU",
        TRUE ~ NA_character_
      )
    ) %>%
    filter(!is.na(trace)) %>%
    group_by(trace) %>%
    mutate(rep = c("a", "b", "c")[row_number()]) %>%
    ungroup()

  raw %>%
    pivot_longer(cols = -t, names_to = "col_id", values_to = "intensity", values_drop_na = TRUE) %>%
    left_join(col_key, by = "col_id") %>%
    filter(!is.na(trace), !is.na(t), !is.na(intensity)) %>%
    transmute(
      session,
      lipid,
      trace,
      rep,
      t = as.numeric(t),
      intensity = as.numeric(intensity)
    )
}

precut_raw = pmap_dfr(file_map, read_cut_trace) %>%
  arrange(session, lipid, trace, rep, t) %>%
  group_by(session, lipid, trace, rep) %>%
  mutate(
    intensity_sm = runmed(
      intensity,
      k = pmax(1, pmin(7, n() - (1 - n() %% 2))),
      endrule = "median"
    ),
    t_adj = t
  ) %>%
  ungroup()

control_trace = precut_raw %>%
  filter(trace == "C") %>%
  group_by(session, lipid, t, t_adj) %>%
  summarise(
    n_rep_ct = sum(is.finite(intensity)),
    intensity_ct = mean(intensity, na.rm = TRUE),
    intensity_ct_sem = sd(intensity, na.rm = TRUE) / sqrt(n_rep_ct),
    intensity_ct_sm = mean(intensity_sm, na.rm = TRUE),
    intensity_ct_sm_sem = sd(intensity_sm, na.rm = TRUE) / sqrt(n_rep_ct),
    .groups = "drop"
  ) %>%
  mutate(
    intensity_ct_sem = replace_na(intensity_ct_sem, 0),
    intensity_ct_sm_sem = replace_na(intensity_ct_sm_sem, 0)
  )

fusion_onset = precut_raw %>%
  filter(trace == "FU") %>%
  group_by(session, lipid, rep) %>%
  filter(t == min(t, na.rm = TRUE)) %>%
  slice(1) %>%
  ungroup() %>%
  transmute(
    session,
    lipid,
    rep,
    intensity_0 = intensity,
    intensity_0_sm = intensity_sm
  )

control_trace_onset = control_trace %>%
  group_by(session, lipid) %>%
  filter(t == min(t, na.rm = TRUE)) %>%
  slice(1) %>%
  ungroup() %>%
  transmute(
    session,
    lipid,
    intensity_ct_0 = intensity_ct,
    intensity_ct_0_sem = intensity_ct_sem,
    intensity_ct_0_sm = intensity_ct_sm,
    intensity_ct_0_sm_sem = intensity_ct_sm_sem
  )

fusion_pct = precut_raw %>%
  filter(trace == "FU") %>%
  left_join(control_trace, by = c("session", "lipid", "t", "t_adj")) %>%
  left_join(fusion_onset, by = c("session", "lipid", "rep")) %>%
  left_join(control_trace_onset, by = c("session", "lipid")) %>%
  mutate(
    frac_c = intensity / intensity_ct,
    frac_c_sm = intensity_sm / intensity_ct_sm,
    frac_c_ref = intensity_0 / intensity_ct_0,
    frac_c_ref_sm = intensity_0_sm / intensity_ct_0_sm,
    intensity_ref = intensity_0,
    intensity_ref_sm = intensity_0_sm,
    intensity_ct_ref = intensity_ct_0,
    intensity_ct_ref_sm = intensity_ct_0_sm,
    intensity_ct_sem_ref = intensity_ct_0_sem,
    intensity_ct_sem_ref_sm = intensity_ct_0_sm_sem,
    pct_fused = 100 * (frac_c - frac_c_ref) / (1 - frac_c_ref),
    pct_fused_sm = 100 * (frac_c_sm - frac_c_ref_sm) / (1 - frac_c_ref_sm),
    d_pct_d_frac = 100 / (1 - frac_c_ref),
    d_pct_d_frac_ref = 100 * (frac_c - 1) / (1 - frac_c_ref)^2,
    d_frac_d_ct = -intensity / intensity_ct^2,
    d_frac_ref_d_ct = -intensity_ref / intensity_ct_ref^2,
    pct_fused_sem = sqrt(
      (d_pct_d_frac * d_frac_d_ct * intensity_ct_sem)^2 +
        (d_pct_d_frac_ref * d_frac_ref_d_ct * intensity_ct_sem_ref)^2
    )
  ) %>%
  select(session, lipid, rep, t_adj, pct_fused) %>%
  semi_join(production_reps, by = c("session", "lipid", "rep")) %>%
  filter(t_adj <= 50) %>%
  mutate(
    lipid = factor(lipid, levels = lipid_order),
    rep = factor(rep, levels = c("a", "b", "c"))
  )

fit_curves = read_tsv(fit_file, show_col_types = FALSE) %>%
  semi_join(production_reps, by = c("session", "lipid", "rep")) %>%
  filter(window_s == 50, parameter %in% c("Nonlinear A", "Nonlinear k")) %>%
  select(session, lipid, rep, parameter, value) %>%
  pivot_wider(names_from = parameter, values_from = value) %>%
  rename(asym = `Nonlinear A`, rate = `Nonlinear k`) %>%
  mutate(lipid = factor(lipid, levels = lipid_order)) %>%
  rowwise() %>%
  mutate(curve = list(tibble(t_adj = seq(0, 50, by = 0.1), fit = asym * (1 - exp(-rate * t_adj))))) %>%
  ungroup() %>%
  mutate(lipid = factor(lipid, levels = lipid_order)) %>%
  select(session, lipid, rep, curve) %>%
  unnest(curve)

y_max = max(fusion_pct$pct_fused, fit_curves$fit, na.rm = TRUE)
y_max = ceiling((y_max + 2) / 5) * 5

p = ggplot(fusion_pct, aes(x = t_adj, y = pct_fused, color = lipid)) +
  geom_line(aes(group = interaction(session, lipid, rep)), linewidth = 0.2, alpha = 0.85) +
  geom_point(size = 0.45, alpha = 0.8, stroke = 0) +
  geom_line(
    data = fit_curves,
    aes(x = t_adj, y = fit, group = interaction(session, lipid, rep)),
    inherit.aes = FALSE,
    color = "black",
    linewidth = 0.35
  ) +
  scale_color_manual(values = chroma_lipid, drop = FALSE) +
  theme_tiny() +
  theme(
    legend.position = "none",
    panel.grid = element_blank()
  ) +
  labs(
    x = "Time (s)",
    y = "% fused"
  ) +
  coord_cartesian(xlim = c(0, 50), ylim = c(0, y_max), expand = FALSE)

ggsave(file_out, p, width = 54, height = 30, units = "mm")
