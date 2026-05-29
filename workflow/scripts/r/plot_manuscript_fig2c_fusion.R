library(here)
library(tidyverse)
library(ggplot2)

source(here("workflow", "scripts", "r", "plot_helpers.R"))

file_out = smk_path(
  "output",
  "pdf",
  here("results", "figures", "main", "manuscript_Fig2_C_fusion_rates.pdf")
)
fit_points_file = here(
  "data",
  "processed",
  "tidydata",
  "fusion_variants",
  "precut_timeresolved_prescaled_c_only_postfit_transnorm",
  "fit_param_points.tsv"
)
dir.create(dirname(file_out), recursive = TRUE, showWarnings = FALSE)

lipid_levels = c("POPE-DAG", "POPE-AEG", "POPE-DEG", "SOPE-DAG", "SOPE-APG")

fusion_points = read_tsv(
  fit_points_file,
  show_col_types = FALSE
) %>%
  filter(
    window_s == 50,
    parameter == "Nonlinear A*k",
    lipid != "xPE",
    lipid %in% lipid_levels
  ) %>%
  mutate(
    lipid = factor(lipid, levels = lipid_levels),
    bbone = str_extract(as.character(lipid), "[^-]+$") %>% factor(levels = names(chroma_bbone))
  )

fusion_summary = fusion_points %>%
  group_by(lipid, bbone) %>%
  summarise(rate_mean = mean(value, na.rm = TRUE), .groups = "drop")

ggplot(fusion_summary, aes(x = lipid, y = rate_mean, fill = bbone)) +
  geom_col(width = 0.8, color = NA) +
  geom_point(
    data = fusion_points,
    aes(x = lipid, y = value, fill = bbone),
    inherit.aes = FALSE,
    shape = 21,
    color = "black",
    stroke = 0.15,
    size = 0.8,
    position = position_jitter(width = 0.1, height = 0)
  ) +
  scale_fill_manual(values = chroma_bbone) +
  theme_tiny() +
  theme(
    legend.position = "none",
    axis.title.x = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)
  ) +
  labs(y = "Initial lipid mixing rate (A*k)")

ggsave(file_out, width = 72, height = 45, units = "mm")
