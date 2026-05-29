library(here)
library(tidyverse)
library(ggplot2)

source(here("workflow", "scripts", "r", "plot_helpers.R"))
hpfs_disable_plot_generation = TRUE
source(here("workflow", "scripts", "r", "hpfs.R"))

file_out = smk_path(
  "output",
  "pdf",
  here("results", "figures", "main", "manuscript_Fig4_D_claurdan_gp.pdf")
)
dir.create(dirname(file_out), recursive = TRUE, showWarnings = FALSE)

lipid_levels = c("SOPE-DAG", "SOPE-APG", "POPE-DAG", "POPE-AEG", "POPE-DEG")

line_data = smooth_gptp_temp %>%
  filter(lipid %in% lipid_levels, prset == 1000) %>%
  mutate(
    lipid = factor(lipid, levels = lipid_levels),
    cclass = factor(cclass, levels = c("SOPE", "POPE"))
  )
point_data = data_gptp %>%
  filter(lipid %in% lipid_levels, prset == 1000) %>%
  mutate(
    lipid = factor(lipid, levels = lipid_levels),
    cclass = factor(cclass, levels = c("SOPE", "POPE"))
  )

ggplot(line_data, aes(x = temp, y = gp, color = lipid)) +
  facet_wrap(~cclass, nrow = 1, scales = "fixed") +
  geom_line(linewidth = 0.7) +
  geom_point(
    data = point_data,
    aes(x = temp, y = gp, fill = lipid),
    shape = 21,
    size = 1.4,
    stroke = 0.2,
    color = "black",
    inherit.aes = FALSE
  ) +
  scale_color_manual(values = c(
    "SOPE-DAG" = chroma_bbone[["DAG"]],
    "SOPE-APG" = chroma_bbone[["APG"]],
    "POPE-DAG" = chroma_bbone[["DAG"]],
    "POPE-AEG" = chroma_bbone[["AEG"]],
    "POPE-DEG" = chroma_bbone[["DEG"]]
  )) +
  scale_fill_manual(values = c(
    "SOPE-DAG" = chroma_bbone[["DAG"]],
    "SOPE-APG" = chroma_bbone[["APG"]],
    "POPE-DAG" = chroma_bbone[["DAG"]],
    "POPE-AEG" = chroma_bbone[["AEG"]],
    "POPE-DEG" = chroma_bbone[["DEG"]]
  )) +
  theme_tiny() +
  theme(
    legend.position = "none",
    panel.grid = element_blank()
  ) +
  labs(
    x = "Temperature (°C)",
    y = "C-laurdan GP"
  )

ggsave(file_out, width = 72, height = 45, units = "mm")
