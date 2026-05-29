library(here)
library(tidyverse)
library(ggplot2)

source(here("workflow", "scripts", "r", "plot_helpers.R"))
source(here("workflow", "scripts", "r", "dsc.R"))

file_out = smk_path(
  "output",
  "pdf",
  here("results", "figures", "main", "manuscript_Fig3_D_dsc.pdf")
)
dir.create(dirname(file_out), recursive = TRUE, showWarnings = FALSE)

lipid_levels = c("SOPE-DAG", "SOPE-APG", "POPE-DAG", "POPE-AEG", "POPE-DEG")

plot_data = data_dsc_fwhm %>%
  filter(lipid %in% lipid_levels) %>%
  mutate(
    lipid = factor(lipid, levels = lipid_levels),
    chains = str_sub(cclass, 1, 2),
    class = str_sub(cclass, 3, 4),
    chbone = str_glue("{chains}-{bbone}") %>% factor(levels = c("SO-DAG", "SO-APG", "PO-DAG", "PO-AEG", "PO-DEG"))
  )

ggplot(
  plot_data,
  aes(
    x = chbone,
    y = tm,
    ymin = tm - (fwhm / 2),
    ymax = tm + (fwhm / 2),
    fill = bbone
  )
) +
  geom_errorbar(
    color = "black",
    width = 0.35,
    linewidth = 0.35,
    position = position_dodge(width = 0.25)
  ) +
  geom_point(
    shape = 21,
    size = 2,
    color = "black",
    position = position_dodge(width = 0.25)
  ) +
  scale_x_discrete(position = "top") +
  scale_fill_manual(values = chroma_bbone) +
  theme_tiny() +
  theme(
    legend.position = "none",
    axis.line.x = element_blank(),
    axis.text.x.top = element_text(angle = 90, vjust = 0.5),
    axis.title.x = element_blank()
  ) +
  guides(y = guide_axis(cap = "lower")) +
  labs(y = "Tm (°C)")

ggsave(file_out, width = 42, height = 55, units = "mm")
