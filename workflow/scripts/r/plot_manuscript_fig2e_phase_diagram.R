library(here)
library(tidyverse)
library(ggplot2)

source(here("workflow", "scripts", "r", "plot_helpers.R"))
source(here("workflow", "scripts", "r", "prep_phases.R"))

file_out = smk_path(
  "output",
  "pdf",
  here("results", "figures", "main", "manuscript_Fig2_E_phase_diagram.pdf")
)
dir.create(dirname(file_out), recursive = TRUE, showWarnings = FALSE)

phase_core = fits_trans %>%
  filter(temp == 75, ts == 0)
phase_hii = phase_core %>%
  filter(press %in% range(press)) %>%
  group_by(samp, lipid_guest, ts, temp, press) %>%
  summarize(
    phase = factor("hii", levels = names(chroma_phase)),
    frac = 1,
    .groups = "drop"
  )
phase_area = bind_rows(phase_core, phase_hii) %>%
  group_by(lipid_guest, temp, ts) %>%
  arrange(samp) %>%
  filter(samp == last(samp)) %>%
  rename(vert = frac)

ggplot() +
  facet_grid(cols = vars(lipid_guest), scales = "free_y") +
  geom_area(
    data = phase_area,
    aes(x = press, y = vert, fill = phase, group = phase),
    position = "identity"
  ) +
  geom_point(
    data = frac_trans %>%
      filter(temp == 75, ts == 0) %>%
      rename(vert = frac),
    aes(x = press, y = vert, shape = pdir),
    color = "white",
    fill = "black",
    size = 0.8
  ) +
  geom_errorbarh(
    data = infl_trans %>%
      filter(type_trans == "infl", temp == 75, ts == 0) %>%
      rename(vert = frac),
    aes(
      y = vert,
      xmin = press - press_sem,
      xmax = press + press_sem
    ),
    height = 0.05,
    linewidth = 0.25
  ) +
  scale_fill_manual(values = chroma_phase) +
  scale_shape_manual(values = c("dn" = 24, "up" = 25)) +
  scale_x_reverse(
    limits = c(4000, 0),
    breaks = seq(0, 4000, 1000),
    labels = function(x){str_glue("{x / 10}.")}
  ) +
  scale_y_continuous(breaks = c(0, 1)) +
  theme_tiny() +
  theme(legend.position = "none") +
  coord_flip(clip = "off") +
  labs(
    x = "Pressure (bar)",
    y = "Phase fraction"
  )

ggsave(file_out, width = 95, height = 38, units = "mm")
