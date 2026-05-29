source(here("workflow", "scripts", "r", "plot_md.R"))

file_out = smk_path(
  "output",
  "pdf",
  here("results", "figures", "main", "manuscript_Fig4_B_md_profile.pdf")
)
file_luzzatti = smk_path(
  "output",
  "luzzatti",
  here("results", "figures", "main", "manuscript_Fig4_C_luzzatti_thickness.pdf")
)
dir.create(dirname(file_out), recursive = TRUE, showWarnings = FALSE)

# changing this 20250428 so that it is all a facet_grid()

# linkage dist above npln
distances %>% 
  # remove neutral plane
  filter(what.x == "npln") %>% 
  filter(
    (what.y %in% c("C31", "C21")) &
      (press == 1)
  ) %>% 
  mutate(dist = where.y-where.x) %>% 
  .$dist %>% range()

# we can align at multiple reference points
#refpts = c("lpln", "PO4")
refpts = c("lpln")
distances_fig4 = distances %>% 
  # remove neutral plane
  #filter(what.x != "npln") %>% 
  filter(
    (what.y %in% refpts) &
      (press == 1)
  ) %>% 
  # add membrane midplane into the mix
  bind_rows(
    {.} %>%
      mutate(
        dist = where.y,
        err  = err.y,
        what.x = "mpln"
      ) %>% 
      group_by(lipid, what.x, what.y, press, dist, err) %>% 
      summarise()
  )

# now, calc the coordinates used to plot the values w/custom aesthetics.
coords_fig4 = distances_fig4 %>% 
  group_by(lipid, what.x, what.y) %>% 
  # do horizontal positions manually
  mutate(
    horiz = as.integer(lipid) + c(
      "C31" =-0.2, 
      "C21" = 0.2,
      "PO4" = 0,
      "lpln"= 0,
      "npln"= 0,
      "mpln"= 0
    )[what.x],
    width = ifelse(what.x %in% c("C31", "C21"), 0.4, 0.8)
  )

coords_fig4 %>% 
  mutate(panel = str_glue("{what.y}-aligned:")) %>% 
  ggplot(
    aes(
      x = horiz,
      y = dist,
      ymin = dist,
      ymax = dist,
      width = width,
      height = err,
      fill = what.x,
      color = what.x
    )
  ) +
  facet_wrap(~panel) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_tile(alpha = 0.2, color = NA) +
  geom_errorbar(size = 0.2) + # make horizontal center line
  scale_x_continuous(
    position = "top",
    breaks = seq(5), 
    labels = distances$lipid %>% levels()
  ) +
  scale_y_reverse() +
  scale_color_manual(values = chroma_lmark) +
  scale_fill_manual(values = chroma_lmark) +
  #scale_size_manual(values = c("C31"=0.4, "C21"=0.4), na.value=0.8) +
  theme_tiny() +
  guides(
    y = guide_axis(cap = "upper")
  ) +
  labs(
    x = "Lipid",
    y = str_glue("Distance from ref. point (Å)"),
    color = "Landmark"
  ) +
  theme(
    legend.position = "none",
    axis.text.x.top = element_text(angle = 90, vjust = 0.5),
    axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
    axis.line.x = element_blank(),
    axis.title.x = element_blank(),
    legend.background = element_blank()
  )

ggsave(file_out, width = 80, height = 80, units = "mm")

# Luzzatti mini-plot panel
coords_fig4 %>% 
  filter(
    (press == 1) &
      (what.x == "PO4") &
      (what.y == "lpln")
  ) %>% 
  separate(lipid, into = c("cchain", "bbone"), remove = FALSE) %>% 
  ggplot(
    aes(
      x = lipid,
      fill = bbone,
      y = -1*dist,
      ymin = -1*dist - err,
      ymax = -1*dist + err
    )
  ) +
  geom_col(
    width = 0.8
  ) +
  geom_errorbar(
    color = "black",
    width = 0,
    size = 0.5
  ) + 
  #geom_point(
  #  size = 2.5, 
  #  color = "black",
  #  shape = 21
  #) + 
  scale_fill_manual(values = chroma_bbone) +
  theme_tiny() +
  theme(legend.position = "none") +
  lims(y = c(NA, 0.6))

ggsave(file_luzzatti, width = 30, height = 30, units = "mm")
