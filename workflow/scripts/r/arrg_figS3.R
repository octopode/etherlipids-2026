library(here)
library(grid)
library(patchwork)
library(cowplot)

source(here("workflow", "scripts", "r", "plot_helpers.R"))

file_out = smk_path(
  "output",
  "pdf",
  here("results", "figures", "supp", "manuscript_FigS3_hpfs.pdf")
)
dir_figS3 = dirname(file_out)
dir.create(dir_figS3, recursive = TRUE, showWarnings = FALSE)

message("Loading HPFS objects from hpfs.R")
hpfs_disable_plot_generation = TRUE
source(here("workflow", "scripts", "r", "hpfs.R"))
message("HPFS objects ready")

stamp_figS3 = "20260413a"

fig_width_mm = 180
fig_height_mm = 150

figS3_row_specs = tribble(
  ~row_id, ~lipids,                                      ~slice_t,
  "SOPE",  list(c("SOPE-DAG", "SOPE-APG")),                40,
  "POPE",  list(c("POPE-DAG", "POPE-AEG", "POPE-DEG")),    40,
  "POPC",  list(c("POPC-DAG", "POPC-AEG")),                10
)

figS3_slice_targets = tribble(
  ~row_id, ~lipid,      ~slice_t,
  "SOPE",  "SOPE-DAG",  40,
  "SOPE",  "SOPE-APG",  40,
  "POPE",  "POPE-DAG",  40,
  "POPE",  "POPE-AEG",  40,
  "POPE",  "POPE-DEG",  40,
  "POPC",  "POPC-DAG",  10,
  "POPC",  "POPC-AEG",  10
)

lipid_label = function(x){
  stringr::str_replace(x, "-", "-\n")
}

lipid_bbone = function(x){
  stringr::str_extract(x, "[A-Z]+$")
}

lipid_strip_fill = function(x){
  unname(chroma_bbone[lipid_bbone(x)])
}

breaks_temp = c(0, 20, 40, 60, 80)
breaks_press = c(0, 250, 500, 750, 1000)

panel_xlim = function(dat, lipid_id = NULL){
  temp_grid = sort(unique(round(dat$temp / 20) * 20))
  xlim = range(temp_grid, na.rm = TRUE)
  if(!is.null(lipid_id) && stringr::str_starts(lipid_id, "POPC")){
    xlim = c(0, 60)
  } else {
    xlim = c(20, 80)
  }
  xlim
}

selected_slice_data = smooth_gptp_press %>%
  ungroup() %>%
  inner_join(figS3_slice_targets, by = c("lipid")) %>%
  filter(tset == slice_t)

gp_xlim = c(-0.5, 0.5)

plot_contour_panel = function(lipid_id, show_y = FALSE){
  dat_fill = topo_gptp %>% filter(lipid == lipid_id)
  dat_pts = data_gptp %>% filter(lipid == lipid_id)
  dat_gel = gel_series_line %>% filter(lipid == lipid_id)
  dat_inv = invers_old_line %>% filter(lipid == lipid_id)
  xlim_now = panel_xlim(dat_fill, lipid_id = lipid_id)
  xlim_plot = xlim_now + c(-1, 1)
  breaks_temp_now = breaks_temp[breaks_temp >= xlim_now[1] & breaks_temp <= xlim_now[2]]

  ggplot(dat_fill, aes(x = temp, y = press, z = gp)) +
    geom_contour_filled(aes(fill = after_stat(level_mid)), bins = 12, alpha = 0.9) +
    geom_path(
      data = dat_gel,
      aes(x = temp, y = press),
      inherit.aes = FALSE,
      color = "white",
      linewidth = 1.65
    ) +
    geom_path(
      data = dat_inv,
      aes(x = temp, y = press),
      inherit.aes = FALSE,
      color = "white",
      linewidth = 1.65
    ) +
    geom_path(
      data = dat_gel,
      aes(x = temp, y = press),
      inherit.aes = FALSE,
      color = chroma_phase[["lb"]],
      linewidth = 1.05
    ) +
    geom_path(
      data = dat_inv,
      aes(x = temp, y = press),
      inherit.aes = FALSE,
      color = chroma_phase[["hii"]],
      linewidth = 1.05
    ) +
    geom_point(
      data = dat_pts,
      inherit.aes = FALSE,
      aes(x = temp, y = press),
      shape = 1,
      size = 0.2,
      alpha = 0.2,
      color = "black"
    ) +
    scale_fill_distiller(palette = "Greys", direction = 1) +
    scale_x_continuous(
      position = "top",
      breaks = breaks_temp_now,
      expand = expansion(mult = c(0, 0))
    ) +
    scale_y_reverse(
      breaks = breaks_press,
      expand = expansion(add = c(18, 18))
    ) +
    guides(fill = "none") +
    coord_cartesian(xlim = xlim_plot, ylim = c(1000, 0), clip = "off") +
    theme_tiny() +
    theme(
      legend.position = "none",
      axis.title = element_blank(),
      axis.text.x.bottom = element_blank(),
      axis.ticks.x.bottom = element_blank(),
      axis.line.x.bottom = element_blank(),
      plot.margin = margin(0.25, 0.25, 0.25, 0.25, "mm")
    ) +
    if(show_y){
      theme()
    } else {
      theme(
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.line.y = element_blank()
      )
    }
}

plot_series_row = function(lipid_ids, slice_t){
  dat_line = smooth_gptp_press %>%
    ungroup() %>%
    filter(lipid %in% lipid_ids, tset == slice_t)
  dat_pts = data_gptp %>%
    ungroup() %>%
    filter(lipid %in% lipid_ids, tset == slice_t)
  dat_line = dat_line %>%
    mutate(col = unname(chroma_bbone[as.character(bbone)]))
  dat_pts = dat_pts %>%
    mutate(
      col = unname(chroma_bbone[as.character(bbone)]),
      pdir = factor(pdir, levels = c("dn", "up"))
    )

  ggplot(dat_line, aes(x = gp, y = press, group = lipid)) +
    geom_path(aes(color = col), linewidth = 0.86, show.legend = FALSE) +
    geom_point(
      data = dat_pts,
      aes(color = col, shape = pdir),
      size = 1.6,
      stroke = 0.25,
      fill = "white",
      alpha = 0.8,
      show.legend = FALSE
    ) +
    scale_color_identity() +
    scale_shape_manual(values = c(dn = 25, up = 24), drop = FALSE) +
    scale_x_continuous(
      position = "top",
      breaks = scales::pretty_breaks(n = 3),
      expand = expansion(mult = c(0.02, 0.02))
    ) +
    scale_y_reverse(
      position = "right",
      breaks = breaks_press,
      expand = expansion(add = c(18, 18))
    ) +
    coord_cartesian(xlim = gp_xlim, ylim = c(1000, 0), clip = "off") +
    theme_tiny() +
    theme(
      legend.position = "none",
      axis.title = element_blank(),
      axis.text.x.bottom = element_blank(),
      axis.ticks.x.bottom = element_blank(),
      axis.line.x.bottom = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank(),
      plot.margin = margin(0.25, 0.25, 0.25, 0.25, "mm")
    )
}

plot_figS3_legend = function(){
  gp_breaks = seq(-0.4, 0.4, by = 0.2)
  grad_dat = expand_grid(
    x = seq(0.1, 0.9, length.out = 128),
    y = seq(0.80, 0.92, length.out = 2)
  ) %>%
    mutate(gp = scales::rescale(x, to = range(topo_gptp$gp, na.rm = TRUE)))

  gp_tick_dat = tibble(
    x = scales::rescale(gp_breaks, from = range(topo_gptp$gp, na.rm = TRUE), to = c(0.1, 0.9)),
    y = 0.775,
    lab = format(gp_breaks, trim = TRUE, nsmall = 1)
  )

  bbone_dat = tibble(
    x = 0.14,
    xend = 0.38,
    y = c(0.55, 0.40, 0.25, 0.10),
    yend = c(0.55, 0.40, 0.25, 0.10),
    lab = c("DAG", "AEG", "DEG", "APG"),
    col = chroma_bbone[c("DAG", "AEG", "DEG", "APG")]
  )

  ggplot() +
    geom_raster(data = grad_dat, aes(x = x, y = y, fill = gp)) +
    geom_segment(aes(x = 0.10, xend = 0.34, y = 0.68, yend = 0.68), color = "white", linewidth = 1.65) +
    geom_segment(aes(x = 0.10, xend = 0.34, y = 0.68, yend = 0.68), color = chroma_phase[["lb"]], linewidth = 1.05) +
    geom_segment(aes(x = 0.10, xend = 0.34, y = 0.61, yend = 0.61), color = "white", linewidth = 1.65) +
    geom_segment(aes(x = 0.10, xend = 0.34, y = 0.61, yend = 0.61), color = chroma_phase[["hii"]], linewidth = 1.05) +
    geom_segment(data = bbone_dat, aes(x = x, xend = xend, y = y, yend = yend), color = bbone_dat$col, linewidth = 0.9, inherit.aes = FALSE) +
    geom_point(data = bbone_dat, aes(x = xend, y = y), color = bbone_dat$col, size = 1, inherit.aes = FALSE) +
    annotate("text", x = 0.50, y = 0.96, label = "C-laurdan GP", size = 2.2) +
    geom_text(data = gp_tick_dat, aes(x = x, y = y, label = lab), size = 2, inherit.aes = FALSE) +
    annotate("text", x = 0.42, y = 0.68, label = "Gel", hjust = 0, size = 2.1) +
    annotate("text", x = 0.42, y = 0.61, label = "Inverted", hjust = 0, size = 2.1) +
    annotate("text", x = 0.44, y = bbone_dat$y, label = bbone_dat$lab, hjust = 0, size = 2.1) +
    scale_fill_distiller(palette = "Greys", direction = 1) +
    guides(fill = "none") +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
    theme_void() +
    theme(
      legend.position = "none",
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA),
      plot.margin = margin(2, 2, 2, 2, "mm")
    )
}

plot_spacer_mm = function(){
  grid::rectGrob(gp = gpar(col = NA, fill = "white"))
}

grob_top_temp = textGrob("Temperature (°C)", gp = gpar(fontsize = 8, fontface = "bold"))
grob_top_gp = textGrob("GP", gp = gpar(fontsize = 8, fontface = "bold"))
grob_press = textGrob("Pressure (bar)", rot = 270, gp = gpar(fontsize = 8, fontface = "bold"))

message("Building composite panels")

panel_positions = function(x0, x1, weights, gutter){
  n = length(weights)
  total_w = x1 - x0
  usable_w = total_w - gutter * (n - 1)
  widths = usable_w * weights / sum(weights)
  xmin = x0 + c(0, cumsum(widths + gutter))[seq_len(n)]
  xmax = xmin + widths
  tibble(xmin = xmin, xmax = xmax)
}

draw_plot_panel = function(plot_obj, xmin, xmax, ymin, ymax){
  print(
    plot_obj,
    vp = viewport(
      x = unit((xmin + xmax) / 2, "npc"),
      y = unit((ymin + ymax) / 2, "npc"),
      width = unit(xmax - xmin, "npc"),
      height = unit(ymax - ymin, "npc")
    ),
    newpage = FALSE
  )
}

draw_strip_label = function(label, fill, xmin, xmax, ymin, ymax){
  grid::grid.rect(
    x = unit((xmin + xmax) / 2, "npc"),
    y = unit((ymin + ymax) / 2, "npc"),
    width = unit(xmax - xmin, "npc"),
    height = unit(ymax - ymin, "npc"),
    gp = gpar(fill = fill, col = NA)
  )
  grid::grid.text(
    label,
    x = unit((xmin + xmax) / 2, "npc"),
    y = unit((ymin + ymax) / 2, "npc"),
    gp = gpar(fontsize = 7.5, fontface = "bold", col = "black")
  )
}

plot_pressure_axis = function(){
  ggplot(
    tibble(temp = c(20, 80), press = c(0, 1000)),
    aes(x = temp, y = press)
  ) +
    geom_blank() +
    scale_x_continuous(
      position = "top",
      breaks = c(20, 40, 60, 80),
      labels = c("0", "", "", ""),
      expand = expansion(mult = c(0, 0))
    ) +
    scale_y_reverse(
      breaks = breaks_press,
      expand = expansion(add = c(18, 18))
    ) +
    coord_cartesian(xlim = c(19, 81), ylim = c(1000, 0), clip = "off") +
    theme_tiny() +
    theme(
      axis.title = element_blank(),
      axis.text.x = element_text(color = "white"),
      axis.ticks.x = element_line(color = "white"),
      axis.line.x = element_line(color = "white"),
      plot.margin = margin(0.25, 0.25, 0.25, 0.25, "mm")
    )
}

message("Writing PDF: ", file_out)
dir.create(dirname(file_out), recursive = TRUE, showWarnings = FALSE)
grDevices::pdf(file_out, width = fig_width_mm / 25.4, height = fig_height_mm / 25.4)
grid::grid.newpage()

press_w = 0.05
outer_pad_x = 0.01
outer_pad_y = 0.02
header_h = 0.045
row_gap = 0.012
col_gap = 0.012
strip_h = 0.028
strip_gap = 0.006
axis_col_w = 0.16

x_press0 = outer_pad_x
x_press1 = outer_pad_x + press_w
x_main0 = x_press1 + 0.004
x_main1 = 1 - outer_pad_x
y_header0 = 1 - outer_pad_y - header_h
y_header1 = 1 - outer_pad_y
row_h = (y_header0 - outer_pad_y - 2 * row_gap) / 3
y_sope0 = y_header0 - row_h
y_sope1 = y_header0
y_pope0 = y_sope0 - row_gap - row_h
y_pope1 = y_sope0 - row_gap
y_popc0 = y_pope0 - row_gap - row_h
y_popc1 = y_pope0 - row_gap

grid::grid.rect(gp = gpar(fill = "white", col = NA))

temp_frac = 3 / 3.5
grid::grid.text(
  "Temperature (°C)",
  x = unit(x_main0 + (x_main1 - x_main0) * temp_frac / 2, "npc"),
  y = unit(y_header0 + 0.28 * header_h, "npc"),
  gp = gpar(fontsize = 9, fontface = "bold")
)
grid::grid.text(
  "GP",
  x = unit(x_main0 + (x_main1 - x_main0) * (temp_frac + (1 - temp_frac) / 2), "npc"),
  y = unit(y_header0 + 0.28 * header_h, "npc"),
  gp = gpar(fontsize = 9, fontface = "bold")
)
grid::grid.text(
  "Pressure (bar)",
  x = unit(x_press1 - 0.01, "npc"),
  y = unit((outer_pad_y + y_header1) / 2, "npc"),
  rot = 90,
  gp = gpar(fontsize = 9, fontface = "bold")
)

pos_sope = panel_positions(x_main0, x_main1, c(axis_col_w, 1.5, 1.5, 0.5), gutter = col_gap)
pos_pope = panel_positions(x_main0, x_main1, c(axis_col_w, 1, 1, 1, 0.5), gutter = col_gap)
pos_popc = panel_positions(x_main0, x_main1, c(axis_col_w, 1, 1, 1, 0.5), gutter = col_gap)

y_sope_strip0 = y_sope0
y_sope_strip1 = y_sope0 + strip_h
y_sope_plot0 = y_sope_strip1 + strip_gap
y_sope_plot1 = y_sope1

y_pope_strip0 = y_pope0
y_pope_strip1 = y_pope0 + strip_h
y_pope_plot0 = y_pope_strip1 + strip_gap
y_pope_plot1 = y_pope1

y_popc_strip0 = y_popc0
y_popc_strip1 = y_popc0 + strip_h
y_popc_plot0 = y_popc_strip1 + strip_gap
y_popc_plot1 = y_popc1

draw_plot_panel(plot_pressure_axis(), pos_sope$xmin[1], pos_sope$xmax[1], y_sope_plot0, y_sope_plot1)
draw_plot_panel(plot_contour_panel("SOPE-DAG", show_y = FALSE), pos_sope$xmin[2], pos_sope$xmax[2], y_sope_plot0, y_sope_plot1)
draw_plot_panel(plot_contour_panel("SOPE-APG", show_y = FALSE), pos_sope$xmin[3], pos_sope$xmax[3], y_sope_plot0, y_sope_plot1)
draw_plot_panel(plot_series_row(c("SOPE-DAG", "SOPE-APG"), 40), pos_sope$xmin[4], pos_sope$xmax[4], y_sope_plot0, y_sope_plot1)
draw_strip_label("SOPE-DAG", lipid_strip_fill("SOPE-DAG"), pos_sope$xmin[2], pos_sope$xmax[2], y_sope_strip0, y_sope_strip1)
draw_strip_label("SOPE-APG", lipid_strip_fill("SOPE-APG"), pos_sope$xmin[3], pos_sope$xmax[3], y_sope_strip0, y_sope_strip1)

draw_plot_panel(plot_pressure_axis(), pos_pope$xmin[1], pos_pope$xmax[1], y_pope_plot0, y_pope_plot1)
draw_plot_panel(plot_contour_panel("POPE-DAG", show_y = FALSE), pos_pope$xmin[2], pos_pope$xmax[2], y_pope_plot0, y_pope_plot1)
draw_plot_panel(plot_contour_panel("POPE-AEG", show_y = FALSE), pos_pope$xmin[3], pos_pope$xmax[3], y_pope_plot0, y_pope_plot1)
draw_plot_panel(plot_contour_panel("POPE-DEG", show_y = FALSE), pos_pope$xmin[4], pos_pope$xmax[4], y_pope_plot0, y_pope_plot1)
draw_plot_panel(plot_series_row(c("POPE-DAG", "POPE-AEG", "POPE-DEG"), 40), pos_pope$xmin[5], pos_pope$xmax[5], y_pope_plot0, y_pope_plot1)
draw_strip_label("POPE-DAG", lipid_strip_fill("POPE-DAG"), pos_pope$xmin[2], pos_pope$xmax[2], y_pope_strip0, y_pope_strip1)
draw_strip_label("POPE-AEG", lipid_strip_fill("POPE-AEG"), pos_pope$xmin[3], pos_pope$xmax[3], y_pope_strip0, y_pope_strip1)
draw_strip_label("POPE-DEG", lipid_strip_fill("POPE-DEG"), pos_pope$xmin[4], pos_pope$xmax[4], y_pope_strip0, y_pope_strip1)

draw_plot_panel(plot_pressure_axis(), pos_popc$xmin[1], pos_popc$xmax[1], y_popc_plot0, y_popc_plot1)
draw_plot_panel(plot_contour_panel("POPC-DAG", show_y = FALSE), pos_popc$xmin[2], pos_popc$xmax[2], y_popc_plot0, y_popc_plot1)
draw_plot_panel(plot_contour_panel("POPC-AEG", show_y = FALSE), pos_popc$xmin[3], pos_popc$xmax[3], y_popc_plot0, y_popc_plot1)
draw_plot_panel(plot_figS3_legend(), pos_popc$xmin[4], pos_popc$xmax[4], y_popc_plot0, y_popc_plot1)
draw_plot_panel(plot_series_row(c("POPC-DAG", "POPC-AEG"), 10), pos_popc$xmin[5], pos_popc$xmax[5], y_popc_plot0, y_popc_plot1)
draw_strip_label("POPC-DAG", lipid_strip_fill("POPC-DAG"), pos_popc$xmin[2], pos_popc$xmax[2], y_popc_strip0, y_popc_strip1)
draw_strip_label("POPC-AEG", lipid_strip_fill("POPC-AEG"), pos_popc$xmin[3], pos_popc$xmax[3], y_popc_strip0, y_popc_strip1)

grDevices::dev.off()
message("Done")
